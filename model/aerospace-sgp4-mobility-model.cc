// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-sgp4-mobility-model.h"

#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/simulator.h"
#include "ns3/string.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceSgp4MobilityModel");
NS_OBJECT_ENSURE_REGISTERED(AerospaceSgp4MobilityModel);

namespace
{
// WGS84 SGP4 constants (Vallado, Revisiting Spacetrack Report #3)
constexpr double XKM_PER_ER = 6378.137;           //!< Earth equatorial radius [km]
constexpr double MU_KM3_S2 = 398600.5;            //!< WGS84 GM [km^3/s^2]
constexpr double J2 = 0.00108262998905;           //!< WGS84 J2
constexpr double J3 = -0.00000253215306;          //!< WGS84 J3
constexpr double J4 = -0.00000161098761;          //!< WGS84 J4
constexpr double J3OJ2 = J3 / J2;
constexpr double TWO_PI = 2.0 * M_PI;
constexpr double DEG2RAD = M_PI / 180.0;
constexpr double RAD2DEG = 180.0 / M_PI;
constexpr double MIN_PER_DAY = 1440.0;
constexpr double SEC_PER_MIN = 60.0;
// XKE = 60 / sqrt(R_E^3 / GM) [rad/min]
constexpr double XKE = 0.0743669161331734132;

// Vallado / Spacetrack Report #3 SDP4 synchronous (1-day GEO) resonance constants
constexpr double SDP4_SYNC_MIN_N = 0.0034906585;      ///< Min synchronous mean motion [rad/min]
constexpr double SDP4_SYNC_MAX_N = 0.0052359877;      ///< Max synchronous mean motion [rad/min]
constexpr double SDP4_Q22 = 1.7891679e-6;             ///< J22 tesseral harmonic coefficient
constexpr double SDP4_Q31 = 2.1460748e-6;             ///< J31 tesseral harmonic coefficient
constexpr double SDP4_Q33 = 2.2123015e-7;             ///< J33 tesseral harmonic coefficient
constexpr double SDP4_FASX2 = 0.13130908;             ///< J31 resonance phase [rad]
constexpr double SDP4_FASX4 = 2.8843198;              ///< J22 resonance phase [rad]
constexpr double SDP4_FASX6 = 0.37448087;             ///< J33 resonance phase [rad]
constexpr double SDP4_RPTIM = 4.37526908801129966e-3; ///< Earth rotation rate [rad/min]
constexpr double SDP4_STEP_MIN = 720.0;               ///< Resonance integrator step [min]
constexpr double SDP4_STEP2 = 259200.0;               ///< 0.5 * SDP4_STEP_MIN^2 [min^2]

/**
 * Check whether an unkozai mean motion lies in the SDP4 1-day synchronous resonance band.
 *
 * @param noUnkozai Kozai-recovered mean motion [rad/min].
 * @return True if within the synchronous resonance band (0.8 to 1.2 rev/day).
 */
bool
IsSynchronousResonance(double noUnkozai)
{
    return (noUnkozai > SDP4_SYNC_MIN_N) && (noUnkozai < SDP4_SYNC_MAX_N);
}

/**
 * Tesseral harmonic resonance amplitudes for SDP4 1-day synchronous orbits.
 */
struct GeoResonanceCoeffs
{
    double del1{0.0}; ///< J31 synchronous resonance coefficient [rad/min^2]
    double del2{0.0}; ///< J22 synchronous resonance coefficient [rad/min^2]
    double del3{0.0}; ///< J33 synchronous resonance coefficient [rad/min^2]
};

/**
 * Compute Vallado / Spacetrack Report #3 SDP4 synchronous (1-day) resonance coefficients.
 *
 * @param noUnkozai Kozai-recovered mean motion [rad/min].
 * @param ecc Orbital eccentricity.
 * @param cosio Cosine of orbital inclination.
 * @param sinio Sine of orbital inclination.
 * @return Scaled tesseral resonance coefficients (del1, del2, del3) [rad/min^2].
 */
GeoResonanceCoeffs
ComputeGeoResonanceCoeffs(double noUnkozai, double ecc, double cosio, double sinio)
{
    const double aonv = std::pow(noUnkozai / XKE, 2.0 / 3.0);
    const double emsq = ecc * ecc;
    const double g200 = 1.0 + emsq * (-2.5 + 0.8125 * emsq);
    const double g310 = 1.0 + 2.0 * emsq;
    const double g300 = 1.0 + emsq * (-6.0 + 6.60937 * emsq);

    const double onePlusCos = 1.0 + cosio;
    const double f220 = 0.75 * onePlusCos * onePlusCos;
    const double f311 = 0.9375 * sinio * sinio * (1.0 + 3.0 * cosio) - 0.75 * onePlusCos;
    const double f330 = 1.875 * onePlusCos * onePlusCos * onePlusCos;

    const double base = 3.0 * noUnkozai * noUnkozai * aonv * aonv;
    GeoResonanceCoeffs coeffs;
    coeffs.del2 = 2.0 * base * f220 * g200 * SDP4_Q22;
    coeffs.del3 = 3.0 * base * f330 * g300 * SDP4_Q33 * aonv;
    coeffs.del1 = base * f311 * g310 * SDP4_Q31 * aonv;
    return coeffs;
}

/**
 * Integrate the Vallado / Spacetrack Report #3 SDP4 synchronous resonance ODE (dspace)
 * from epoch (t = 0) to @p tsince [min], supporting forward and backward propagation.
 *
 * @param tsince Minutes since epoch (positive forward, negative backward).
 * @param noUnkozai Kozai-recovered mean motion at epoch [rad/min].
 * @param xlamo Initial stroboscopic mean longitude at epoch [rad].
 * @param xfact Combined secular longitude drift offset minus Earth rotation [rad/min].
 * @param coeffs Synchronous tesseral resonance coefficients [rad/min^2].
 * @return Pair of resonant (mean motion [rad/min], stroboscopic mean longitude [rad]).
 */
std::pair<double, double>
IntegrateGeoResonance(double tsince,
                      double noUnkozai,
                      double xlamo,
                      double xfact,
                      const GeoResonanceCoeffs& coeffs)
{
    struct ResDerivs
    {
        double xndot;
        double xldot;
        double xnddt;
    };

    auto evalDerivs = [&](double xliVal, double xniVal) -> ResDerivs {
        const double xndot = coeffs.del1 * std::sin(xliVal - SDP4_FASX2) +
                             coeffs.del2 * std::sin(2.0 * (xliVal - SDP4_FASX4)) +
                             coeffs.del3 * std::sin(3.0 * (xliVal - SDP4_FASX6));
        const double xldot = xniVal + xfact;
        const double xnddt = (coeffs.del1 * std::cos(xliVal - SDP4_FASX2) +
                              2.0 * coeffs.del2 * std::cos(2.0 * (xliVal - SDP4_FASX4)) +
                              3.0 * coeffs.del3 * std::cos(3.0 * (xliVal - SDP4_FASX6))) *
                             xldot;
        return {xndot, xldot, xnddt};
    };

    const double step = (tsince >= 0.0) ? SDP4_STEP_MIN : -SDP4_STEP_MIN;
    const auto numSteps = static_cast<int64_t>(std::abs(tsince) / SDP4_STEP_MIN);

    double xli = xlamo;
    double xni = noUnkozai;
    for (int64_t i = 0; i < numSteps; ++i)
    {
        const ResDerivs d = evalDerivs(xli, xni);
        xli += d.xldot * step + d.xndot * SDP4_STEP2;
        xni += d.xndot * step + d.xnddt * SDP4_STEP2;
    }

    const double ft = tsince - static_cast<double>(numSteps) * step;
    const ResDerivs d = evalDerivs(xli, xni);
    const double nm = xni + d.xndot * ft + 0.5 * d.xnddt * ft * ft;
    const double xl = xli + d.xldot * ft + 0.5 * d.xndot * ft * ft;
    return {nm, xl};
}

double
WrapTwoPi(double x)
{
    double r = std::fmod(x, TWO_PI);
    return (r < 0.0) ? (r + TWO_PI) : r;
}

double
ParseTleFloatWithAssumedDecimal(const std::string& field)
{
    // Parses TLE exponential fields such as " 12345-4" or "-12345-4" -> +/-0.12345e-4
    std::string s = field;
    s.erase(std::remove(s.begin(), s.end(), ' '), s.end());
    if (s.empty())
    {
        return 0.0;
    }
    double sign = 1.0;
    size_t idx = 0;
    if (s[0] == '-')
    {
        sign = -1.0;
        idx = 1;
    }
    else if (s[0] == '+')
    {
        idx = 1;
    }
    size_t expPos = s.find_first_of("+-", idx);
    if (expPos == std::string::npos)
    {
        return sign * std::stod("0." + s.substr(idx));
    }
    std::string mantStr = s.substr(idx, expPos - idx);
    int expVal = std::stoi(s.substr(expPos));
    double mant = std::stod("0." + mantStr);
    return sign * mant * std::pow(10.0, expVal);
}

double
YmdToJulianDate(int year, double dayOfYear)
{
    // Convert (year, 1-based fractional dayOfYear) to Julian Date
    int y = year - 1;
    int a = y / 100;
    int b = 2 - a + (a / 4);
    double jdJan0 = std::floor(365.25 * (y + 4716)) + std::floor(30.6001 * 14) + 0.0 + b - 1524.5;
    return jdJan0 + dayOfYear;
}
} // namespace

TypeId
AerospaceSgp4MobilityModel::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::AerospaceSgp4MobilityModel")
            .SetParent<GeocentricConstantPositionMobilityModel>()
            .SetGroupName("Aerospace")
            .AddConstructor<AerospaceSgp4MobilityModel>()
            .AddAttribute("EpochOffset",
                          "Simulation time offset from TLE epoch (default 0 s).",
                          TimeValue(Seconds(0)),
                          MakeTimeAccessor(&AerospaceSgp4MobilityModel::SetEpochOffset,
                                           &AerospaceSgp4MobilityModel::GetEpochOffset),
                          MakeTimeChecker());
    return tid;
}

AerospaceSgp4MobilityModel::AerospaceSgp4MobilityModel()
{
    // Default to a 600 km 53-deg LEO orbit until configured
    SetCircularOrbit(600.0, 53.0, 0.0, 0.0);
}

Ptr<MobilityModel>
AerospaceSgp4MobilityModel::Copy() const
{
    NS_LOG_FUNCTION(this);
    Ptr<AerospaceSgp4MobilityModel> copy = CreateObject<AerospaceSgp4MobilityModel>();
    copy->SetCoordinateTranslationReferencePoint(GetCoordinateTranslationReferencePoint());
    copy->m_epochOffset = m_epochOffset;
    copy->m_elem = m_elem;
    if (m_initialized)
    {
        copy->InitializeSgp4();
    }
    return copy;
}

bool
AerospaceSgp4MobilityModel::SetTle(const std::string& line1, const std::string& line2)
{
    if (line1.size() < 68 || line2.size() < 63 || line1[0] != '1' || line2[0] != '2')
    {
        NS_LOG_ERROR("Invalid TLE format");
        return false;
    }

    OrbitalElements elem{};
    elem.noradId = static_cast<uint32_t>(std::stoul(line1.substr(2, 5)));

    int yr2 = std::stoi(line1.substr(18, 2));
    int fullYear = (yr2 < 57) ? (2000 + yr2) : (1900 + yr2);
    double epochDay = std::stod(line1.substr(20, 12));
    elem.epochJd = YmdToJulianDate(fullYear, epochDay);

    elem.bstar = ParseTleFloatWithAssumedDecimal(line1.substr(53, 8));

    elem.inclinationRad = std::stod(line2.substr(8, 8)) * DEG2RAD;
    elem.raanRad = std::stod(line2.substr(17, 8)) * DEG2RAD;
    elem.eccentricity = std::stod("0." + line2.substr(26, 7));
    elem.argPerigeeRad = std::stod(line2.substr(34, 8)) * DEG2RAD;
    elem.meanAnomalyRad = std::stod(line2.substr(43, 8)) * DEG2RAD;
    const double revsPerDay = std::stod(line2.substr(52, 11));
    elem.meanMotionRadMin = revsPerDay * TWO_PI / MIN_PER_DAY;

    SetOrbitalElements(elem);
    return true;
}

void
AerospaceSgp4MobilityModel::SetOrbitalElements(const OrbitalElements& elements)
{
    m_elem = elements;
    InitializeSgp4();
    NotifyCourseChange();
}

void
AerospaceSgp4MobilityModel::SetCircularOrbit(double altitudeKm,
                                       double inclinationDeg,
                                       double raanDeg,
                                       double meanAnomalyDeg,
                                       double epochJd)
{
    OrbitalElements elem{};
    elem.epochJd = epochJd;
    elem.inclinationRad = inclinationDeg * DEG2RAD;
    elem.raanRad = raanDeg * DEG2RAD;
    elem.eccentricity = 1e-6;
    elem.argPerigeeRad = 0.0;
    elem.meanAnomalyRad = meanAnomalyDeg * DEG2RAD;
    const double aKm = XKM_PER_ER + altitudeKm;
    const double nRadSec = std::sqrt(MU_KM3_S2 / (aKm * aKm * aKm));
    elem.meanMotionRadMin = nRadSec * SEC_PER_MIN;
    elem.bstar = 0.0;
    SetOrbitalElements(elem);
}

void
AerospaceSgp4MobilityModel::SetEpochOffset(Time offset)
{
    m_epochOffset = offset;
}

Time
AerospaceSgp4MobilityModel::GetEpochOffset() const
{
    return m_epochOffset;
}

void
AerospaceSgp4MobilityModel::InitializeSgp4()
{
    const double ecc = m_elem.eccentricity;
    const double incl = m_elem.inclinationRad;
    const double no = m_elem.meanMotionRadMin;

    // Recover original mean motion (no_unkozai) and semi-major axis (aodp) from Kozai TLE elements
    const double a1 = std::pow(XKE / no, 2.0 / 3.0);
    m_cosio = std::cos(incl);
    m_sinio = std::sin(incl);
    m_cosio2 = m_cosio * m_cosio;
    m_x3thm1 = 3.0 * m_cosio2 - 1.0;
    m_x1mth2 = 1.0 - m_cosio2;
    m_x7thm1 = 7.0 * m_cosio2 - 1.0;

    const double eccsq = ecc * ecc;
    const double omeosq = 1.0 - eccsq;
    const double rteosq = std::sqrt(omeosq);
    const double d1 = 0.75 * J2 * m_x3thm1 / (rteosq * omeosq);
    const double del1 = d1 / (a1 * a1);
    const double ao = a1 * (1.0 - del1 * (1.0 / 3.0 + del1 * (1.0 + del1 * 134.0 / 81.0)));
    const double delo = d1 / (ao * ao);
    m_noUnkozai = no / (1.0 + delo);
    m_aodp = ao / (1.0 - delo);

    // Period check for SDP4 deep-space branch (>= 225 minutes)
    const double periodMin = TWO_PI / m_noUnkozai;
    m_isDeepSpace = (periodMin >= 225.0);

    // Perigee height [km] for atmospheric drag parameters
    const double perigeeKm = (m_aodp * (1.0 - ecc) - 1.0) * XKM_PER_ER;
    double sfour = 78.0 / XKM_PER_ER + 1.0;
    double qzms24 = std::pow((120.0 - 78.0) / XKM_PER_ER, 4.0);
    if (perigeeKm < 156.0)
    {
        double sVal = (perigeeKm < 98.0) ? 20.0 : (perigeeKm - 78.0);
        qzms24 = std::pow((120.0 - sVal) / XKM_PER_ER, 4.0);
        sfour = sVal / XKM_PER_ER + 1.0;
    }

    const double pinvsq = 1.0 / (m_aodp * m_aodp * omeosq * omeosq);
    const double tsi = 1.0 / (m_aodp - sfour);
    m_eta = m_aodp * ecc * tsi;
    const double etasq = m_eta * m_eta;
    const double eeta = ecc * m_eta;
    const double psisq = std::abs(1.0 - etasq);
    const double coef = qzms24 * std::pow(tsi, 4.0);
    const double coef1 = coef / std::pow(psisq, 3.5);
    const double cc2 =
        coef1 * m_noUnkozai *
        (m_aodp * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq)) +
         0.375 * J2 * tsi / psisq * m_x3thm1 * (8.0 + 3.0 * etasq * (8.0 + etasq)));
    m_c1 = m_elem.bstar * cc2;

    double cc3 = 0.0;
    if (ecc > 1e-4)
    {
        cc3 = -2.0 * coef * tsi * J3OJ2 * m_noUnkozai * m_sinio / ecc;
    }
    m_c4 = 2.0 * m_noUnkozai * coef1 * m_aodp * omeosq *
           (m_eta * (2.0 + 0.5 * etasq) + ecc * (0.5 + 2.0 * etasq) -
            J2 * tsi / (m_aodp * psisq) *
                (-3.0 * m_x3thm1 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta)) +
                 0.75 * m_x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) *
                     std::cos(2.0 * m_elem.argPerigeeRad)));
    m_c5 = 2.0 * coef1 * m_aodp * omeosq * (1.0 + 2.75 * (etasq + eeta) + eeta * etasq);

    const double cosio4 = m_cosio2 * m_cosio2;
    const double temp1 = 1.5 * J2 * pinvsq * m_noUnkozai;
    const double temp2 = 0.5 * temp1 * J2 * pinvsq;
    const double temp3 = -0.46875 * J4 * pinvsq * pinvsq * m_noUnkozai;

    m_mdot = m_noUnkozai + 0.5 * temp1 * rteosq * m_x3thm1 +
             0.0625 * temp2 * rteosq * (13.0 - 78.0 * m_cosio2 + 137.0 * cosio4);
    m_argpdot = -0.5 * temp1 * (1.0 - 5.0 * m_cosio2) +
                0.0625 * temp2 * (7.0 - 114.0 * m_cosio2 + 395.0 * cosio4) +
                temp3 * (3.0 - 36.0 * m_cosio2 + 49.0 * cosio4);
    const double xhdot1 = -temp1 * m_cosio;
    m_nodedot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * m_cosio2) +
                          2.0 * temp3 * (3.0 - 7.0 * m_cosio2)) *
                             m_cosio;

    m_omgcof = m_elem.bstar * cc3 * std::cos(m_elem.argPerigeeRad);
    m_xmcof = (ecc > 1e-4) ? (-2.0 / 3.0 * coef * m_elem.bstar / eeta) : 0.0;
    m_nodecf = 3.5 * omeosq * xhdot1 * m_c1;
    m_t2cof = 1.5 * m_c1;

    if (std::abs(m_cosio + 1.0) > 1.5e-12)
    {
        m_xlcof = -0.25 * J3OJ2 * m_sinio * (3.0 + 5.0 * m_cosio) / (1.0 + m_cosio);
    }
    else
    {
        m_xlcof = -0.25 * J3OJ2 * m_sinio * (3.0 + 5.0 * m_cosio) / 1.5e-12;
    }
    m_aycof = -0.5 * J3OJ2 * m_sinio;
    m_con41 = -m_x3thm1;
    m_delmo = std::pow(1.0 + m_eta * std::cos(m_elem.meanAnomalyRad), 3.0);
    m_sinmao = std::sin(m_elem.meanAnomalyRad);

    // Near-Earth higher-order drag terms (skipped for low perigee < 220 km or deep space)
    m_isImpFlag = (!m_isDeepSpace) && (m_aodp * (1.0 - ecc) < (220.0 / XKM_PER_ER + 1.0));
    m_d2 = m_d3 = m_d4 = m_t3cof = m_t4cof = m_t5cof = 0.0;
    if (!m_isDeepSpace && !m_isImpFlag)
    {
        const double c1sq = m_c1 * m_c1;
        m_d2 = 4.0 * m_aodp * tsi * c1sq;
        const double temp = m_d2 * tsi * m_c1 / 3.0;
        m_d3 = (17.0 * m_aodp + sfour) * temp;
        m_d4 = 0.5 * temp * m_aodp * tsi * (221.0 * m_aodp + 31.0 * sfour) * m_c1;
        m_t3cof = m_d2 + 2.0 * c1sq;
        m_t4cof = 0.25 * (3.0 * m_d3 + m_c1 * (12.0 * m_d2 + 10.0 * c1sq));
        m_t5cof = 0.2 * (3.0 * m_d4 + 12.0 * m_c1 * m_d3 + 6.0 * m_d2 * m_d2 +
                         15.0 * c1sq * (2.0 * m_d2 + c1sq));
    }

    // SDP4 deep-space luni-solar secular rates (3rd-body averaged solar + lunar gravity)
    m_dsDndt = m_dsDedt = m_dsDidt = m_dsDomdt = m_dsDnodt = m_dsDmdt = 0.0;
    m_dsResPhase = m_dsResAmp = 0.0;
    if (m_isDeepSpace)
    {
        // Combined solar (ns = 0.017202 rad/day) and lunar (nm = 0.22997 rad/day) secular
        // perturbations scaled by 1 / n_0 (Kozai-Brouwer / Hoots SDP4 approximation)
        constexpr double ZNS = 1.19459e-5; //!< Solar mean motion [rad/min]
        constexpr double C1SS = 2.9864797e-6;
        constexpr double ZNL = 1.5835218e-4; //!< Lunar mean motion [rad/min]
        constexpr double C1L = 4.7968065e-7;
        const double invN = 1.0 / m_noUnkozai;
        // Solar + lunar secular nodal & perigee drift contributions
        const double kLuniSolar = (C1SS * ZNS + C1L * ZNL) * invN;
        m_dsDnodt = -1.5 * kLuniSolar * m_cosio / rteosq;
        m_dsDomdt = 0.75 * kLuniSolar * (5.0 * m_cosio2 - 1.0) / rteosq;
        m_dsDmdt = 0.75 * kLuniSolar * rteosq * m_x3thm1;

        // Geosynchronous (1-day) tesseral resonance initialization (Vallado SDP4 dsinit)
        if (IsSynchronousResonance(m_noUnkozai))
        {
            const double gmst0 = ComputeGmstRad(m_elem.epochJd);
            const double lam0 = WrapTwoPi(m_elem.raanRad + m_elem.argPerigeeRad +
                                          m_elem.meanAnomalyRad - gmst0);
            const GeoResonanceCoeffs coeffs =
                ComputeGeoResonanceCoeffs(m_noUnkozai, ecc, m_cosio, m_sinio);
            m_dsResPhase = lam0;
            m_dsResAmp = coeffs.del2;
            m_dsDndt = coeffs.del1 * std::sin(lam0 - SDP4_FASX2) +
                       coeffs.del2 * std::sin(2.0 * (lam0 - SDP4_FASX4)) +
                       coeffs.del3 * std::sin(3.0 * (lam0 - SDP4_FASX6));
        }
    }

    m_initialized = true;
}

double
AerospaceSgp4MobilityModel::ComputeGmstRad(double jd)
{
    // IAU-1982 GMST formula (Vallado Sec. 3.5)
    const double tut1 = (jd - 2451545.0) / 36525.0;
    double temp = -6.2e-6 * tut1 * tut1 * tut1 + 0.093104 * tut1 * tut1 +
                  (876600.0 * 3600.0 + 8640184.812866) * tut1 + 67310.54841;
    temp = std::fmod(temp * DEG2RAD / 240.0, TWO_PI);
    return (temp < 0.0) ? (temp + TWO_PI) : temp;
}

std::pair<Vector, Vector>
AerospaceSgp4MobilityModel::PropagateTemeKm(Time t) const
{
    const double tsince = (t + m_epochOffset).GetSeconds() / SEC_PER_MIN; // minutes since epoch

    // Secular gravity & drag updates
    const double xmdf = m_elem.meanAnomalyRad + m_mdot * tsince;
    const double argpdf = m_elem.argPerigeeRad + m_argpdot * tsince;
    const double nodedf = m_elem.raanRad + m_nodedot * tsince;
    const double tsq = tsince * tsince;

    double argpm = argpdf;
    double mm = xmdf;
    double nodem = nodedf + m_nodecf * tsq;
    double tempa = 1.0 - m_c1 * tsince;
    double tempe = m_elem.bstar * m_c4 * tsince;
    double templ = m_t2cof * tsq;

    if (!m_isDeepSpace && !m_isImpFlag)
    {
        const double delomg = m_omgcof * tsince;
        const double delmtemp = 1.0 + m_eta * std::cos(xmdf);
        const double delm = m_xmcof * (delmtemp * delmtemp * delmtemp - m_delmo);
        const double temp = delomg + delm;
        mm = xmdf + temp;
        argpm = argpdf - temp;
        const double tcube = tsq * tsince;
        const double tfour = tsince * tcube;
        tempa = tempa - m_d2 * tsq - m_d3 * tcube - m_d4 * tfour;
        tempe = tempe + m_elem.bstar * m_c5 * (std::sin(mm) - m_sinmao);
        templ = templ + m_t3cof * tcube + tfour * (m_t4cof + tsince * m_t5cof);
    }

    double nm = m_noUnkozai;
    double em = m_elem.eccentricity;
    double inclm = m_elem.inclinationRad;

    if (m_isDeepSpace)
    {
        // Apply SDP4 luni-solar secular & GEO tesseral resonance corrections
        mm += m_dsDmdt * tsince;
        argpm += m_dsDomdt * tsince;
        nodem += m_dsDnodt * tsince;
        inclm += m_dsDidt * tsince;
        em += m_dsDedt * tsince;

        if (IsSynchronousResonance(m_noUnkozai))
        {
            const GeoResonanceCoeffs coeffs =
                ComputeGeoResonanceCoeffs(m_noUnkozai, m_elem.eccentricity, m_cosio, m_sinio);
            const double xfact = (m_mdot - m_noUnkozai) + m_dsDmdt + m_argpdot + m_dsDomdt +
                                 m_nodedot + m_dsDnodt - SDP4_RPTIM;
            const auto [nmRes, xlRes] =
                IntegrateGeoResonance(tsince, m_noUnkozai, m_dsResPhase, xfact, coeffs);
            const double theta = ComputeGmstRad(m_elem.epochJd) + tsince * SDP4_RPTIM;
            nm = nmRes;
            mm = xlRes - argpm - nodem + theta;
        }
    }

    // Clamp mean motion and drag scale positive to prevent NaN in fractional std::pow
    nm = std::max(nm, 1e-12);
    tempa = std::max(tempa, 1e-6);
    const double am = std::pow(XKE / nm, 2.0 / 3.0) * tempa * tempa;
    nm = XKE / std::pow(am, 1.5);
    em = std::clamp(em - tempe, 1e-6, 0.999999);
    mm += m_noUnkozai * templ;

    double xlm = mm + argpm + nodem;
    nodem = WrapTwoPi(nodem);
    argpm = WrapTwoPi(argpm);
    xlm = WrapTwoPi(xlm);
    mm = WrapTwoPi(xlm - argpm - nodem);

    // Long-period periodic terms
    const double sinim = std::sin(inclm);
    const double cosim = std::cos(inclm);
    const double axnl = em * std::cos(argpm);
    const double tempLp = 1.0 / (am * (1.0 - em * em));
    const double aynl = em * std::sin(argpm) + tempLp * m_aycof;
    const double xl = WrapTwoPi(mm + argpm + nodem + tempLp * m_xlcof * axnl);

    // Solve Kepler's equation for u = E + omega via Newton-Raphson
    const double u = WrapTwoPi(xl - nodem);
    double eo1 = u;
    double sineo1 = 0.0;
    double coseo1 = 1.0;
    for (int iter = 0; iter < 10; ++iter)
    {
        sineo1 = std::sin(eo1);
        coseo1 = std::cos(eo1);
        const double denom = 1.0 - coseo1 * axnl - sineo1 * aynl;
        double delta = (u - aynl * coseo1 + axnl * sineo1 - eo1) / denom;
        delta = std::clamp(delta, -0.95, 0.95);
        eo1 += delta;
        if (std::abs(delta) < 1e-12)
        {
            break;
        }
    }

    // Short-period preliminary quantities
    const double ecose = axnl * coseo1 + aynl * sineo1;
    const double esine = axnl * sineo1 - aynl * coseo1;
    const double el2 = axnl * axnl + aynl * aynl;
    const double pl = std::max(1e-12, am * (1.0 - el2));
    const double rl = std::max(1e-12, am * (1.0 - ecose));
    const double rdotl = std::sqrt(am) * esine / rl;
    const double rvdotl = std::sqrt(pl) / rl;
    const double betal = std::sqrt(std::max(1e-12, 1.0 - el2));
    const double tempSp = esine / (1.0 + betal);
    const double sinu = am / rl * (sineo1 - aynl - axnl * tempSp);
    const double cosu = am / rl * (coseo1 - axnl + aynl * tempSp);
    const double su = std::atan2(sinu, cosu);
    const double sin2u = (cosu + cosu) * sinu;
    const double cos2u = 1.0 - 2.0 * sinu * sinu;
    const double temp1 = 1.0 / pl;
    const double temp2 = 0.5 * J2 * temp1;
    const double temp3 = temp2 * temp1;

    // Short-period J2 corrections
    const double cosim2 = cosim * cosim;
    const double x1mth2 = 1.0 - cosim2;
    const double x3thm1 = 3.0 * cosim2 - 1.0;
    const double x7thm1 = 7.0 * cosim2 - 1.0;

    const double mrt =
        rl * (1.0 - 1.5 * temp3 * betal * x3thm1) + 0.5 * temp2 * x1mth2 * cos2u;
    const double suCorr = su - 0.25 * temp3 * x7thm1 * sin2u;
    const double xnode = nodem + 1.5 * temp3 * cosim * sin2u;
    const double xinc = inclm + 1.5 * temp3 * cosim * sinim * cos2u;
    const double mvt = rdotl - nm * temp2 * x1mth2 * sin2u / XKE;
    const double rvdot =
        rvdotl + nm * temp2 * (x1mth2 * cos2u + 1.5 * x3thm1) / XKE;

    // Orientation vectors in TEME frame
    const double sinsu = std::sin(suCorr);
    const double cossu = std::cos(suCorr);
    const double snod = std::sin(xnode);
    const double cnod = std::cos(xnode);
    const double sini = std::sin(xinc);
    const double cosi = std::cos(xinc);

    const double xmx = -snod * cosi;
    const double xmy = cnod * cosi;
    const double ux = xmx * sinsu + cnod * cossu;
    const double uy = xmy * sinsu + snod * cossu;
    const double uz = sini * sinsu;
    const double vx = xmx * cossu - cnod * sinsu;
    const double vy = xmy * cossu - snod * sinsu;
    const double vz = sini * cossu;

    // Position [km] and Velocity [km/s] in TEME
    const double vkmPerSec = XKM_PER_ER * XKE / SEC_PER_MIN;
    Vector rTemeKm(mrt * ux * XKM_PER_ER, mrt * uy * XKM_PER_ER, mrt * uz * XKM_PER_ER);
    Vector vTemeKmS((mvt * ux + rvdot * vx) * vkmPerSec,
                    (mvt * uy + rvdot * vy) * vkmPerSec,
                    (mvt * uz + rvdot * vz) * vkmPerSec);
    return {rTemeKm, vTemeKmS};
}

std::pair<Vector, Vector>
AerospaceSgp4MobilityModel::PropagateEcef(Time t) const
{
    auto [rTemeKm, vTemeKmS] = PropagateTemeKm(t);
    const double jdNow = m_elem.epochJd + (t + m_epochOffset).GetSeconds() / 86400.0;
    const double gmst = ComputeGmstRad(jdNow);
    const double cG = std::cos(gmst);
    const double sG = std::sin(gmst);

    // Rotate TEME -> ECEF around Z by +GMST and convert km -> m
    const double rx = (cG * rTemeKm.x + sG * rTemeKm.y) * 1000.0;
    const double ry = (-sG * rTemeKm.x + cG * rTemeKm.y) * 1000.0;
    const double rz = rTemeKm.z * 1000.0;

    // v_ECEF = R_z(gmst) * v_TEME - omega_E x r_ECEF
    const double vxRot = (cG * vTemeKmS.x + sG * vTemeKmS.y) * 1000.0;
    const double vyRot = (-sG * vTemeKmS.x + cG * vTemeKmS.y) * 1000.0;
    const double vzRot = vTemeKmS.z * 1000.0;

    const double vx = vxRot + aerospace::EARTH_OMEGA_RAD_S * ry;
    const double vy = vyRot - aerospace::EARTH_OMEGA_RAD_S * rx;
    const double vz = vzRot;

    return {Vector(rx, ry, rz), Vector(vx, vy, vz)};
}

Vector
AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(const Vector& ecefM)
{
    constexpr double a = aerospace::WGS84_A_M;
    constexpr double f = 1.0 / 298.257223563;
    constexpr double e2 = f * (2.0 - f);
    const double p = std::hypot(ecefM.x, ecefM.y);
    const double lonRad = std::atan2(ecefM.y, ecefM.x);

    double latRad = std::atan2(ecefM.z, p * (1.0 - e2));
    double altM = 0.0;
    for (int i = 0; i < 6; ++i)
    {
        const double sinLat = std::sin(latRad);
        const double N = a / std::sqrt(1.0 - e2 * sinLat * sinLat);
        altM = (p > 1e-6) ? (p / std::cos(latRad) - N)
                          : (std::abs(ecefM.z) / std::max(1e-12, std::abs(sinLat)) - N * (1.0 - e2));
        latRad = std::atan2(ecefM.z, p * (1.0 - e2 * N / (N + altM)));
    }
    return Vector(latRad * RAD2DEG, lonRad * RAD2DEG, altM);
}

aerospace::AerospaceEphemerisState
AerospaceSgp4MobilityModel::GetEphemerisStateVector(Time now, Time validity) const
{
    auto [pos, vel] = PropagateEcef(now);
    aerospace::AerospaceEphemerisState st;
    st.positionEcef = pos;
    st.velocityEcef = vel;
    st.epochTime = now;
    st.validityDuration = validity;
    return st;
}

double
AerospaceSgp4MobilityModel::GetOrbitalPeriodSeconds() const
{
    return (m_noUnkozai > 0.0) ? (TWO_PI / m_noUnkozai * SEC_PER_MIN) : 0.0;
}

bool
AerospaceSgp4MobilityModel::IsDeepSpace() const
{
    return m_isDeepSpace;
}

const AerospaceSgp4MobilityModel::OrbitalElements&
AerospaceSgp4MobilityModel::GetOrbitalElements() const
{
    return m_elem;
}

Vector
AerospaceSgp4MobilityModel::DoGetGeocentricPosition() const
{
    return PropagateEcef(Simulator::Now()).first;
}

Vector
AerospaceSgp4MobilityModel::DoGetGeographicPosition() const
{
    return EcefToGeodeticWgs84(DoGetGeocentricPosition());
}

Vector
AerospaceSgp4MobilityModel::DoGetPosition() const
{
    return DoGetGeocentricPosition();
}

void
AerospaceSgp4MobilityModel::DoSetPosition(const Vector& /*position*/)
{
    // Orbit-driven mobility: configure via SetTle / SetOrbitalElements / SetCircularOrbit
}

Vector
AerospaceSgp4MobilityModel::DoGetVelocity() const
{
    return PropagateEcef(Simulator::Now()).second;
}

} // namespace ns3
