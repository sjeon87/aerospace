// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-propagation-loss-model.h"

#include "aerospace-common.h"
#include "aerospace-satellite-attitude.h"

#include "ns3/boolean.h"
#include "ns3/double.h"
#include "ns3/enum.h"
#include "ns3/geocentric-constant-position-mobility-model.h"
#include "ns3/log.h"
#include "ns3/mobility-model.h"
#include "ns3/node.h"
#include "ns3/simulator.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceImpairmentPropagationLossModel");
NS_OBJECT_ENSURE_REGISTERED(AerospaceImpairmentPropagationLossModel);

namespace
{

/**
 * Single Gaussian term (a_j, b_j, c_j) for ITU-R P.838-3 Tables 1-4 curve fits.
 */
struct ItuP838GaussianTerm
{
    double a; ///< Amplitude coefficient a_j
    double b; ///< Center log10(f) offset b_j
    double c; ///< Width scale c_j
};

// ITU-R P.838-3 Table 1: Coefficients for k_H (1 to 1000 GHz)
constexpr std::array<ItuP838GaussianTerm, 4> ITU_P838_KH_TERMS = {{
    {-5.33980, -0.10008, 1.13098},
    {-0.35351, 1.26970, 0.45400},
    {-0.23789, 0.86036, 0.15354},
    {-0.94158, 0.64552, 0.16817},
}};
constexpr double ITU_P838_KH_M = -0.18961; ///< Table 1 slope m_k for k_H
constexpr double ITU_P838_KH_C = 0.71147;  ///< Table 1 offset c_k for k_H

// ITU-R P.838-3 Table 2: Coefficients for k_V (1 to 1000 GHz)
constexpr std::array<ItuP838GaussianTerm, 4> ITU_P838_KV_TERMS = {{
    {-3.80595, 0.56934, 0.81061},
    {-3.44965, -0.22911, 0.51059},
    {-0.39902, 0.73042, 0.11899},
    {0.50167, 1.07319, 0.27195},
}};
constexpr double ITU_P838_KV_M = -0.16398; ///< Table 2 slope m_k for k_V
constexpr double ITU_P838_KV_C = 0.63297;  ///< Table 2 offset c_k for k_V

// ITU-R P.838-3 Table 3: Coefficients for alpha_H (1 to 1000 GHz)
constexpr std::array<ItuP838GaussianTerm, 5> ITU_P838_AH_TERMS = {{
    {-0.14318, 1.82442, -0.55187},
    {0.29591, 0.77564, 0.19822},
    {0.32177, 0.63773, 0.13164},
    {-5.37610, -0.96230, 1.47828},
    {16.1721, -3.29980, 3.43990},
}};
constexpr double ITU_P838_AH_M = 0.67849;  ///< Table 3 slope m_alpha for alpha_H
constexpr double ITU_P838_AH_C = -1.95537; ///< Table 3 offset c_alpha for alpha_H

// ITU-R P.838-3 Table 4: Coefficients for alpha_V (1 to 1000 GHz)
constexpr std::array<ItuP838GaussianTerm, 5> ITU_P838_AV_TERMS = {{
    {-0.07771, 2.33840, -0.76284},
    {0.56727, 0.95545, 0.54039},
    {-0.20238, 1.14520, 0.26809},
    {-48.2991, 0.791669, 0.116226},
    {48.5833, 0.791459, 0.116479},
}};
constexpr double ITU_P838_AV_M = -0.053739; ///< Table 4 slope m_alpha for alpha_V
constexpr double ITU_P838_AV_C = 0.83433;   ///< Table 4 offset c_alpha for alpha_V

/**
 * Evaluate an ITU-R P.838-3 Gaussian-plus-linear curve fit (Eq. 2 or Eq. 3).
 *
 * @tparam N Number of Gaussian terms (4 for k, 5 for alpha).
 * @param log10Freq Base-10 logarithm of carrier frequency in GHz.
 * @param terms Gaussian term coefficients from ITU-R P.838-3 Tables 1-4.
 * @param m Linear slope coefficient (m_k or m_alpha).
 * @param c Constant offset coefficient (c_k or c_alpha).
 * @return Evaluated curve value (log10(k) or alpha).
 */
template <std::size_t N>
double
EvaluateItuP838Curve(double log10Freq,
                     const std::array<ItuP838GaussianTerm, N>& terms,
                     double m,
                     double c)
{
    double sum = m * log10Freq + c;
    for (const auto& term : terms)
    {
        const double z = (log10Freq - term.b) / term.c;
        sum += term.a * std::exp(-z * z);
    }
    return sum;
}

/**
 * Compute ITU-R P.838-3 circular-polarization specific rain attenuation coefficients (k, alpha).
 *
 * Evaluates ITU-R P.838-3 Eqs. (2)-(5) with Tables 1-4 for circular polarization (tau = 45 deg,
 * cos(2 * tau) = 0): k = (k_H + k_V) / 2 and alpha = (k_H * alpha_H + k_V * alpha_V) / (2 * k).
 *
 * @param freqGHz Carrier frequency [GHz] (clamped to [1, 1000] GHz).
 * @return Pair of (k, alpha) for gamma_R = k * R^alpha [dB/km].
 */
std::pair<double, double>
ComputeItuP838CircularPolCoeffs(double freqGHz)
{
    const double f = std::clamp(freqGHz, 1.0, 1000.0);
    const double log10f = std::log10(f);

    const double kH = std::pow(
        10.0,
        EvaluateItuP838Curve(log10f, ITU_P838_KH_TERMS, ITU_P838_KH_M, ITU_P838_KH_C));
    const double kV = std::pow(
        10.0,
        EvaluateItuP838Curve(log10f, ITU_P838_KV_TERMS, ITU_P838_KV_M, ITU_P838_KV_C));
    const double alphaH =
        EvaluateItuP838Curve(log10f, ITU_P838_AH_TERMS, ITU_P838_AH_M, ITU_P838_AH_C);
    const double alphaV =
        EvaluateItuP838Curve(log10f, ITU_P838_AV_TERMS, ITU_P838_AV_M, ITU_P838_AV_C);

    const double k = 0.5 * (kH + kV);
    const double alpha = (kH * alphaH + kV * alphaV) / (2.0 * k);
    return {k, alpha};
}

/**
 * Compute ITU-R P.618-13 Sec. 2.2.1.1 (Steps 1-9) slant-path rain attenuation A_0.01 [dB].
 *
 * @param freqGHz Carrier frequency [GHz] (clamped to ITU-R P.838-3 range [1, 1000] GHz).
 * @param elevDeg Path elevation angle theta [deg] (clamped to [0, 90] deg).
 * @param rainRateMmHr Point rainfall rate R_0.01 [mm/h].
 * @param rainHeightKm 0 C isotherm rain height h_R [km].
 * @param stationHeightKm Earth station height above mean sea level h_s [km].
 * @param absLatDeg Absolute latitude |phi| of the earth station [deg].
 * @return Slant-path rain attenuation A_0.01 [dB].
 */
double
ComputeItuP618RainLossInternal(double freqGHz,
                               double elevDeg,
                               double rainRateMmHr,
                               double rainHeightKm,
                               double stationHeightKm,
                               double absLatDeg)
{
    if (rainRateMmHr <= 0.0)
    {
        return 0.0;
    }
    const double dhKm = rainHeightKm - stationHeightKm;
    if (dhKm <= 0.0)
    {
        return 0.0;
    }

    const double f = std::clamp(freqGHz, 1.0, 1000.0);
    const double elDeg = std::clamp(elevDeg, 0.0, 90.0);
    const double elRad = elDeg * (M_PI / 180.0);
    const double sinEl = std::sin(elRad);
    // Avoid IEEE-754 nonzero cos(pi / 2) residual at exact zenith (90 deg)
    const double cosEl = (elDeg >= 90.0) ? 0.0 : std::cos(elRad);

    // Step 2: Slant-path length L_s below the rain height [km]
    constexpr double EFFECTIVE_EARTH_RADIUS_KM = 8500.0;
    const double lsKm =
        (elDeg >= 5.0)
            ? (dhKm / sinEl)
            : (2.0 * dhKm /
               (std::sqrt(sinEl * sinEl + 2.0 * dhKm / EFFECTIVE_EARTH_RADIUS_KM) + sinEl));

    // Step 3: Horizontal projection L_G of the slant-path length [km]
    const double lgKm = lsKm * cosEl;

    // Step 5: Specific attenuation gamma_R = k * R^alpha [dB/km] (ITU-R P.838-3 circular pol)
    const auto [k, alpha] = ComputeItuP838CircularPolCoeffs(f);
    const double gammaR = k * std::pow(rainRateMmHr, alpha);

    // Step 6: Horizontal reduction factor r_0.01
    const double r001 =
        1.0 / (1.0 + 0.78 * std::sqrt(lgKm * gammaR / f) - 0.38 * (1.0 - std::exp(-2.0 * lgKm)));

    // Step 7: Vertical adjustment factor v_0.01
    // atan2 avoids 0/0 at zenith (L_G = 0 -> zeta = 90 deg <= theta -> L_R = h_R - h_s).
    const double zetaDeg = std::atan2(dhKm, lgKm * r001) * (180.0 / M_PI);
    // When zeta > theta, L_G * r_0.01 / cos(theta) = L_s * r_0.01 without cos(theta) -> 0 division.
    const double lrKm = (zetaDeg > elDeg) ? (lsKm * r001) : ((sinEl > 0.0) ? (dhKm / sinEl) : lsKm);

    const double chiDeg = (absLatDeg < 36.0) ? (36.0 - absLatDeg) : 0.0;
    const double v001 =
        1.0 / (1.0 + std::sqrt(sinEl) *
                         (31.0 * (1.0 - std::exp(-elDeg / (1.0 + chiDeg))) *
                              std::sqrt(lrKm * gammaR) / (f * f) -
                          0.45));

    // Steps 8-9: Effective path length L_E [km] and predicted attenuation A_0.01 [dB]
    const double leKm = lrKm * v001;
    return std::max(0.0, gammaR * leKm);
}

} // namespace

TypeId
AerospaceImpairmentPropagationLossModel::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::AerospaceImpairmentPropagationLossModel")
            .SetParent<PropagationLossModel>()
            .SetGroupName("Aerospace")
            .AddConstructor<AerospaceImpairmentPropagationLossModel>()
            .AddAttribute("Frequency",
                          "Carrier frequency in Hz (default 2 GHz).",
                          DoubleValue(2.0e9),
                          MakeDoubleAccessor(&AerospaceImpairmentPropagationLossModel::m_frequencyHz),
                          MakeDoubleChecker<double>(1e6))
            .AddAttribute("BuildingType",
                          "ITU-R P.2109 building entry loss category (Outdoor, Traditional, "
                          "ThermallyEfficient).",
                          EnumValue(OUTDOOR),
                          MakeEnumAccessor<BuildingType>(
                              &AerospaceImpairmentPropagationLossModel::m_buildingType),
                          MakeEnumChecker(OUTDOOR,
                                          "Outdoor",
                                          TRADITIONAL,
                                          "Traditional",
                                          THERMALLY_EFFICIENT,
                                          "ThermallyEfficient"))
            .AddAttribute("RainRateMmHr",
                          "ITU-R P.618 rainfall rate R [mm/h] (0 = clear sky).",
                          DoubleValue(0.0),
                          MakeDoubleAccessor(&AerospaceImpairmentPropagationLossModel::m_rainRateMmHr),
                          MakeDoubleChecker<double>(0.0))
            .AddAttribute("RainHeightKm",
                          "ITU-R P.839 rain height h_R [km] (default 4.0 km).",
                          DoubleValue(4.0),
                          MakeDoubleAccessor(&AerospaceImpairmentPropagationLossModel::m_rainHeightKm),
                          MakeDoubleChecker<double>(0.5))
            .AddAttribute("CloudLwcKgM2",
                          "ITU-R P.840 columnar cloud liquid water content L [kg/m^2] (0 = clear).",
                          DoubleValue(0.0),
                          MakeDoubleAccessor(&AerospaceImpairmentPropagationLossModel::m_cloudLwcKgM2),
                          MakeDoubleChecker<double>(0.0))
            .AddAttribute("EnableFaradayRotation",
                          "Enable ionospheric Faraday rotation polarization loss.",
                          BooleanValue(false),
                          MakeBooleanAccessor(&AerospaceImpairmentPropagationLossModel::m_enableFaraday),
                          MakeBooleanChecker())
            .AddAttribute("IsCircularPolarized",
                          "True if satellite & terminal use circular polarization (0 dB Faraday).",
                          BooleanValue(true),
                          MakeBooleanAccessor(&AerospaceImpairmentPropagationLossModel::m_isCircularPol),
                          MakeBooleanChecker())
            .AddAttribute("VtecTecU",
                          "Ionospheric vertical TEC in TECU (10^16 electrons/m^2).",
                          DoubleValue(40.0),
                          MakeDoubleAccessor(&AerospaceImpairmentPropagationLossModel::m_vtecTecU),
                          MakeDoubleChecker<double>(0.0))
            .AddAttribute("EnableScintillation",
                          "Enable time-correlated ionospheric/tropospheric scintillation fading.",
                          BooleanValue(false),
                          MakeBooleanAccessor(
                              &AerospaceImpairmentPropagationLossModel::m_enableScintillation),
                          MakeBooleanChecker())
            .AddAttribute("ScintillationStdDb",
                          "Scintillation amplitude fading standard deviation [dB].",
                          DoubleValue(0.5),
                          MakeDoubleAccessor(&AerospaceImpairmentPropagationLossModel::m_scintStdDb),
                          MakeDoubleChecker<double>(0.0))
            .AddAttribute("ScintillationCorrelationTime",
                          "Temporal correlation constant for AR(1) scintillation process.",
                          TimeValue(Seconds(1.0)),
                          MakeTimeAccessor(&AerospaceImpairmentPropagationLossModel::m_scintCorrTime),
                          MakeTimeChecker());
    return tid;
}

AerospaceImpairmentPropagationLossModel::AerospaceImpairmentPropagationLossModel()
{
    m_rng = CreateObject<NormalRandomVariable>();
}

double
AerospaceImpairmentPropagationLossModel::ComputeItuP2109MedianBelDb(double freqGHz,
                                                              double elevDeg,
                                                              BuildingType buildingType)
{
    if (buildingType == OUTDOOR)
    {
        return 0.0;
    }
    const double f = std::max(0.1, freqGHz);
    const double el = std::clamp(elevDeg, 0.0, 90.0);
    // ITU-R P.2109-1 Table 1 coefficients
    const double r = (buildingType == TRADITIONAL) ? 12.64 : 28.19;
    const double s = (buildingType == TRADITIONAL) ? 3.72 : -3.00;
    const double t = (buildingType == TRADITIONAL) ? 0.96 : 8.48;
    const double log10f = std::log10(f);
    // Median horizontal-incidence loss L_h + elevation correction L_e = 0.212 * |elevDeg|
    const double lh = r + s * log10f + t * log10f * log10f;
    const double le = 0.212 * el;
    return std::max(0.0, lh + le);
}

double
AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(double freqGHz,
                                                                  double elevDeg,
                                                                  double rainRateMmHr,
                                                                  double rainHeightKm)
{
    // Mid-latitude (|phi| >= 36 deg => chi = 0) sea-level (h_s = 0 km) default
    return ComputeItuP618RainLossInternal(freqGHz, elevDeg, rainRateMmHr, rainHeightKm, 0.0, 36.0);
}

double
AerospaceImpairmentPropagationLossModel::ComputeItuP840CloudLossDb(double freqGHz,
                                                             double elevDeg,
                                                             double cloudLwcKgM2)
{
    if (cloudLwcKgM2 <= 0.0)
    {
        return 0.0;
    }
    const double f = std::clamp(freqGHz, 1.0, 100.0);
    const double sinEl = std::sin(std::clamp(elevDeg, 5.0, 90.0) * (M_PI / 180.0));
    // ITU-R P.840-8 Double-Debye approximation for 0 C liquid water specific attenuation K_l
    // [dB/(km * g/m^3)] ~= 0.819 * f / (eps'' * (1 + eta^2)) ~ 0.00085 * f^1.95 for 1..50 GHz
    const double kl = 0.00085 * std::pow(f, 1.95);
    return std::max(0.0, kl * cloudLwcKgM2 / sinEl);
}

double
AerospaceImpairmentPropagationLossModel::ComputeFaradayRotationLossDb(double freqGHz,
                                                                double elevDeg,
                                                                double vtecTecU,
                                                                double bParallelTesla,
                                                                bool isCircularPol)
{
    if (isCircularPol || freqGHz <= 0.0 || vtecTecU <= 0.0)
    {
        return 0.0;
    }
    // 3GPP TR 38.811 Sec. 6.6.5: psi [rad] = (2.365e4 / f_Hz^2) * B_par * STEC
    // Slant TEC (ionospheric shell at 350 km) approximated via 1 / sin(el_ipp)
    const double fHz = freqGHz * 1.0e9;
    const double elRad = std::clamp(elevDeg, 5.0, 90.0) * (M_PI / 180.0);
    const double cosEl = std::cos(elRad);
    const double obliquity = 1.0 / std::sqrt(std::max(0.05, 1.0 - 0.895 * cosEl * cosEl));
    const double stec = vtecTecU * 1.0e16 * obliquity;
    const double psiRad = (2.365e4 / (fHz * fHz)) * bParallelTesla * stec;
    // Polarization mismatch loss -20 * log10(|cos(psi)|), capped at 25 dB (real cross-pol floor)
    const double cosPsi = std::max(0.056234, std::abs(std::cos(psiRad)));
    return -20.0 * std::log10(cosPsi);
}

double
AerospaceImpairmentPropagationLossModel::ComputeTotalImpairmentDb(Ptr<MobilityModel> a,
                                                            Ptr<MobilityModel> b) const
{
    if (!a || !b)
    {
        return 0.0;
    }
    const Vector posA = aerospace::GetEcefPosition(a);
    const Vector posB = aerospace::GetEcefPosition(b);
    // Identify higher-altitude node as satellite and lower-altitude node as terminal
    const bool aIsSat = (posA.GetLength() >= posB.GetLength());
    const Vector satPos = aIsSat ? posA : posB;
    const Vector termPos = aIsSat ? posB : posA;
    const Ptr<MobilityModel> termMob = aIsSat ? b : a;
    const double elevDeg = AerospaceSatelliteAttitude::ComputeElevationAngleDeg(termPos, satPos);
    const double freqGHz = m_frequencyHz / 1.0e9;

    double termAbsLatDeg = 36.0;
    double termHeightKm = 0.0;
    if (auto termGeo = DynamicCast<GeocentricConstantPositionMobilityModel>(termMob))
    {
        const Vector geo = termGeo->GetGeographicPosition();
        termAbsLatDeg = std::abs(geo.x);
        termHeightKm = std::max(0.0, geo.z / 1000.0);
    }
    else
    {
        const double r = termPos.GetLength();
        if (r > 1e-6)
        {
            termAbsLatDeg =
                std::asin(std::clamp(std::abs(termPos.z) / r, 0.0, 1.0)) * (180.0 / M_PI);
        }
    }

    double lossDb = 0.0;
    lossDb += ComputeItuP2109MedianBelDb(freqGHz, elevDeg, m_buildingType);
    lossDb += ComputeItuP618RainLossInternal(freqGHz,
                                             elevDeg,
                                             m_rainRateMmHr,
                                             m_rainHeightKm,
                                             termHeightKm,
                                             termAbsLatDeg);
    lossDb += ComputeItuP840CloudLossDb(freqGHz, elevDeg, m_cloudLwcKgM2);
    if (m_enableFaraday)
    {
        lossDb += ComputeFaradayRotationLossDb(freqGHz,
                                               elevDeg,
                                               m_vtecTecU,
                                               m_bParallelTesla,
                                               m_isCircularPol);
    }

    if (m_enableScintillation && m_scintStdDb > 0.0)
    {
        uint32_t idA = a->GetObject<Node>() ? a->GetObject<Node>()->GetId() : 0;
        uint32_t idB = b->GetObject<Node>() ? b->GetObject<Node>()->GetId() : 0;
        if (idA > idB)
        {
            std::swap(idA, idB);
        }
        const uint64_t key = (static_cast<uint64_t>(idA) << 32) | idB;
        const Time now = Simulator::Now();
        auto& st = m_scintMap[key];
        const double dt = std::max(0.0, (now - st.lastTime).GetSeconds());
        const double tau = std::max(1e-3, m_scintCorrTime.GetSeconds());
        const double rho = std::exp(-dt / tau);
        const double innov = m_rng->GetValue(0.0, m_scintStdDb * m_scintStdDb);
        st.valueDb = rho * st.valueDb + std::sqrt(std::max(0.0, 1.0 - rho * rho)) * innov;
        st.lastTime = now;
        // Elevation scaling (stronger scintillation at lower elevation angles)
        const double elScale = 1.0 / std::sqrt(std::max(0.17, std::sin(std::max(5.0, elevDeg) * M_PI / 180.0)));
        lossDb += st.valueDb * elScale;
    }

    return lossDb;
}

double
AerospaceImpairmentPropagationLossModel::DoCalcRxPower(double txPowerDbm,
                                                 Ptr<MobilityModel> a,
                                                 Ptr<MobilityModel> b) const
{
    return txPowerDbm - ComputeTotalImpairmentDb(a, b);
}

int64_t
AerospaceImpairmentPropagationLossModel::DoAssignStreams(int64_t stream)
{
    m_rng->SetStream(stream);
    return 1;
}

} // namespace ns3
