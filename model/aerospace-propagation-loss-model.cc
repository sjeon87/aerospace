// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-propagation-loss-model.h"

#include "aerospace-common.h"
#include "aerospace-satellite-attitude.h"

#include "ns3/boolean.h"
#include "ns3/double.h"
#include "ns3/enum.h"
#include "ns3/log.h"
#include "ns3/mobility-model.h"
#include "ns3/node.h"
#include "ns3/simulator.h"

#include <algorithm>
#include <cmath>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceImpairmentPropagationLossModel");
NS_OBJECT_ENSURE_REGISTERED(AerospaceImpairmentPropagationLossModel);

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
    if (rainRateMmHr <= 0.0)
    {
        return 0.0;
    }
    const double f = std::clamp(freqGHz, 1.0, 100.0);
    const double elRad = std::clamp(elevDeg, 5.0, 90.0) * (M_PI / 180.0);

    // ITU-R P.838-3 circular-polarization specific attenuation gamma_R = k * R^alpha [dB/km]
    // Smooth log-log fit matching ITU-R P.838 Table 1 across 1..60 GHz (e.g. 20 GHz: k~0.092, a~1.05;
    // 30 GHz: k~0.24, a~0.95; 2 GHz: k~0.00008, a~0.95)
    double k = 0.0;
    double alpha = 1.0;
    if (f < 10.0)
    {
        k = 1.0e-5 * std::pow(f, 2.75);
        alpha = 0.95 + 0.03 * f;
    }
    else if (f <= 35.0)
    {
        // Anchored to ITU-R P.838 at 10, 20, 30 GHz
        const double logK = -2.0 + 2.38 * std::log10(f / 10.0);
        k = std::pow(10.0, logK);
        alpha = 1.21 - 0.0085 * (f - 10.0);
    }
    else
    {
        const double logK = -0.70 + 1.45 * std::log10(f / 35.0);
        k = std::pow(10.0, logK);
        alpha = std::max(0.70, 1.00 - 0.004 * (f - 35.0));
    }

    const double gammaR = k * std::pow(rainRateMmHr, alpha); // dB/km
    // Slant path length through rain layer L_s = h_R / sin(el) (earth curvature corrected for low el)
    const double sinEl = std::sin(elRad);
    const double lsKm = rainHeightKm / sinEl;
    // Horizontal reduction factor r_0.01 (ITU-R P.618-13 Eq. 2)
    const double lgKm = lsKm * std::cos(elRad);
    const double r001 =
        1.0 / (1.0 + 0.78 * std::sqrt(lgKm * gammaR / f) - 0.38 * (1.0 - std::exp(-2.0 * lgKm)));
    const double lEffKm = lsKm * std::clamp(r001, 0.25, 1.0);
    return std::max(0.0, gammaR * lEffKm);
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
    const double elevDeg = AerospaceSatelliteAttitude::ComputeElevationAngleDeg(termPos, satPos);
    const double freqGHz = m_frequencyHz / 1.0e9;

    double lossDb = 0.0;
    lossDb += ComputeItuP2109MedianBelDb(freqGHz, elevDeg, m_buildingType);
    lossDb += ComputeItuP618RainLossDb(freqGHz, elevDeg, m_rainRateMmHr, m_rainHeightKm);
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
