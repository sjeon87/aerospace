// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-feeder-link-channel.h"

#include "aerospace-common.h"
#include "aerospace-satellite-attitude.h"

#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/simulator.h"

#include <cmath>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceFeederLinkController");
NS_OBJECT_ENSURE_REGISTERED(AerospaceFeederLinkController);

TypeId
AerospaceFeederLinkController::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::AerospaceFeederLinkController")
            .SetParent<Object>()
            .SetGroupName("Aerospace")
            .AddConstructor<AerospaceFeederLinkController>()
            .AddAttribute("CarrierFrequencyHz",
                          "Feeder link carrier frequency [Hz] (default 30 GHz Ka-band).",
                          DoubleValue(30.0e9),
                          MakeDoubleAccessor(&AerospaceFeederLinkController::m_carrierFreqHz),
                          MakeDoubleChecker<double>(1e8))
            .AddAttribute("BandwidthHz",
                          "Feeder link channel bandwidth [Hz] (default 400 MHz).",
                          DoubleValue(400.0e6),
                          MakeDoubleAccessor(&AerospaceFeederLinkController::m_bandwidthHz),
                          MakeDoubleChecker<double>(1e5))
            .AddAttribute("GatewayEirpDbw",
                          "Gateway antenna EIRP [dBW] (default 75 dBW).",
                          DoubleValue(75.0),
                          MakeDoubleAccessor(&AerospaceFeederLinkController::m_gwEirpDbw),
                          MakeDoubleChecker<double>())
            .AddAttribute("SatelliteGOverTDbK",
                          "Satellite feeder receive G/T [dB/K] (default 18 dB/K).",
                          DoubleValue(18.0),
                          MakeDoubleAccessor(&AerospaceFeederLinkController::m_satGOverTDbK),
                          MakeDoubleChecker<double>())
            .AddAttribute("MinGatewayElevationDeg",
                          "Minimum gateway elevation angle [deg] before feeder blackout.",
                          DoubleValue(5.0),
                          MakeDoubleAccessor(&AerospaceFeederLinkController::m_minGwElevationDeg),
                          MakeDoubleChecker<double>(-90.0, 90.0))
            .AddAttribute("HpaOboPenaltyDb",
                          "Transparent HPA nonlinear output back-off SNR penalty [dB].",
                          DoubleValue(1.5),
                          MakeDoubleAccessor(&AerospaceFeederLinkController::m_hpaOboPenaltyDb),
                          MakeDoubleChecker<double>(0.0));
    return tid;
}

AerospaceFeederLinkController::AerospaceFeederLinkController() = default;

AerospaceFeederLinkController::~AerospaceFeederLinkController()
{
    Stop();
}

void
AerospaceFeederLinkController::DoDispose()
{
    Stop();
    m_satMob = nullptr;
    m_gwMob = nullptr;
    m_p2pChannel = nullptr;
    m_satRxErr = nullptr;
    m_gwRxErr = nullptr;
    m_impairment = nullptr;
    Object::DoDispose();
}

void
AerospaceFeederLinkController::Configure(Ptr<const MobilityModel> satMob,
                                   Ptr<const MobilityModel> gwMob,
                                   Ptr<PointToPointChannel> p2pChannel,
                                   Ptr<RateErrorModel> satRxErr,
                                   Ptr<RateErrorModel> gwRxErr)
{
    m_satMob = satMob;
    m_gwMob = gwMob;
    m_p2pChannel = p2pChannel;
    m_satRxErr = satRxErr;
    m_gwRxErr = gwRxErr;
    UpdateNow();
}

void
AerospaceFeederLinkController::SwitchGateway(Ptr<const MobilityModel> newGwMob)
{
    m_gwMob = newGwMob;
    UpdateNow();
}

Ptr<const MobilityModel>
AerospaceFeederLinkController::GetSatelliteMobility() const
{
    return m_satMob;
}

Ptr<const MobilityModel>
AerospaceFeederLinkController::GetGatewayMobility() const
{
    return m_gwMob;
}

void
AerospaceFeederLinkController::SetImpairmentModel(Ptr<AerospaceImpairmentPropagationLossModel> model)
{
    m_impairment = model;
}

void
AerospaceFeederLinkController::Start(Time updateInterval)
{
    m_updateInterval = updateInterval;
    Stop();
    UpdateNow();
    if (m_updateInterval > Time(0))
    {
        m_updateEvent =
            Simulator::Schedule(m_updateInterval, &AerospaceFeederLinkController::PeriodicUpdate, this);
    }
}

void
AerospaceFeederLinkController::Stop()
{
    if (m_updateEvent.IsPending())
    {
        Simulator::Cancel(m_updateEvent);
    }
}

void
AerospaceFeederLinkController::PeriodicUpdate()
{
    UpdateNow();
    if (m_updateInterval > Time(0))
    {
        m_updateEvent =
            Simulator::Schedule(m_updateInterval, &AerospaceFeederLinkController::PeriodicUpdate, this);
    }
}

void
AerospaceFeederLinkController::UpdateNow()
{
    if (!m_satMob || !m_gwMob)
    {
        return;
    }
    const Vector satPos = aerospace::GetEcefPosition(m_satMob);
    const Vector gwPos = aerospace::GetEcefPosition(m_gwMob);
    m_lastRangeM = CalculateDistance(satPos, gwPos);
    m_lastElevDeg = AerospaceSatelliteAttitude::ComputeElevationAngleDeg(gwPos, satPos);
    m_isVisible = (m_lastElevDeg >= m_minGwElevationDeg);

    const Time delay = Seconds(m_lastRangeM / aerospace::SPEED_OF_LIGHT_MPS);
    if (m_p2pChannel)
    {
        m_p2pChannel->SetAttribute("Delay", TimeValue(delay));
    }
    const double errRate = m_isVisible ? 0.0 : 1.0;
    if (m_satRxErr)
    {
        m_satRxErr->SetRate(errRate);
    }
    if (m_gwRxErr)
    {
        m_gwRxErr->SetRate(errRate);
    }
}

double
AerospaceFeederLinkController::GetCurrentElevationDeg() const
{
    return m_lastElevDeg;
}

double
AerospaceFeederLinkController::GetCurrentSlantRangeM() const
{
    return m_lastRangeM;
}

Time
AerospaceFeederLinkController::GetCurrentOneWayDelay() const
{
    if (!m_satMob || !m_gwMob)
    {
        return Seconds(0);
    }
    const double d =
        CalculateDistance(aerospace::GetEcefPosition(m_satMob), aerospace::GetEcefPosition(m_gwMob));
    return Seconds(d / aerospace::SPEED_OF_LIGHT_MPS);
}

bool
AerospaceFeederLinkController::IsVisible() const
{
    return m_isVisible;
}

double
AerospaceFeederLinkController::ComputeFeederSnrDb() const
{
    if (!m_satMob || !m_gwMob)
    {
        return 100.0;
    }
    const Vector satPos = aerospace::GetEcefPosition(m_satMob);
    const Vector gwPos = aerospace::GetEcefPosition(m_gwMob);
    const double elevDeg = AerospaceSatelliteAttitude::ComputeElevationAngleDeg(gwPos, satPos);
    if (elevDeg < m_minGwElevationDeg)
    {
        return -50.0; // Feeder blackout
    }
    const double dM = std::max(1.0, CalculateDistance(satPos, gwPos));
    const double fsplDb =
        20.0 * std::log10(4.0 * M_PI * dM * m_carrierFreqHz / aerospace::SPEED_OF_LIGHT_MPS);

    double extraLossDb = 0.0;
    if (m_impairment)
    {
        extraLossDb = m_impairment->ComputeTotalImpairmentDb(
            ConstCast<MobilityModel>(m_satMob),
            ConstCast<MobilityModel>(m_gwMob));
    }

    // Link budget: C/N0 [dB-Hz] = EIRP [dBW] - FSPL - extraLoss + G/T [dB/K] - k_B (-228.6 dBW/K/Hz)
    constexpr double BOLTZMANN_DBW_K_HZ = -228.599;
    const double cn0DbHz =
        m_gwEirpDbw - fsplDb - extraLossDb + m_satGOverTDbK - BOLTZMANN_DBW_K_HZ;
    const double snrDb = cn0DbHz - 10.0 * std::log10(m_bandwidthHz) - m_hpaOboPenaltyDb;
    return snrDb;
}

double
AerospaceFeederLinkController::ComputeFeederSnrLinear() const
{
    return std::pow(10.0, ComputeFeederSnrDb() / 10.0);
}

} // namespace ns3
