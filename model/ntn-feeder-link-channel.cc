// SPDX-License-Identifier: GPL-2.0-only

#include "ntn-feeder-link-channel.h"

#include "ntn-common.h"
#include "ntn-satellite-attitude.h"

#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/simulator.h"

#include <cmath>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("NtnFeederLinkController");
NS_OBJECT_ENSURE_REGISTERED(NtnFeederLinkController);

TypeId
NtnFeederLinkController::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::NtnFeederLinkController")
            .SetParent<Object>()
            .SetGroupName("Ntn")
            .AddConstructor<NtnFeederLinkController>()
            .AddAttribute("CarrierFrequencyHz",
                          "Feeder link carrier frequency [Hz] (default 30 GHz Ka-band).",
                          DoubleValue(30.0e9),
                          MakeDoubleAccessor(&NtnFeederLinkController::m_carrierFreqHz),
                          MakeDoubleChecker<double>(1e8))
            .AddAttribute("BandwidthHz",
                          "Feeder link channel bandwidth [Hz] (default 400 MHz).",
                          DoubleValue(400.0e6),
                          MakeDoubleAccessor(&NtnFeederLinkController::m_bandwidthHz),
                          MakeDoubleChecker<double>(1e5))
            .AddAttribute("GatewayEirpDbw",
                          "Gateway antenna EIRP [dBW] (default 75 dBW).",
                          DoubleValue(75.0),
                          MakeDoubleAccessor(&NtnFeederLinkController::m_gwEirpDbw),
                          MakeDoubleChecker<double>())
            .AddAttribute("SatelliteGOverTDbK",
                          "Satellite feeder receive G/T [dB/K] (default 18 dB/K).",
                          DoubleValue(18.0),
                          MakeDoubleAccessor(&NtnFeederLinkController::m_satGOverTDbK),
                          MakeDoubleChecker<double>())
            .AddAttribute("MinGatewayElevationDeg",
                          "Minimum gateway elevation angle [deg] before feeder blackout.",
                          DoubleValue(5.0),
                          MakeDoubleAccessor(&NtnFeederLinkController::m_minGwElevationDeg),
                          MakeDoubleChecker<double>(-90.0, 90.0))
            .AddAttribute("HpaOboPenaltyDb",
                          "Transparent HPA nonlinear output back-off SNR penalty [dB].",
                          DoubleValue(1.5),
                          MakeDoubleAccessor(&NtnFeederLinkController::m_hpaOboPenaltyDb),
                          MakeDoubleChecker<double>(0.0));
    return tid;
}

NtnFeederLinkController::NtnFeederLinkController() = default;

NtnFeederLinkController::~NtnFeederLinkController()
{
    Stop();
}

void
NtnFeederLinkController::DoDispose()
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
NtnFeederLinkController::Configure(Ptr<const MobilityModel> satMob,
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
NtnFeederLinkController::SwitchGateway(Ptr<const MobilityModel> newGwMob)
{
    m_gwMob = newGwMob;
    UpdateNow();
}

Ptr<const MobilityModel>
NtnFeederLinkController::GetSatelliteMobility() const
{
    return m_satMob;
}

Ptr<const MobilityModel>
NtnFeederLinkController::GetGatewayMobility() const
{
    return m_gwMob;
}

void
NtnFeederLinkController::SetImpairmentModel(Ptr<NtnImpairmentPropagationLossModel> model)
{
    m_impairment = model;
}

void
NtnFeederLinkController::Start(Time updateInterval)
{
    m_updateInterval = updateInterval;
    Stop();
    UpdateNow();
    if (m_updateInterval > Time(0))
    {
        m_updateEvent =
            Simulator::Schedule(m_updateInterval, &NtnFeederLinkController::PeriodicUpdate, this);
    }
}

void
NtnFeederLinkController::Stop()
{
    if (m_updateEvent.IsPending())
    {
        Simulator::Cancel(m_updateEvent);
    }
}

void
NtnFeederLinkController::PeriodicUpdate()
{
    UpdateNow();
    if (m_updateInterval > Time(0))
    {
        m_updateEvent =
            Simulator::Schedule(m_updateInterval, &NtnFeederLinkController::PeriodicUpdate, this);
    }
}

void
NtnFeederLinkController::UpdateNow()
{
    if (!m_satMob || !m_gwMob)
    {
        return;
    }
    const Vector satPos = ntn::GetEcefPosition(m_satMob);
    const Vector gwPos = ntn::GetEcefPosition(m_gwMob);
    m_lastRangeM = CalculateDistance(satPos, gwPos);
    m_lastElevDeg = NtnSatelliteAttitude::ComputeElevationAngleDeg(gwPos, satPos);
    m_isVisible = (m_lastElevDeg >= m_minGwElevationDeg);

    const Time delay = Seconds(m_lastRangeM / ntn::SPEED_OF_LIGHT_MPS);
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
NtnFeederLinkController::GetCurrentElevationDeg() const
{
    return m_lastElevDeg;
}

double
NtnFeederLinkController::GetCurrentSlantRangeM() const
{
    return m_lastRangeM;
}

Time
NtnFeederLinkController::GetCurrentOneWayDelay() const
{
    if (!m_satMob || !m_gwMob)
    {
        return Seconds(0);
    }
    const double d =
        CalculateDistance(ntn::GetEcefPosition(m_satMob), ntn::GetEcefPosition(m_gwMob));
    return Seconds(d / ntn::SPEED_OF_LIGHT_MPS);
}

bool
NtnFeederLinkController::IsVisible() const
{
    return m_isVisible;
}

double
NtnFeederLinkController::ComputeFeederSnrDb() const
{
    if (!m_satMob || !m_gwMob)
    {
        return 100.0;
    }
    const Vector satPos = ntn::GetEcefPosition(m_satMob);
    const Vector gwPos = ntn::GetEcefPosition(m_gwMob);
    const double elevDeg = NtnSatelliteAttitude::ComputeElevationAngleDeg(gwPos, satPos);
    if (elevDeg < m_minGwElevationDeg)
    {
        return -50.0; // Feeder blackout
    }
    const double dM = std::max(1.0, CalculateDistance(satPos, gwPos));
    const double fsplDb =
        20.0 * std::log10(4.0 * M_PI * dM * m_carrierFreqHz / ntn::SPEED_OF_LIGHT_MPS);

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
NtnFeederLinkController::ComputeFeederSnrLinear() const
{
    return std::pow(10.0, ComputeFeederSnrDb() / 10.0);
}

} // namespace ns3
