// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_FEEDER_LINK_CHANNEL_H
#define AEROSPACE_FEEDER_LINK_CHANNEL_H

#include "aerospace-propagation-loss-model.h"

#include "ns3/error-model.h"
#include "ns3/event-id.h"
#include "ns3/mobility-model.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/object.h"
#include "ns3/point-to-point-channel.h"
#include "ns3/ptr.h"

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Dynamic satellite-to-gateway Feeder Link model (Ka/Q/V-band or Optical).
 *
 * Drives a PointToPointChannel + RateErrorModel between an orbiting satellite and a terrestrial
 * gateway with live slant-range delay d(GW, Sat)/c, minimum-elevation visibility blackout, and
 * instantaneous feeder-link SNR (including ITU-R P.618 rain, ITU-R P.840 cloud, and HPA output
 * back-off / nonlinear distortion for transparent bent-pipe payloads).
 */
class AEROSPACE_EXPORT AerospaceFeederLinkController : public Object
{
  public:
    static TypeId GetTypeId();

    AerospaceFeederLinkController();
    ~AerospaceFeederLinkController() override;
    void DoDispose() override;

    /**
     * @brief Bind satellite and gateway mobility models (and optional P2P channel + error models).
     */
    void Configure(Ptr<const MobilityModel> satMob,
                   Ptr<const MobilityModel> gwMob,
                   Ptr<PointToPointChannel> p2pChannel = nullptr,
                   Ptr<RateErrorModel> satRxErr = nullptr,
                   Ptr<RateErrorModel> gwRxErr = nullptr);

    /**
     * @brief Dynamically switch serving gateway (Feeder-Link Switchover).
     */
    void SwitchGateway(Ptr<const MobilityModel> newGwMob);

    Ptr<const MobilityModel> GetSatelliteMobility() const;
    Ptr<const MobilityModel> GetGatewayMobility() const;

    /**
     * @brief Start/stop periodic delay and visibility updates on the underlying P2P channel.
     */
    void Start(Time updateInterval = MilliSeconds(50));
    void Stop();

    /**
     * @brief Immediately recompute propagation delay, elevation, visibility, and P2P state.
     */
    void UpdateNow();

    double GetCurrentElevationDeg() const;
    double GetCurrentSlantRangeM() const;
    Time GetCurrentOneWayDelay() const;
    bool IsVisible() const;

    /**
     * @brief Compute instantaneous feeder-link SNR [linear] accounting for FSPL, rain/cloud,
     *        gateway EIRP, satellite G/T, bandwidth, and HPA nonlinear OBO penalty.
     */
    double ComputeFeederSnrLinear() const;
    double ComputeFeederSnrDb() const;

    /**
     * @brief Optional rain/cloud impairment model applied to the Ka/Q/V feeder link.
     */
    void SetImpairmentModel(Ptr<AerospaceImpairmentPropagationLossModel> model);

  private:
    void PeriodicUpdate();

    Ptr<const MobilityModel> m_satMob;
    Ptr<const MobilityModel> m_gwMob;
    Ptr<PointToPointChannel> m_p2pChannel;
    Ptr<RateErrorModel> m_satRxErr;
    Ptr<RateErrorModel> m_gwRxErr;
    Ptr<AerospaceImpairmentPropagationLossModel> m_impairment;

    double m_carrierFreqHz{30.0e9};    //!< Ka-band feeder link default (30 GHz)
    double m_bandwidthHz{400.0e6};     //!< Feeder bandwidth [Hz]
    double m_gwEirpDbw{75.0};          //!< Gateway dish EIRP [dBW]
    double m_satGOverTDbK{18.0};       //!< Satellite feeder receiver G/T [dB/K]
    double m_minGwElevationDeg{5.0};   //!< Minimum GW tracking elevation [deg]
    double m_hpaOboPenaltyDb{1.5};     //!< Bent-pipe TWTA/SSPA nonlinear OBO SNR penalty [dB]
    Time m_updateInterval{MilliSeconds(50)};
    EventId m_updateEvent;

    double m_lastElevDeg{90.0};
    double m_lastRangeM{0.0};
    bool m_isVisible{true};
};

} // namespace ns3

#endif // AEROSPACE_FEEDER_LINK_CHANNEL_H
