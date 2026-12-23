// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_TWO_HOP_PROPAGATION_DELAY_MODEL_H
#define AEROSPACE_TWO_HOP_PROPAGATION_DELAY_MODEL_H

#include "ns3/mobility-model.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/propagation-delay-model.h"

#include <cstdint>
#include <unordered_map>

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Transparent (bent-pipe) 2-hop NTN propagation delay model.
 *
 * For any registered satellite node paired with a terrestrial Gateway (GW), computes:
 *   T_2hop(t) = d(GW, Sat) / c + T_transponder + d(Sat, UE) / c
 * Supports dynamic Feeder-Link Switchover via SwitchGateway() and automatically falls back
 * to 1-hop speed-of-light delay d(a, b) / c for unregistered / regenerative links.
 */
class AEROSPACE_EXPORT AerospaceTwoHopPropagationDelayModel : public PropagationDelayModel
{
  public:
    static TypeId GetTypeId();

    AerospaceTwoHopPropagationDelayModel();
    ~AerospaceTwoHopPropagationDelayModel() override = default;

    /**
     * @brief Bind a satellite mobility (identified by its Node ID or raw pointer) to a
     *        terrestrial Gateway mobility for transparent 2-hop delay computation.
     */
    void SetGatewayForSatellite(Ptr<const MobilityModel> satMob, Ptr<const MobilityModel> gwMob);

    /**
     * @brief Dynamically switch the serving Gateway of a satellite (Feeder-Link Switchover).
     */
    void SwitchGateway(Ptr<const MobilityModel> satMob, Ptr<const MobilityModel> newGwMob);

    /**
     * @brief Retrieve the current Gateway mobility bound to @p satMob (nullptr if regenerative).
     */
    Ptr<const MobilityModel> GetGatewayForSatellite(Ptr<const MobilityModel> satMob) const;

    /**
     * @brief Compute instantaneous 1-way feeder-link delay d(GW, Sat)/c + T_transponder.
     */
    Time GetFeederOneWayDelay(Ptr<const MobilityModel> satMob) const;

    /**
     * @brief Compute 2-way common TA = 2 * (d(GW, Sat)/c + T_transponder) for SIB19 ta-Info.
     */
    Time GetFeederRoundTripDelay(Ptr<const MobilityModel> satMob) const;

    void SetTransponderProcessingDelay(Time delay);
    Time GetTransponderProcessingDelay() const;

    Time GetDelay(Ptr<MobilityModel> a, Ptr<MobilityModel> b) const override;

  private:
    int64_t DoAssignStreams(int64_t stream) override;

    Time m_transponderDelay{MicroSeconds(10)}; //!< Onboard bent-pipe RF transponder delay
    std::unordered_map<const MobilityModel*, Ptr<const MobilityModel>> m_satToGwMap;
};

} // namespace ns3

#endif // AEROSPACE_TWO_HOP_PROPAGATION_DELAY_MODEL_H
