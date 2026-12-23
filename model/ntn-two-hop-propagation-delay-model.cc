// SPDX-License-Identifier: GPL-2.0-only

#include "ntn-two-hop-propagation-delay-model.h"

#include "ntn-common.h"

#include "ns3/log.h"

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("NtnTwoHopPropagationDelayModel");
NS_OBJECT_ENSURE_REGISTERED(NtnTwoHopPropagationDelayModel);

TypeId
NtnTwoHopPropagationDelayModel::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::NtnTwoHopPropagationDelayModel")
            .SetParent<PropagationDelayModel>()
            .SetGroupName("Ntn")
            .AddConstructor<NtnTwoHopPropagationDelayModel>()
            .AddAttribute("TransponderProcessingDelay",
                          "Bent-pipe transparent RF transponder group delay (default 10 us).",
                          TimeValue(MicroSeconds(10)),
                          MakeTimeAccessor(
                              &NtnTwoHopPropagationDelayModel::SetTransponderProcessingDelay,
                              &NtnTwoHopPropagationDelayModel::GetTransponderProcessingDelay),
                          MakeTimeChecker());
    return tid;
}

NtnTwoHopPropagationDelayModel::NtnTwoHopPropagationDelayModel() = default;

void
NtnTwoHopPropagationDelayModel::SetGatewayForSatellite(Ptr<const MobilityModel> satMob,
                                                       Ptr<const MobilityModel> gwMob)
{
    NS_ABORT_MSG_IF(!satMob, "satMob must be non-null");
    if (gwMob)
    {
        m_satToGwMap[PeekPointer(satMob)] = gwMob;
    }
    else
    {
        m_satToGwMap.erase(PeekPointer(satMob));
    }
}

void
NtnTwoHopPropagationDelayModel::SwitchGateway(Ptr<const MobilityModel> satMob,
                                              Ptr<const MobilityModel> newGwMob)
{
    SetGatewayForSatellite(satMob, newGwMob);
}

Ptr<const MobilityModel>
NtnTwoHopPropagationDelayModel::GetGatewayForSatellite(Ptr<const MobilityModel> satMob) const
{
    auto it = m_satToGwMap.find(PeekPointer(satMob));
    return (it != m_satToGwMap.end()) ? it->second : nullptr;
}

Time
NtnTwoHopPropagationDelayModel::GetFeederOneWayDelay(Ptr<const MobilityModel> satMob) const
{
    Ptr<const MobilityModel> gwMob = GetGatewayForSatellite(satMob);
    if (!gwMob || !satMob)
    {
        return Seconds(0);
    }
    const double dFeederM =
        CalculateDistance(ntn::GetEcefPosition(satMob), ntn::GetEcefPosition(gwMob));
    return Seconds(dFeederM / ntn::SPEED_OF_LIGHT_MPS) + m_transponderDelay;
}

Time
NtnTwoHopPropagationDelayModel::GetFeederRoundTripDelay(Ptr<const MobilityModel> satMob) const
{
    return GetFeederOneWayDelay(satMob) * 2;
}

void
NtnTwoHopPropagationDelayModel::SetTransponderProcessingDelay(Time delay)
{
    m_transponderDelay = delay;
}

Time
NtnTwoHopPropagationDelayModel::GetTransponderProcessingDelay() const
{
    return m_transponderDelay;
}

Time
NtnTwoHopPropagationDelayModel::GetDelay(Ptr<MobilityModel> a, Ptr<MobilityModel> b) const
{
    if (!a || !b)
    {
        return Seconds(0);
    }
    const Vector posA = ntn::GetEcefPosition(a);
    const Vector posB = ntn::GetEcefPosition(b);
    const double serviceDistM = CalculateDistance(posA, posB);
    Time total = Seconds(serviceDistM / ntn::SPEED_OF_LIGHT_MPS);

    // Check if either endpoint is a transparent satellite bound to a terrestrial gateway
    if (Ptr<const MobilityModel> gwA = GetGatewayForSatellite(a))
    {
        total += Seconds(CalculateDistance(posA, ntn::GetEcefPosition(gwA)) /
                         ntn::SPEED_OF_LIGHT_MPS) +
                 m_transponderDelay;
    }
    else if (Ptr<const MobilityModel> gwB = GetGatewayForSatellite(b))
    {
        total += Seconds(CalculateDistance(posB, ntn::GetEcefPosition(gwB)) /
                         ntn::SPEED_OF_LIGHT_MPS) +
                 m_transponderDelay;
    }
    return total;
}

int64_t
NtnTwoHopPropagationDelayModel::DoAssignStreams(int64_t /*stream*/)
{
    return 0;
}

} // namespace ns3
