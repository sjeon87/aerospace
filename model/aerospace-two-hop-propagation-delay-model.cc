// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-two-hop-propagation-delay-model.h"

#include "aerospace-common.h"

#include "ns3/log.h"

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceTwoHopPropagationDelayModel");
NS_OBJECT_ENSURE_REGISTERED(AerospaceTwoHopPropagationDelayModel);

TypeId
AerospaceTwoHopPropagationDelayModel::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::AerospaceTwoHopPropagationDelayModel")
            .SetParent<PropagationDelayModel>()
            .SetGroupName("Aerospace")
            .AddConstructor<AerospaceTwoHopPropagationDelayModel>()
            .AddAttribute("TransponderProcessingDelay",
                          "Bent-pipe transparent RF transponder group delay (default 10 us).",
                          TimeValue(MicroSeconds(10)),
                          MakeTimeAccessor(
                              &AerospaceTwoHopPropagationDelayModel::SetTransponderProcessingDelay,
                              &AerospaceTwoHopPropagationDelayModel::GetTransponderProcessingDelay),
                          MakeTimeChecker());
    return tid;
}

AerospaceTwoHopPropagationDelayModel::AerospaceTwoHopPropagationDelayModel() = default;

void
AerospaceTwoHopPropagationDelayModel::SetGatewayForSatellite(Ptr<const MobilityModel> satMob,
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
AerospaceTwoHopPropagationDelayModel::SwitchGateway(Ptr<const MobilityModel> satMob,
                                              Ptr<const MobilityModel> newGwMob)
{
    SetGatewayForSatellite(satMob, newGwMob);
}

Ptr<const MobilityModel>
AerospaceTwoHopPropagationDelayModel::GetGatewayForSatellite(Ptr<const MobilityModel> satMob) const
{
    auto it = m_satToGwMap.find(PeekPointer(satMob));
    return (it != m_satToGwMap.end()) ? it->second : nullptr;
}

Time
AerospaceTwoHopPropagationDelayModel::GetFeederOneWayDelay(Ptr<const MobilityModel> satMob) const
{
    Ptr<const MobilityModel> gwMob = GetGatewayForSatellite(satMob);
    if (!gwMob || !satMob)
    {
        return Seconds(0);
    }
    const double dFeederM =
        CalculateDistance(aerospace::GetEcefPosition(satMob), aerospace::GetEcefPosition(gwMob));
    return Seconds(dFeederM / aerospace::SPEED_OF_LIGHT_MPS) + m_transponderDelay;
}

Time
AerospaceTwoHopPropagationDelayModel::GetFeederRoundTripDelay(Ptr<const MobilityModel> satMob) const
{
    return GetFeederOneWayDelay(satMob) * 2;
}

void
AerospaceTwoHopPropagationDelayModel::SetTransponderProcessingDelay(Time delay)
{
    m_transponderDelay = delay;
}

Time
AerospaceTwoHopPropagationDelayModel::GetTransponderProcessingDelay() const
{
    return m_transponderDelay;
}

Time
AerospaceTwoHopPropagationDelayModel::GetDelay(Ptr<MobilityModel> a, Ptr<MobilityModel> b) const
{
    if (!a || !b)
    {
        return Seconds(0);
    }
    const Vector posA = aerospace::GetEcefPosition(a);
    const Vector posB = aerospace::GetEcefPosition(b);
    const double serviceDistM = CalculateDistance(posA, posB);
    Time total = Seconds(serviceDistM / aerospace::SPEED_OF_LIGHT_MPS);

    // Check if either endpoint is a transparent satellite bound to a terrestrial gateway
    if (Ptr<const MobilityModel> gwA = GetGatewayForSatellite(a))
    {
        total += Seconds(CalculateDistance(posA, aerospace::GetEcefPosition(gwA)) /
                         aerospace::SPEED_OF_LIGHT_MPS) +
                 m_transponderDelay;
    }
    else if (Ptr<const MobilityModel> gwB = GetGatewayForSatellite(b))
    {
        total += Seconds(CalculateDistance(posB, aerospace::GetEcefPosition(gwB)) /
                         aerospace::SPEED_OF_LIGHT_MPS) +
                 m_transponderDelay;
    }
    return total;
}

int64_t
AerospaceTwoHopPropagationDelayModel::DoAssignStreams(int64_t /*stream*/)
{
    return 0;
}

} // namespace ns3
