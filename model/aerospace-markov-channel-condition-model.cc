// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-markov-channel-condition-model.h"

#include "aerospace-common.h"
#include "aerospace-satellite-attitude.h"

#include "ns3/double.h"
#include "ns3/enum.h"
#include "ns3/log.h"
#include "ns3/mobility-model.h"
#include "ns3/node.h"
#include "ns3/simulator.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceMarkovChannelConditionModel");
NS_OBJECT_ENSURE_REGISTERED(AerospaceMarkovChannelConditionModel);

TypeId
AerospaceMarkovChannelConditionModel::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::AerospaceMarkovChannelConditionModel")
            .SetParent<ChannelConditionModel>()
            .SetGroupName("Aerospace")
            .AddConstructor<AerospaceMarkovChannelConditionModel>()
            .AddAttribute("Scenario",
                          "3GPP TR 38.811 environment (DenseUrban, Urban, Suburban, Rural).",
                          EnumValue(SUBURBAN),
                          MakeEnumAccessor<Scenario>(&AerospaceMarkovChannelConditionModel::m_scenario),
                          MakeEnumChecker(DENSE_URBAN,
                                          "DenseUrban",
                                          URBAN,
                                          "Urban",
                                          SUBURBAN,
                                          "Suburban",
                                          RURAL,
                                          "Rural"))
            .AddAttribute("CorrelationDistanceM",
                          "Spatial decorrelation distance d_corr [m] for Markov transitions.",
                          DoubleValue(50.0),
                          MakeDoubleAccessor(&AerospaceMarkovChannelConditionModel::m_corrDistanceM),
                          MakeDoubleChecker<double>(1.0))
            .AddAttribute("CorrelationTime",
                          "Temporal decorrelation constant for stationary terminals under LEO.",
                          TimeValue(Seconds(2.0)),
                          MakeTimeAccessor(&AerospaceMarkovChannelConditionModel::m_corrTime),
                          MakeTimeChecker());
    return tid;
}

AerospaceMarkovChannelConditionModel::AerospaceMarkovChannelConditionModel()
{
    m_rng = CreateObject<UniformRandomVariable>();
}

double
AerospaceMarkovChannelConditionModel::ComputeTr38811LosProbability(Scenario scenario, double elevDeg)
{
    // 3GPP TR 38.811 Table 6.6.1-1 LOS probabilities [%] at 10, 20, 30, 40, 50, 60, 70, 80, 90 deg
    static constexpr std::array<double, 9> kDenseUrban = {
        28.2, 33.1, 39.8, 46.8, 53.7, 61.2, 73.8, 82.0, 98.1};
    static constexpr std::array<double, 9> kUrban = {
        24.6, 38.6, 49.3, 61.3, 72.6, 80.5, 91.9, 96.8, 99.2};
    static constexpr std::array<double, 9> kSuburban = {
        78.2, 86.9, 91.9, 92.9, 93.5, 94.0, 94.9, 95.2, 99.8};
    static constexpr std::array<double, 9> kRural = {
        78.2, 86.9, 91.9, 92.9, 93.5, 94.0, 94.9, 95.2, 99.8};

    const auto& tbl = (scenario == DENSE_URBAN) ? kDenseUrban
                      : (scenario == URBAN)     ? kUrban
                      : (scenario == SUBURBAN)  ? kSuburban
                                                : kRural;

    if (elevDeg <= 0.0)
    {
        return 0.0;
    }
    if (elevDeg <= 10.0)
    {
        return (tbl[0] / 100.0) * (elevDeg / 10.0);
    }
    if (elevDeg >= 90.0)
    {
        return tbl[8] / 100.0;
    }
    const double scaled = (elevDeg - 10.0) / 10.0;
    const size_t idx = std::min<size_t>(7, static_cast<size_t>(std::floor(scaled)));
    const double frac = scaled - static_cast<double>(idx);
    const double pct = tbl[idx] * (1.0 - frac) + tbl[idx + 1] * frac;
    return std::clamp(pct / 100.0, 0.0, 1.0);
}

Ptr<ChannelCondition>
AerospaceMarkovChannelConditionModel::GetChannelCondition(Ptr<const MobilityModel> a,
                                                    Ptr<const MobilityModel> b) const
{
    Ptr<ChannelCondition> cond = CreateObject<ChannelCondition>();
    if (!a || !b)
    {
        cond->SetLosCondition(ChannelCondition::LOS);
        return cond;
    }

    const Vector posA = aerospace::GetEcefPosition(a);
    const Vector posB = aerospace::GetEcefPosition(b);
    const bool aIsSat = (posA.GetLength() >= posB.GetLength());
    const Vector satPos = aIsSat ? posA : posB;
    const Vector termPos = aIsSat ? posB : posA;
    const double elevDeg = AerospaceSatelliteAttitude::ComputeElevationAngleDeg(termPos, satPos);
    const double pLos = ComputeTr38811LosProbability(m_scenario, elevDeg);

    uint32_t idA = a->GetObject<Node>() ? a->GetObject<Node>()->GetId() : 0;
    uint32_t idB = b->GetObject<Node>() ? b->GetObject<Node>()->GetId() : 0;
    if (idA > idB)
    {
        std::swap(idA, idB);
    }
    const uint64_t key = (static_cast<uint64_t>(idA) << 32) | idB;
    const Time now = Simulator::Now();
    auto& st = m_stateMap[key];

    if (!st.initialized)
    {
        st.isLos = (m_rng->GetValue(0.0, 1.0) < pLos);
        st.lastUpdateTime = now;
        st.lastTermPos = termPos;
        st.initialized = true;
    }
    else
    {
        const double distMoved = CalculateDistance(termPos, st.lastTermPos);
        const double dt = std::max(0.0, (now - st.lastUpdateTime).GetSeconds());
        // Combined spatial + temporal hazard factor x = d/d_corr + dt/tau_corr
        const double x =
            distMoved / m_corrDistanceM + dt / std::max(1e-3, m_corrTime.GetSeconds());
        if (x > 1e-6)
        {
            // Continuous-time 2-state Markov transition matrix with stationary dist (pLos, 1-pLos):
            //   P(LOS -> NLOS | x) = (1 - pLos) * (1 - exp(-x))
            //   P(NLOS -> LOS | x) = pLos * (1 - exp(-x))
            const double decay = 1.0 - std::exp(-x);
            const double u = m_rng->GetValue(0.0, 1.0);
            if (st.isLos)
            {
                if (u < (1.0 - pLos) * decay)
                {
                    st.isLos = false;
                }
            }
            else
            {
                if (u < pLos * decay)
                {
                    st.isLos = true;
                }
            }
            st.lastUpdateTime = now;
            st.lastTermPos = termPos;
        }
    }

    cond->SetLosCondition(st.isLos ? ChannelCondition::LOS : ChannelCondition::NLOS);
    cond->SetO2iCondition(ChannelCondition::O2O);
    return cond;
}

int64_t
AerospaceMarkovChannelConditionModel::AssignStreams(int64_t stream)
{
    m_rng->SetStream(stream);
    return 1;
}

} // namespace ns3
