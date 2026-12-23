// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_MARKOV_CHANNEL_CONDITION_MODEL_H
#define AEROSPACE_MARKOV_CHANNEL_CONDITION_MODEL_H

#include "ns3/channel-condition-model.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/random-variable-stream.h"

#include <cstdint>
#include <unordered_map>

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Elevation-angle-dependent 2-state Markov (LOS <-> NLOS) channel condition model for NTN.
 *
 * Implements the 3GPP TR 38.811 Table 6.6.1-1 elevation-dependent LOS probability P_LOS(el) as
 * the stationary distribution of a continuous-time / distance-correlated 2-state Markov chain
 * (Lutz / Prieto-Cerdeira model), ensuring physically smooth LOS/NLOS transitions during
 * moving UE trajectories and rising/setting LEO satellite passes.
 */
class AEROSPACE_EXPORT AerospaceMarkovChannelConditionModel : public ChannelConditionModel
{
  public:
    enum Scenario : uint8_t
    {
        DENSE_URBAN = 0,
        URBAN = 1,
        SUBURBAN = 2,
        RURAL = 3,
    };

    static TypeId GetTypeId();

    AerospaceMarkovChannelConditionModel();
    ~AerospaceMarkovChannelConditionModel() override = default;

    Ptr<ChannelCondition> GetChannelCondition(Ptr<const MobilityModel> a,
                                              Ptr<const MobilityModel> b) const override;
    int64_t AssignStreams(int64_t stream) override;

    /**
     * @brief Interpolate 3GPP TR 38.811 Table 6.6.1-1 LOS probability for given scenario & elevation.
     */
    static double ComputeTr38811LosProbability(Scenario scenario, double elevDeg);

  private:
    struct LinkState
    {
        bool initialized{false};
        bool isLos{true};
        Time lastUpdateTime{Seconds(0)};
        Vector lastTermPos{0, 0, 0};
    };

    Scenario m_scenario{SUBURBAN};
    double m_corrDistanceM{50.0}; //!< Spatial correlation distance d_corr [m]
    Time m_corrTime{Seconds(2.0)}; //!< Temporal correlation time for stationary UEs under LEO
    Ptr<UniformRandomVariable> m_rng;
    mutable std::unordered_map<uint64_t, LinkState> m_stateMap;
};

} // namespace ns3

#endif // AEROSPACE_MARKOV_CHANNEL_CONDITION_MODEL_H
