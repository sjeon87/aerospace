// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_ISL_TOPOLOGY_H
#define AEROSPACE_ISL_TOPOLOGY_H

#include "ns3/error-model.h"
#include "ns3/event-id.h"
#include "ns3/mobility-model.h"
#include "ns3/node-container.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/object.h"
#include "ns3/point-to-point-channel.h"

#include <cstdint>
#include <vector>

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Dynamic Inter-Satellite Link (ISL) mesh manager and shortest-path router.
 *
 * Models both permanent intra-plane ISLs and dynamic inter-plane ISLs (which automatically
 * shut down above polar seam latitude MaxInterPlaneLatitudeDeg or beyond MaxIslRangeM).
 * Periodically updates underlying PointToPointChannel propagation delays to exact live
 * inter-satellite distance d(Sat_i, Sat_j)/c and provides Dijkstra shortest-path routing.
 */
class AEROSPACE_EXPORT AerospaceIslTopology : public Object
{
  public:
    struct IslLink
    {
        uint32_t satA{0};
        uint32_t satB{0};
        bool isInterPlane{false};
        bool isActive{true};
        double lastRangeM{0.0};
        Time lastDelay{Seconds(0)};
        Ptr<PointToPointChannel> channel;
        Ptr<RateErrorModel> errA;
        Ptr<RateErrorModel> errB;
    };

    struct PathResult
    {
        bool reachable{false};
        std::vector<uint32_t> hops; //!< Sequence of satellite indices [src, ..., dst]
        Time totalDelay{Seconds(0)};
        double totalDistanceM{0.0};
    };

    static TypeId GetTypeId();

    AerospaceIslTopology();
    ~AerospaceIslTopology() override;
    void DoDispose() override;

    /**
     * @brief Register satellite nodes (with MobilityModel aggregated) forming the ISL mesh.
     */
    void SetSatellites(const NodeContainer& satNodes);

    /**
     * @brief Add an ISL edge between satellite indices @p satA and @p satB.
     */
    void AddIslLink(uint32_t satA,
                    uint32_t satB,
                    bool isInterPlane,
                    Ptr<PointToPointChannel> channel = nullptr,
                    Ptr<RateErrorModel> errA = nullptr,
                    Ptr<RateErrorModel> errB = nullptr);

    /**
     * @brief Convenience builder for a Walker constellation grid (numPlanes x satsPerPlane)
     *        creating intra-plane rings + inter-plane cross-links.
     */
    void BuildWalkerMesh(uint32_t numPlanes, uint32_t satsPerPlane, bool wrapSeam = false);

    /**
     * @brief Start/stop periodic ISL delay and polar-shutdown updates.
     */
    void Start(Time updateInterval = MilliSeconds(100));
    void Stop();
    void UpdateTopology();

    /**
     * @brief Compute minimum-delay shortest path across currently active ISLs using Dijkstra.
     */
    PathResult ComputeShortestPath(uint32_t srcSatIdx, uint32_t dstSatIdx) const;

    const std::vector<IslLink>& GetLinks() const;
    uint32_t GetActiveLinkCount() const;

  private:
    void PeriodicUpdate();

    std::vector<Ptr<Node>> m_sats;
    std::vector<IslLink> m_links;

    double m_maxInterPlaneLatDeg{65.0}; //!< Shut down inter-plane ISLs above +/-65 deg latitude
    double m_maxIslRangeM{5500000.0};   //!< Max optical ISL slant range [m] (5,500 km)
    Time m_updateInterval{MilliSeconds(100)};
    EventId m_updateEvent;
};

} // namespace ns3

#endif // AEROSPACE_ISL_TOPOLOGY_H
