// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-isl-topology.h"

#include "aerospace-common.h"
#include "aerospace-sgp4-mobility-model.h"

#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/simulator.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceIslTopology");
NS_OBJECT_ENSURE_REGISTERED(AerospaceIslTopology);

TypeId
AerospaceIslTopology::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::AerospaceIslTopology")
            .SetParent<Object>()
            .SetGroupName("Aerospace")
            .AddConstructor<AerospaceIslTopology>()
            .AddAttribute("MaxInterPlaneLatitudeDeg",
                          "Polar shutdown latitude [deg] above which inter-plane ISLs turn off.",
                          DoubleValue(65.0),
                          MakeDoubleAccessor(&AerospaceIslTopology::m_maxInterPlaneLatDeg),
                          MakeDoubleChecker<double>(0.0, 90.0))
            .AddAttribute("MaxIslRangeM",
                          "Maximum inter-satellite link slant range [m] (default 5500 km).",
                          DoubleValue(5500000.0),
                          MakeDoubleAccessor(&AerospaceIslTopology::m_maxIslRangeM),
                          MakeDoubleChecker<double>(1000.0));
    return tid;
}

AerospaceIslTopology::AerospaceIslTopology() = default;

AerospaceIslTopology::~AerospaceIslTopology()
{
    Stop();
}

void
AerospaceIslTopology::DoDispose()
{
    Stop();
    m_sats.clear();
    m_links.clear();
    Object::DoDispose();
}

void
AerospaceIslTopology::SetSatellites(const NodeContainer& satNodes)
{
    m_sats.clear();
    m_sats.reserve(satNodes.GetN());
    for (uint32_t i = 0; i < satNodes.GetN(); ++i)
    {
        m_sats.push_back(satNodes.Get(i));
    }
}

void
AerospaceIslTopology::AddIslLink(uint32_t satA,
                           uint32_t satB,
                           bool isInterPlane,
                           Ptr<PointToPointChannel> channel,
                           Ptr<RateErrorModel> errA,
                           Ptr<RateErrorModel> errB)
{
    NS_ABORT_MSG_IF(satA >= m_sats.size() || satB >= m_sats.size(), "Satellite index out of range");
    IslLink link;
    link.satA = satA;
    link.satB = satB;
    link.isInterPlane = isInterPlane;
    link.channel = channel;
    link.errA = errA;
    link.errB = errB;
    m_links.push_back(link);
}

void
AerospaceIslTopology::BuildWalkerMesh(uint32_t numPlanes, uint32_t satsPerPlane, bool wrapSeam)
{
    NS_ABORT_MSG_IF(numPlanes * satsPerPlane > m_sats.size(),
                    "Not enough satellites registered for Walker mesh");
    m_links.clear();
    for (uint32_t p = 0; p < numPlanes; ++p)
    {
        for (uint32_t s = 0; s < satsPerPlane; ++s)
        {
            const uint32_t idx = p * satsPerPlane + s;
            // Intra-plane neighbor (next satellite in same plane)
            if (satsPerPlane > 1)
            {
                const uint32_t nextInPlane = p * satsPerPlane + ((s + 1) % satsPerPlane);
                if (s + 1 < satsPerPlane || satsPerPlane > 2)
                {
                    AddIslLink(idx, nextInPlane, false);
                }
            }
            // Inter-plane neighbor (adjacent plane)
            if (p + 1 < numPlanes)
            {
                const uint32_t adjPlane = (p + 1) * satsPerPlane + s;
                AddIslLink(idx, adjPlane, true);
            }
            else if (wrapSeam && numPlanes > 2)
            {
                AddIslLink(idx, s, true);
            }
        }
    }
    UpdateTopology();
}

void
AerospaceIslTopology::Start(Time updateInterval)
{
    m_updateInterval = updateInterval;
    Stop();
    UpdateTopology();
    if (m_updateInterval > Time(0))
    {
        m_updateEvent =
            Simulator::Schedule(m_updateInterval, &AerospaceIslTopology::PeriodicUpdate, this);
    }
}

void
AerospaceIslTopology::Stop()
{
    if (m_updateEvent.IsPending())
    {
        Simulator::Cancel(m_updateEvent);
    }
}

void
AerospaceIslTopology::PeriodicUpdate()
{
    UpdateTopology();
    if (m_updateInterval > Time(0))
    {
        m_updateEvent =
            Simulator::Schedule(m_updateInterval, &AerospaceIslTopology::PeriodicUpdate, this);
    }
}

void
AerospaceIslTopology::UpdateTopology()
{
    for (auto& link : m_links)
    {
        Ptr<MobilityModel> mobA = m_sats[link.satA]->GetObject<MobilityModel>();
        Ptr<MobilityModel> mobB = m_sats[link.satB]->GetObject<MobilityModel>();
        if (!mobA || !mobB)
        {
            link.isActive = false;
            continue;
        }
        const Vector posA = aerospace::GetEcefPosition(mobA);
        const Vector posB = aerospace::GetEcefPosition(mobB);
        link.lastRangeM = CalculateDistance(posA, posB);
        link.lastDelay = Seconds(link.lastRangeM / aerospace::SPEED_OF_LIGHT_MPS);

        bool active = (link.lastRangeM <= m_maxIslRangeM);
        if (active && link.isInterPlane)
        {
            const double latA = std::abs(AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(posA).x);
            const double latB = std::abs(AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(posB).x);
            if (latA > m_maxInterPlaneLatDeg || latB > m_maxInterPlaneLatDeg)
            {
                active = false; // Polar seam shutdown
            }
        }
        link.isActive = active;

        if (link.channel)
        {
            link.channel->SetAttribute("Delay", TimeValue(link.lastDelay));
        }
        const double errRate = active ? 0.0 : 1.0;
        if (link.errA)
        {
            link.errA->SetRate(errRate);
        }
        if (link.errB)
        {
            link.errB->SetRate(errRate);
        }
    }
}

AerospaceIslTopology::PathResult
AerospaceIslTopology::ComputeShortestPath(uint32_t srcSatIdx, uint32_t dstSatIdx) const
{
    PathResult res;
    const size_t n = m_sats.size();
    if (srcSatIdx >= n || dstSatIdx >= n)
    {
        return res;
    }
    if (srcSatIdx == dstSatIdx)
    {
        res.reachable = true;
        res.hops = {srcSatIdx};
        return res;
    }

    // Build adjacency list from active links
    std::vector<std::vector<std::pair<uint32_t, double>>> adj(n);
    for (const auto& link : m_links)
    {
        if (!link.isActive)
        {
            continue;
        }
        adj[link.satA].emplace_back(link.satB, link.lastRangeM);
        adj[link.satB].emplace_back(link.satA, link.lastRangeM);
    }

    constexpr double INF = std::numeric_limits<double>::infinity();
    std::vector<double> dist(n, INF);
    std::vector<int> prev(n, -1);
    using QElem = std::pair<double, uint32_t>;
    std::priority_queue<QElem, std::vector<QElem>, std::greater<QElem>> pq;

    dist[srcSatIdx] = 0.0;
    pq.emplace(0.0, srcSatIdx);

    while (!pq.empty())
    {
        auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u])
        {
            continue;
        }
        if (u == dstSatIdx)
        {
            break;
        }
        for (auto [v, w] : adj[u])
        {
            if (dist[u] + w < dist[v])
            {
                dist[v] = dist[u] + w;
                prev[v] = static_cast<int>(u);
                pq.emplace(dist[v], v);
            }
        }
    }

    if (!std::isfinite(dist[dstSatIdx]))
    {
        return res;
    }
    res.reachable = true;
    res.totalDistanceM = dist[dstSatIdx];
    res.totalDelay = Seconds(res.totalDistanceM / aerospace::SPEED_OF_LIGHT_MPS);
    for (int cur = static_cast<int>(dstSatIdx); cur != -1; cur = prev[cur])
    {
        res.hops.push_back(static_cast<uint32_t>(cur));
    }
    std::reverse(res.hops.begin(), res.hops.end());
    return res;
}

const std::vector<AerospaceIslTopology::IslLink>&
AerospaceIslTopology::GetLinks() const
{
    return m_links;
}

uint32_t
AerospaceIslTopology::GetActiveLinkCount() const
{
    uint32_t c = 0;
    for (const auto& l : m_links)
    {
        if (l.isActive)
        {
            ++c;
        }
    }
    return c;
}

} // namespace ns3
