// SPDX-License-Identifier: GPL-2.0-only

#include "ntn-visibility-filter.h"

#include "ntn-common.h"
#include "ntn-satellite-attitude.h"

#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/mobility-model.h"
#include "ns3/spectrum-phy.h"
#include "ns3/spectrum-signal-parameters.h"

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("NtnVisibilityFilter");
NS_OBJECT_ENSURE_REGISTERED(NtnVisibilityFilter);

TypeId
NtnVisibilityFilter::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::NtnVisibilityFilter")
            .SetParent<SpectrumTransmitFilter>()
            .SetGroupName("Ntn")
            .AddConstructor<NtnVisibilityFilter>()
            .AddAttribute("MinElevationDeg",
                          "Minimum elevation angle [deg] required for satellite visibility "
                          "(links below this threshold are filtered before channel evaluation).",
                          DoubleValue(10.0),
                          MakeDoubleAccessor(&NtnVisibilityFilter::SetMinElevationDeg,
                                             &NtnVisibilityFilter::GetMinElevationDeg),
                          MakeDoubleChecker<double>(-90.0, 90.0))
            .AddAttribute("MaxSlantRangeM",
                          "Optional maximum slant range [m] (0 disables distance cutoff).",
                          DoubleValue(0.0),
                          MakeDoubleAccessor(&NtnVisibilityFilter::SetMaxSlantRangeM,
                                             &NtnVisibilityFilter::GetMaxSlantRangeM),
                          MakeDoubleChecker<double>(0.0));
    return tid;
}

NtnVisibilityFilter::NtnVisibilityFilter() = default;

void
NtnVisibilityFilter::SetMinElevationDeg(double minElevDeg)
{
    m_minElevationDeg = minElevDeg;
}

double
NtnVisibilityFilter::GetMinElevationDeg() const
{
    return m_minElevationDeg;
}

void
NtnVisibilityFilter::SetMaxSlantRangeM(double maxRangeM)
{
    m_maxSlantRangeM = maxRangeM;
}

double
NtnVisibilityFilter::GetMaxSlantRangeM() const
{
    return m_maxSlantRangeM;
}

uint64_t
NtnVisibilityFilter::GetFilteredCount() const
{
    return m_filteredCount;
}

uint64_t
NtnVisibilityFilter::GetPassedCount() const
{
    return m_passedCount;
}

void
NtnVisibilityFilter::ResetStats()
{
    m_filteredCount = 0;
    m_passedCount = 0;
}

bool
NtnVisibilityFilter::DoFilter(Ptr<const SpectrumSignalParameters> params,
                              Ptr<const SpectrumPhy> receiverPhy)
{
    if (!params || !params->txPhy || !receiverPhy)
    {
        return false;
    }
    Ptr<const MobilityModel> txMob = params->txPhy->GetMobility();
    Ptr<const MobilityModel> rxMob = receiverPhy->GetMobility();
    if (!txMob || !rxMob)
    {
        return false;
    }

    const Vector posA = ntn::GetEcefPosition(txMob);
    const Vector posB = ntn::GetEcefPosition(rxMob);
    const double distM = CalculateDistance(posA, posB);

    if (m_maxSlantRangeM > 0.0 && distM > m_maxSlantRangeM)
    {
        ++m_filteredCount;
        return true;
    }

    // Identify satellite (higher radius) and ground/air terminal (lower radius)
    const bool aIsSat = (posA.GetLength() >= posB.GetLength());
    const Vector satPos = aIsSat ? posA : posB;
    const Vector termPos = aIsSat ? posB : posA;

    // Only apply elevation pruning when at least one endpoint is in space (altitude > 50 km)
    if (satPos.GetLength() > 6428000.0 && termPos.GetLength() > 6000000.0)
    {
        const double elevDeg = NtnSatelliteAttitude::ComputeElevationAngleDeg(termPos, satPos);
        if (elevDeg < m_minElevationDeg)
        {
            ++m_filteredCount;
            return true;
        }
    }

    ++m_passedCount;
    return false;
}

int64_t
NtnVisibilityFilter::DoAssignStreams(int64_t /*stream*/)
{
    return 0;
}

} // namespace ns3
