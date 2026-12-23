// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_VISIBILITY_FILTER_H
#define AEROSPACE_VISIBILITY_FILTER_H

#include "ns3/aerospace-export.h"
#include "ns3/spectrum-transmit-filter.h"

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Constellation-scalable NTN SpectrumTransmitFilter pruning links below minimum
 *        elevation angle, beyond maximum slant range, or outside beam cone before 3GPP
 *        channel matrix generation.
 */
class AEROSPACE_EXPORT AerospaceVisibilityFilter : public SpectrumTransmitFilter
{
  public:
    static TypeId GetTypeId();

    AerospaceVisibilityFilter();
    ~AerospaceVisibilityFilter() override = default;

    void SetMinElevationDeg(double minElevDeg);
    double GetMinElevationDeg() const;

    void SetMaxSlantRangeM(double maxRangeM);
    double GetMaxSlantRangeM() const;

    uint64_t GetFilteredCount() const;
    uint64_t GetPassedCount() const;
    void ResetStats();

  private:
    bool DoFilter(Ptr<const SpectrumSignalParameters> params,
                  Ptr<const SpectrumPhy> receiverPhy) override;
    int64_t DoAssignStreams(int64_t stream) override;

    double m_minElevationDeg{10.0}; //!< Minimum elevation angle [deg] (3GPP default 10 deg)
    double m_maxSlantRangeM{0.0};   //!< Optional max slant range cutoff [m] (0 = disabled)
    mutable uint64_t m_filteredCount{0};
    mutable uint64_t m_passedCount{0};
};

} // namespace ns3

#endif // AEROSPACE_VISIBILITY_FILTER_H
