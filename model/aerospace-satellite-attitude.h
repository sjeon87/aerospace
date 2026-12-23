// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_SATELLITE_ATTITUDE_H
#define AEROSPACE_SATELLITE_ATTITUDE_H

#include "ns3/angles.h"
#include "ns3/aerospace-export.h"
#include "ns3/ptr.h"
#include "ns3/uniform-planar-array.h"
#include "ns3/vector.h"

#include <utility>
#include <vector>

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief 3-axis satellite LVLH attitude, ECEF GCS antenna pointing, 3GPP TR 38.821 UV-plane
 *        hexagonal multi-beam layout, and CircularApertureAntennaModel UPA helpers.
 */
class AEROSPACE_EXPORT AerospaceSatelliteAttitude
{
  public:
    /**
     * @brief Satellite Local-Vertical Local-Horizontal (LVLH) orthonormal triad in ECEF.
     *  - nadir: unit vector from satellite toward Earth center (-r / |r|)
     *  - alongTrack: unit vector along orbital velocity projected orthogonal to nadir
     *  - crossTrack: nadir x alongTrack (orbit normal)
     */
    struct LvlhFrame
    {
        Vector nadir;
        Vector alongTrack;
        Vector crossTrack;
    };

    /**
     * @brief Single beam descriptor in a 3GPP TR 38.821 UV-plane hexagonal multi-beam layout.
     */
    struct UvBeamSpec
    {
        uint32_t beamId{0};
        uint32_t tier{0};
        double u{0.0};             //!< Direction cosine along alongTrack
        double v{0.0};             //!< Direction cosine along crossTrack
        double offNadirRad{0.0};   //!< Off-nadir angle asin(sqrt(u^2 + v^2)) [rad]
        uint8_t freqReuseColor{0}; //!< Frequency reuse color (0..K-1) for K=1/3/4 reuse
    };

    /**
     * @brief Compute the satellite 3-axis LVLH frame from ECEF position & velocity.
     */
    static LvlhFrame ComputeLvlhFrame(const Vector& satPosEcef, const Vector& satVelEcef);

    /**
     * @brief Compute exact ns-3 GCS (bearingAlpha, downtiltBeta) angles so a UniformPlanarArray
     *        whose boresight is LCS +x points directly from @p originEcef toward @p targetEcef.
     *
     * Eliminates the ENU-vs-ECEF pointing bug in legacy NTN examples.
     * @return {bearingAlphaRad, downtiltBetaRad}
     */
    static std::pair<double, double> ComputeGcsPointingAngles(const Vector& originEcef,
                                                              const Vector& targetEcef);

    /**
     * @brief Steer a UniformPlanarArray's BearingAngle & DowntiltAngle toward @p targetEcef.
     */
    static void SteerArrayToward(Ptr<UniformPlanarArray> upa,
                                 const Vector& originEcef,
                                 const Vector& targetEcef);

    /**
     * @brief Compute off-boresight angle [rad] between a beam unit vector and target vector.
     */
    static double ComputeOffBoresightAngleRad(const Vector& originEcef,
                                              const Vector& beamUnitDirEcef,
                                              const Vector& targetEcef);

    /**
     * @brief Compute elevation angle [deg] of satellite as seen from a ground/air terminal in ECEF.
     */
    static double ComputeElevationAngleDeg(const Vector& terminalEcef, const Vector& satEcef);

    /**
     * @brief Generate a 3GPP TR 38.821 hexagonal multi-beam grid in the satellite (u, v) plane.
     * @param numTiers Number of concentric rings (0 -> 1 beam, 1 -> 7, 2 -> 19, 3 -> 37, 4 -> 61)
     * @param beamSpacingUv Adjacent beam center spacing in UV space (e.g., sqrt(3)*sin(theta_3dB/2))
     * @param freqReuseFactor Frequency reuse factor K (1, 3, or 4)
     */
    static std::vector<UvBeamSpec> GenerateUvHexGrid(uint32_t numTiers,
                                                     double beamSpacingUv,
                                                     uint8_t freqReuseFactor = 1);

    /**
     * @brief Convert a UV-plane beam direction (u, v) into an ECEF unit boresight vector
     *        in the satellite's LVLH frame.
     */
    static Vector UvToEcefDirection(const LvlhFrame& lvlh, double u, double v);

    /**
     * @brief Intersect a satellite beam ray (origin + t * dir) with the spherical Earth surface.
     * @return Intersection point in ECEF [m] (or sub-satellite nadir point if ray misses Earth).
     */
    static Vector IntersectBeamWithEarth(const Vector& satPosEcef, const Vector& beamDirEcef);

    /**
     * @brief Build a 1x1 UniformPlanarArray wrapping a 3GPP TR 38.811 Bessel
     *        CircularApertureAntennaModel with configurable circular polarization (RHCP/LHCP).
     */
    static Ptr<UniformPlanarArray> CreateCircularApertureUpa(
        double freqHz,
        double apertureRadiusM,
        double maxGainDb,
        double minGainDb = -30.0,
        UniformPlanarArray::PolarizationMode polMode = UniformPlanarArray::RHCP);
};

} // namespace ns3

#endif // AEROSPACE_SATELLITE_ATTITUDE_H
