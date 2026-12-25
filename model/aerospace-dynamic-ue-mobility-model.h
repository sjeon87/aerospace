// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_DYNAMIC_UE_MOBILITY_MODEL_H
#define AEROSPACE_DYNAMIC_UE_MOBILITY_MODEL_H

#include "ns3/geocentric-constant-position-mobility-model.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/vector.h"

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Dynamic ground, maritime, vehicular, or aeronautical UE mobility in WGS84 ECEF.
 *
 * Inherits GeocentricConstantPositionMobilityModel so ThreeGppNTNPropagationLossModel and
 * ThreeGppChannelModel treat the UE as a valid geocentric terminal while reporting live
 * time-varying ECEF position, ECEF velocity, and geodetic (lat, lon, alt).
 */
class AEROSPACE_EXPORT AerospaceDynamicUeMobilityModel : public GeocentricConstantPositionMobilityModel
{
  public:
    static TypeId GetTypeId();

    AerospaceDynamicUeMobilityModel();
    ~AerospaceDynamicUeMobilityModel() override = default;

    Ptr<MobilityModel> Copy() const override;

    /**
     * @brief Set starting geodetic coordinates (latitude [deg], longitude [deg], altitude [m]).
     */
    void SetInitialGeographicPosition(double latDeg, double lonDeg, double altM = 0.0);

    /**
     * @brief Set constant velocity in the local East-North-Up (ENU) frame [m/s]
     *        (e.g., pedestrian 1.5 m/s, highway vehicle 33 m/s, aircraft 250 m/s).
     */
    void SetLocalEnuVelocity(double vEastMps, double vNorthMps, double vUpMps = 0.0);

    /**
     * @brief Set speed [m/s] and compass heading [deg, 0=North, 90=East] plus vertical climb rate.
     */
    void SetSpeedAndHeading(double speedMps, double headingDeg, double climbRateMps = 0.0);

    /**
     * @brief Convert WGS84 geodetic (latDeg, lonDeg, altM) to ECEF [m].
     */
    static Vector GeodeticToEcefWgs84(double latDeg, double lonDeg, double altM);

  private:
    Vector DoGetPosition() const override;
    void DoSetPosition(const Vector& position) override;
    Vector DoGetVelocity() const override;
    Vector DoGetGeocentricPosition() const override;
    void DoSetGeocentricPosition(const Vector& position) override;
    Vector DoGetGeographicPosition() const override;
    void DoSetGeographicPosition(const Vector& latLonAlt) override;

    void ComputeCurrentState(Vector& posEcef, Vector& velEcef, Vector& geoDegM) const;

    double m_lat0Deg{0.0};
    double m_lon0Deg{0.0};
    double m_alt0M{0.0};
    double m_vEastMps{0.0};
    double m_vNorthMps{0.0};
    double m_vUpMps{0.0};
    Time m_baseTime{Seconds(0.0)};
};

} // namespace ns3

#endif // AEROSPACE_DYNAMIC_UE_MOBILITY_MODEL_H
