// SPDX-License-Identifier: GPL-2.0-only

#include "ntn-dynamic-ue-mobility-model.h"

#include "ntn-common.h"
#include "ntn-sgp4-mobility-model.h"

#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/simulator.h"

#include <cmath>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("NtnDynamicUeMobilityModel");
NS_OBJECT_ENSURE_REGISTERED(NtnDynamicUeMobilityModel);

namespace
{
constexpr double DEG2RAD = M_PI / 180.0;
constexpr double RAD2DEG = 180.0 / M_PI;
constexpr double WGS84_F = 1.0 / 298.257223563;
constexpr double WGS84_E2 = WGS84_F * (2.0 - WGS84_F);
} // namespace

TypeId
NtnDynamicUeMobilityModel::GetTypeId()
{
    static TypeId tid = TypeId("ns3::NtnDynamicUeMobilityModel")
                            .SetParent<GeocentricConstantPositionMobilityModel>()
                            .SetGroupName("Ntn")
                            .AddConstructor<NtnDynamicUeMobilityModel>();
    return tid;
}

NtnDynamicUeMobilityModel::NtnDynamicUeMobilityModel() = default;

Vector
NtnDynamicUeMobilityModel::GeodeticToEcefWgs84(double latDeg, double lonDeg, double altM)
{
    const double lat = latDeg * DEG2RAD;
    const double lon = lonDeg * DEG2RAD;
    const double sLat = std::sin(lat);
    const double cLat = std::cos(lat);
    const double sLon = std::sin(lon);
    const double cLon = std::cos(lon);
    const double N = ntn::WGS84_A_M / std::sqrt(1.0 - WGS84_E2 * sLat * sLat);

    return Vector((N + altM) * cLat * cLon,
                  (N + altM) * cLat * sLon,
                  (N * (1.0 - WGS84_E2) + altM) * sLat);
}

void
NtnDynamicUeMobilityModel::SetInitialGeographicPosition(double latDeg, double lonDeg, double altM)
{
    m_lat0Deg = latDeg;
    m_lon0Deg = lonDeg;
    m_alt0M = altM;
    m_baseTime = Simulator::Now();
    NotifyCourseChange();
}

void
NtnDynamicUeMobilityModel::SetLocalEnuVelocity(double vEastMps, double vNorthMps, double vUpMps)
{
    // Re-anchor starting coordinates at current time so trajectory remains continuous
    Vector posEcef;
    Vector velEcef;
    Vector geo;
    ComputeCurrentState(posEcef, velEcef, geo);
    m_lat0Deg = geo.x;
    m_lon0Deg = geo.y;
    m_alt0M = geo.z;
    m_baseTime = Simulator::Now();

    m_vEastMps = vEastMps;
    m_vNorthMps = vNorthMps;
    m_vUpMps = vUpMps;
    NotifyCourseChange();
}

void
NtnDynamicUeMobilityModel::SetSpeedAndHeading(double speedMps,
                                              double headingDeg,
                                              double climbRateMps)
{
    const double hdgRad = headingDeg * DEG2RAD;
    SetLocalEnuVelocity(speedMps * std::sin(hdgRad), speedMps * std::cos(hdgRad), climbRateMps);
}

void
NtnDynamicUeMobilityModel::ComputeCurrentState(Vector& posEcef,
                                               Vector& velEcef,
                                               Vector& geoDegM) const
{
    const double dt = (Simulator::Now() - m_baseTime).GetSeconds();
    const double lat0 = m_lat0Deg * DEG2RAD;
    const double sLat0 = std::sin(lat0);
    const double denom = std::sqrt(1.0 - WGS84_E2 * sLat0 * sLat0);
    const double Rn = ntn::WGS84_A_M / denom;                         // Prime vertical radius
    const double Rm = ntn::WGS84_A_M * (1.0 - WGS84_E2) / (denom * denom * denom); // Meridional

    const double alt = std::max(0.0, m_alt0M + m_vUpMps * dt);
    const double dLatRad = (m_vNorthMps * dt) / (Rm + alt);
    const double cosLat = std::max(1e-6, std::cos(lat0 + 0.5 * dLatRad));
    const double dLonRad = (m_vEastMps * dt) / ((Rn + alt) * cosLat);

    const double latDeg = std::clamp(m_lat0Deg + dLatRad * RAD2DEG, -89.999, 89.999);
    double lonDeg = m_lon0Deg + dLonRad * RAD2DEG;
    while (lonDeg > 180.0)
    {
        lonDeg -= 360.0;
    }
    while (lonDeg < -180.0)
    {
        lonDeg += 360.0;
    }

    geoDegM = Vector(latDeg, lonDeg, alt);
    posEcef = GeodeticToEcefWgs84(latDeg, lonDeg, alt);

    // ENU -> ECEF velocity rotation at current (lat, lon)
    const double lat = latDeg * DEG2RAD;
    const double lon = lonDeg * DEG2RAD;
    const double sLat = std::sin(lat);
    const double cLat = std::cos(lat);
    const double sLon = std::sin(lon);
    const double cLon = std::cos(lon);

    velEcef.x = -sLon * m_vEastMps - sLat * cLon * m_vNorthMps + cLat * cLon * m_vUpMps;
    velEcef.y = cLon * m_vEastMps - sLat * sLon * m_vNorthMps + cLat * sLon * m_vUpMps;
    velEcef.z = cLat * m_vNorthMps + sLat * m_vUpMps;
}

Vector
NtnDynamicUeMobilityModel::DoGetGeocentricPosition() const
{
    Vector pos, vel, geo;
    ComputeCurrentState(pos, vel, geo);
    return pos;
}

Vector
NtnDynamicUeMobilityModel::DoGetGeographicPosition() const
{
    Vector pos, vel, geo;
    ComputeCurrentState(pos, vel, geo);
    return geo;
}

Vector
NtnDynamicUeMobilityModel::DoGetPosition() const
{
    return DoGetGeocentricPosition();
}

void
NtnDynamicUeMobilityModel::DoSetPosition(const Vector& position)
{
    Vector geo = NtnSgp4MobilityModel::EcefToGeodeticWgs84(position);
    SetInitialGeographicPosition(geo.x, geo.y, geo.z);
}

Vector
NtnDynamicUeMobilityModel::DoGetVelocity() const
{
    Vector pos, vel, geo;
    ComputeCurrentState(pos, vel, geo);
    return vel;
}

} // namespace ns3
