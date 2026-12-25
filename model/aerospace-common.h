// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_COMMON_H
#define AEROSPACE_COMMON_H

#include "ns3/mobility-model.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/vector.h"

#include <cstdint>
#include <ostream>
#include <string>

namespace ns3
{

namespace aerospace
{

/// Speed of light in vacuum [m/s] (exact SI definition)
constexpr double SPEED_OF_LIGHT_MPS = 299792458.0;

/// Mean sidereal day duration [s] (WGS84 / IAU)
constexpr double SIDEREAL_DAY_SECONDS = 86164.0905;

/// Earth angular rotation rate in ECI/ECEF [rad/s]
constexpr double EARTH_OMEGA_RAD_S = 7.2921150e-5;

/// WGS84 Earth gravitational parameter GM [m^3/s^2]
constexpr double WGS84_GM_M3_S2 = 3.986004418e14;

/// WGS84 semi-major axis [m]
constexpr double WGS84_A_M = 6378137.0;

/// WGS84 J2 zonal harmonic coefficient
constexpr double WGS84_J2 = 1.08262998905e-3;

/// Geosynchronous altitude over mean equatorial radius [m]
constexpr double GEO_ALTITUDE_M = 35786000.0;

/**
 * @brief Orbit regime classification for NTN constellations.
 */
enum class AerospaceOrbitType : uint8_t
{
    LEO = 0,  //!< Low Earth Orbit (300 - 2000 km)
    MEO = 1,  //!< Medium Earth Orbit (2000 - 35786 km)
    GEO = 2,  //!< Geostationary Earth Orbit (~35786 km)
    HEO = 3,  //!< Highly Elliptical Orbit (e.g., Molniya / Tundra)
    HAPS = 4, //!< High-Altitude Platform Station (~20 km)
};

/**
 * @brief Satellite ephemeris state vector in ECEF coordinates.
 */
struct AEROSPACE_EXPORT AerospaceEphemerisState
{
    Vector positionEcef{0.0, 0.0, 0.0};   //!< Position in ECEF [m]
    Vector velocityEcef{0.0, 0.0, 0.0};   //!< Velocity in ECEF [m/s]
    Time epochTime{Seconds(0.0)};         //!< Validity reference epoch time
    Time validityDuration{Seconds(60.0)}; //!< State vector validity duration

    /**
     * @brief Linearly extrapolate position in ECEF using velocity for small delta-t.
     * @param now Evaluation time
     * @return Extrapolated ECEF position [m]
     */
    Vector PredictPosition(Time now) const;
};

AEROSPACE_EXPORT std::string ToString(AerospaceOrbitType type);

/**
 * @brief Return ECEF coordinates [m] for any ns-3 MobilityModel (automatically calling
 *        GetGeocentricPosition() on GeocentricConstantPositionMobilityModel subclasses).
 */
AEROSPACE_EXPORT Vector GetEcefPosition(Ptr<const MobilityModel> mob);

AEROSPACE_EXPORT std::ostream& operator<<(std::ostream& os, AerospaceOrbitType type);

} // namespace aerospace

} // namespace ns3

#endif // AEROSPACE_COMMON_H
