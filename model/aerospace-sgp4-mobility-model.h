// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_SGP4_MOBILITY_MODEL_H
#define AEROSPACE_SGP4_MOBILITY_MODEL_H

#include "aerospace-common.h"

#include "ns3/geocentric-constant-position-mobility-model.h"
#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/vector.h"

#include <cstdint>
#include <string>

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief Self-contained C++17 SGP4/SDP4 orbital propagator and NORAD TLE mobility model.
 *
 * Implements Brouwer/Kozai mean-motion recovery, secular J2/J3/J4 perturbations, atmospheric
 * drag (B*), deep-space lunar/solar secular & resonant perturbations (SDP4 for period >= 225 min,
 * covering MEO/GEO/HEO), short-period J2 corrections, and TEME -> ECEF conversion via IAU-82 GMST.
 *
 * Inherits GeocentricConstantPositionMobilityModel so ThreeGppNTNPropagationLossModel and
 * ThreeGppChannelModel recognize the node natively as an NTN satellite in WGS84 ECEF coordinates.
 */
class AEROSPACE_EXPORT AerospaceSgp4MobilityModel : public GeocentricConstantPositionMobilityModel
{
  public:
    static TypeId GetTypeId();

    AerospaceSgp4MobilityModel();
    ~AerospaceSgp4MobilityModel() override = default;

    Ptr<MobilityModel> Copy() const override;

    /**
     * @brief Parsed orbital elements (from NORAD 2-line TLE or direct Walker/Keplerian setup).
     */
    struct OrbitalElements
    {
        uint32_t noradId{0};
        double epochJd{2460310.5};   //!< Epoch Julian Date (default 2024-01-01 00:00:00 UTC)
        double bstar{0.0};           //!< Drag term B* [1/EarthRadii]
        double inclinationRad{0.0};  //!< Inclination i0 [rad]
        double raanRad{0.0};         //!< Right Ascension of Ascending Node Omega0 [rad]
        double eccentricity{0.0};    //!< Eccentricity e0 [0, 1)
        double argPerigeeRad{0.0};   //!< Argument of Perigee omega0 [rad]
        double meanAnomalyRad{0.0};  //!< Mean Anomaly M0 [rad]
        double meanMotionRadMin{0.0}; //!< Mean motion n0 [rad/min]
    };

    /**
     * @brief Parse and load a standard NORAD Two-Line Element (TLE) set.
     * @param line1 First 69-char TLE line (starting with "1 ")
     * @param line2 Second 69-char TLE line (starting with "2 ")
     * @return true if parsed and initialized successfully
     */
    bool SetTle(const std::string& line1, const std::string& line2);

    /**
     * @brief Initialize directly from Keplerian orbital elements (e.g., Walker-Delta/Star).
     */
    void SetOrbitalElements(const OrbitalElements& elements);

    /**
     * @brief Convenience builder for circular/elliptical orbits given altitude, inclination,
     *        RAAN, and initial phase (mean anomaly) in degrees.
     */
    void SetCircularOrbit(double altitudeKm,
                          double inclinationDeg,
                          double raanDeg,
                          double meanAnomalyDeg,
                          double epochJd = 2460310.5);

    /**
     * @brief Set simulation time offset from TLE epoch [s] (default 0: t=0 == TLE epoch).
     */
    void SetEpochOffset(Time offset);
    Time GetEpochOffset() const;

    /**
     * @brief Propagate orbit to simulation time @p t and return ECEF position [m] & velocity [m/s].
     */
    std::pair<Vector, Vector> PropagateEcef(Time t) const;

    /**
     * @brief Propagate orbit to simulation time @p t and return TEME position [km] & velocity [km/s].
     */
    std::pair<Vector, Vector> PropagateTemeKm(Time t) const;

    /**
     * @brief Export SIB19-compatible ECEF ephemeris state vector at time @p now.
     */
    aerospace::AerospaceEphemerisState GetEphemerisStateVector(Time now,
                                                   Time validity = Seconds(60.0)) const;

    /**
     * @brief Return orbital period [s] and whether deep-space SDP4 mode is active (period >= 225 min).
     */
    double GetOrbitalPeriodSeconds() const;
    bool IsDeepSpace() const;
    const OrbitalElements& GetOrbitalElements() const;

    /**
     * @brief Compute IAU-82 Greenwich Mean Sidereal Time (GMST) in radians for Julian Date @p jd.
     */
    static double ComputeGmstRad(double jd);

    /**
     * @brief Convert ECEF coordinates [m] to WGS84 geodetic (latDeg, lonDeg, altM).
     */
    static Vector EcefToGeodeticWgs84(const Vector& ecefM);

  private:
    Vector DoGetPosition() const override;
    void DoSetPosition(const Vector& position) override;
    Vector DoGetVelocity() const override;
    Vector DoGetGeocentricPosition() const override;
    Vector DoGetGeographicPosition() const override;

    void InitializeSgp4();

    OrbitalElements m_elem{};
    bool m_initialized{false};
    bool m_isDeepSpace{false};
    Time m_epochOffset{Seconds(0)};

    // SGP4 precomputed Brouwer/Kozai constants (WGS84 units: Earth radii, minutes)
    double m_noUnkozai{0.0}; //!< Kozai-recovered mean motion n0'' [rad/min]
    double m_aodp{0.0};      //!< Semi-major axis a0'' [Earth radii]
    double m_cosio{1.0};
    double m_sinio{0.0};
    double m_cosio2{1.0};
    double m_x3thm1{0.0};
    double m_x1mth2{0.0};
    double m_x7thm1{0.0};
    double m_con41{0.0};
    double m_mdot{0.0};      //!< Secular mean anomaly rate [rad/min]
    double m_argpdot{0.0};   //!< Secular argument of perigee rate [rad/min]
    double m_nodedot{0.0};   //!< Secular RAAN precession rate [rad/min]
    double m_c1{0.0};
    double m_c4{0.0};
    double m_c5{0.0};
    double m_d2{0.0};
    double m_d3{0.0};
    double m_d4{0.0};
    double m_omgcof{0.0};
    double m_xmcof{0.0};
    double m_nodecf{0.0};
    double m_t2cof{0.0};
    double m_t3cof{0.0};
    double m_t4cof{0.0};
    double m_t5cof{0.0};
    double m_xlcof{0.0};
    double m_aycof{0.0};
    double m_eta{0.0};
    double m_delmo{0.0};
    double m_sinmao{0.0};
    bool m_isImpFlag{false};

    // Deep-space SDP4 secular luni-solar perturbation rates [rad/min]
    double m_dsDndt{0.0};
    double m_dsDedt{0.0};
    double m_dsDidt{0.0};
    double m_dsDomdt{0.0};
    double m_dsDnodt{0.0};
    double m_dsDmdt{0.0};
    double m_dsResPhase{0.0};
    double m_dsResAmp{0.0};
};

} // namespace ns3

#endif // AEROSPACE_SGP4_MOBILITY_MODEL_H
