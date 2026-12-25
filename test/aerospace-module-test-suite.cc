// SPDX-License-Identifier: GPL-2.0-only

#include "ns3/aerospace-common.h"
#include "ns3/aerospace-dynamic-ue-mobility-model.h"
#include "ns3/aerospace-sgp4-mobility-model.h"
#include "ns3/boolean.h"
#include "ns3/callback.h"
#include "ns3/double.h"
#include "ns3/geocentric-ecef-mobility-model.h"
#include "ns3/isotropic-antenna-model.h"
#include "ns3/leo-circular-orbit-mobility-model.h"
#include "ns3/node.h"
#include "ns3/pointer.h"
#include "ns3/simulator.h"
#include "ns3/test.h"
#include "ns3/three-gpp-channel-model.h"
#include "ns3/three-gpp-propagation-loss-model.h"
#include "ns3/three-gpp-spectrum-propagation-loss-model.h"
#include "ns3/uinteger.h"
#include "ns3/uniform-planar-array.h"

#include <cmath>
#include <string>
#include <utility>

namespace ns3
{

namespace
{

class AerospaceCommonBasicTestCase : public TestCase
{
  public:
    AerospaceCommonBasicTestCase()
        : TestCase("Verify aerospace common ephemeris and orbit type helpers")
    {
    }

  private:
    void DoRun() override
    {
        aerospace::AerospaceEphemerisState eph;
        eph.positionEcef = Vector(7000e3, 0.0, 0.0);
        eph.velocityEcef = Vector(0.0, 7500.0, 0.0);
        eph.epochTime = Seconds(1.0);
        Vector p = eph.PredictPosition(Seconds(3.0));
        NS_TEST_ASSERT_MSG_EQ_TOL(p.x, 7000e3, 1e-6, "X mismatch");
        NS_TEST_ASSERT_MSG_EQ_TOL(p.y, 15000.0, 1e-6, "Y mismatch");

        NS_TEST_ASSERT_MSG_EQ(aerospace::ToString(aerospace::AerospaceOrbitType::LEO),
                              "LEO",
                              "Orbit type ToString mismatch");
    }
};

class AerospacePhase0CoreFixesTestCase : public TestCase
{
  public:
    AerospacePhase0CoreFixesTestCase()
        : TestCase("Verify Phase 0 ns-3 core NTN mobility, antenna, and propagation fixes")
    {
    }

  private:
    void DoRun() override
    {
        // 1. LeoCircularOrbitMobilityModel: GetGeographicPosition() must reflect real altitude (>50km)
        // and symmetric distance with GeocentricEcefMobilityModel.
        Ptr<Node> satNode = CreateObject<Node>();
        Ptr<LeoCircularOrbitMobilityModel> satMob = CreateObject<LeoCircularOrbitMobilityModel>();
        satMob->SetAttribute("Altitude", DoubleValue(600.0));
        satMob->SetAttribute("Inclination", DoubleValue(53.0));
        satMob->SetAttribute("Resolution", TimeValue(Seconds(0)));
        satMob->SetAttribute("EarthRotationPeriod", TimeValue(Seconds(aerospace::SIDEREAL_DAY_SECONDS)));
        satNode->AggregateObject(satMob);
        satMob->SetPosition(Vector(0.0, 0.0, 0.0));

        Vector satGeo = satMob->GetGeographicPosition();
        NS_TEST_ASSERT_MSG_EQ_TOL(satGeo.z,
                                  600000.0,
                                  50.0,
                                  "LEO satellite geographic altitude must be ~600 km (fixes NOTE 8)");

        Ptr<Node> ueNode = CreateObject<Node>();
        Ptr<GeocentricEcefMobilityModel> ueMob = CreateObject<GeocentricEcefMobilityModel>();
        ueNode->AggregateObject(ueMob);
        ueMob->SetGeographicPosition(Vector(0.0, 0.0, 10.0));

        // 2. GeocentricEcefMobilityModel::SetPosition & Copy preserve ECEF coordinates
        Vector ecefBefore = ueMob->GetPosition();
        ueMob->SetPosition(ecefBefore);
        Vector ecefAfter = ueMob->GetPosition();
        NS_TEST_ASSERT_MSG_EQ_TOL(CalculateDistance(ecefBefore, ecefAfter),
                                  0.0,
                                  1.0,
                                  "GeocentricEcefMobilityModel::SetPosition must accept ECEF");

        Ptr<MobilityModel> ueCopy = ueMob->Copy();
        NS_TEST_ASSERT_MSG_NE(DynamicCast<GeocentricEcefMobilityModel>(ueCopy),
                              nullptr,
                              "GeocentricEcefMobilityModel::Copy must preserve dynamic type");

        // Symmetric distance checks via Geocentric overload
        double dSatToUe = satMob->GetDistanceFrom(ueMob);
        double dUeToSat = ueMob->GetDistanceFrom(satMob);
        NS_TEST_ASSERT_MSG_EQ_TOL(dSatToUe,
                                  dUeToSat,
                                  1.0,
                                  "sat->GetDistanceFrom(ue) must match ue->GetDistanceFrom(sat)");
        NS_TEST_ASSERT_MSG_EQ_TOL(dSatToUe,
                                  599990.0,
                                  50.0,
                                  "Nadir slant range at 600 km should be ~600 km");

        // 3. Sidereal day GEO check: GEO at equilibrium radius remains stationary in ECEF
        Ptr<Node> geoNode = CreateObject<Node>();
        Ptr<LeoCircularOrbitMobilityModel> geoMob = CreateObject<LeoCircularOrbitMobilityModel>();
        // Equilibrium radius for GeographicPositions::LEO_EARTH_GGC and sidereal day
        const double omegaE = 2.0 * M_PI / aerospace::SIDEREAL_DAY_SECONDS;
        const double rGeo = std::cbrt(GeographicPositions::LEO_EARTH_GGC / (omegaE * omegaE));
        const double altGeoKm = (rGeo - GeographicPositions::EARTH_SPHERE_RADIUS) / 1000.0;
        geoMob->SetAttribute("Altitude", DoubleValue(altGeoKm));
        geoMob->SetAttribute("Inclination", DoubleValue(0.0));
        geoMob->SetAttribute("Resolution", TimeValue(Seconds(0)));
        geoMob->SetAttribute("EarthRotationPeriod", TimeValue(Seconds(aerospace::SIDEREAL_DAY_SECONDS)));
        geoNode->AggregateObject(geoMob);
        geoMob->SetPosition(Vector(127.0, 0.0, 0.0));

        Vector geoVel = geoMob->GetVelocity();
        NS_TEST_ASSERT_MSG_EQ_TOL(geoVel.GetLength(),
                                  0.0,
                                  1e-3,
                                  "GEO ECEF velocity with sidereal day must be ~0 m/s");

        // 4. ThreeGppNTNPropagationLossModel O2I at >= 6 GHz must not abort()
        Ptr<ThreeGppNTNRuralPropagationLossModel> pl =
            CreateObject<ThreeGppNTNRuralPropagationLossModel>();
        Ptr<AlwaysLosChannelConditionModel> cond = CreateObject<AlwaysLosChannelConditionModel>();
        pl->SetAttribute("Frequency", DoubleValue(20e9));
        pl->SetAttribute("ShadowingEnabled", BooleanValue(false));
        pl->SetChannelConditionModel(cond);
        double rxPow = pl->CalcRxPower(30.0, satMob, ueMob);
        NS_TEST_ASSERT_MSG_LT(rxPow, 30.0, "NTN Ka-band path loss must be positive");
        NS_TEST_ASSERT_MSG_GT(rxPow, -300.0, "NTN Ka-band received power must be finite");

        // 5. UniformPlanarArray::SetPolSlant updates both orthogonal polarizations when dual-pol
        Ptr<UniformPlanarArray> upa = CreateObjectWithAttributes<UniformPlanarArray>(
            "NumRows",
            UintegerValue(1),
            "NumColumns",
            UintegerValue(1),
            "IsDualPolarized",
            BooleanValue(true),
            "AntennaElement",
            PointerValue(CreateObject<IsotropicAntennaModel>()));
        upa->SetPolSlant(M_PI / 4.0);
        auto [fPhi0, fTheta0] = upa->GetElementFieldPattern(Angles(0.0, M_PI / 2.0), 0);
        auto [fPhi1, fTheta1] = upa->GetElementFieldPattern(Angles(0.0, M_PI / 2.0), 1);
        double dotPol = fPhi0 * fPhi1 + fTheta0 * fTheta1;
        NS_TEST_ASSERT_MSG_EQ_TOL(dotPol,
                                  0.0,
                                  1e-9,
                                  "Dual-polarized field patterns must remain orthogonal after "
                                  "SetPolSlant");

        Simulator::Destroy();
    }
};

/**
 * RAII guard ensuring Simulator::Destroy() runs on all exit paths.
 */
struct SimulatorDestroyGuard
{
    /**
     * Destructor that destroys the simulator singleton state.
     */
    ~SimulatorDestroyGuard()
    {
        Simulator::Destroy();
    }
};

/**
 * Records CourseChange notifications and the coordinates visible inside each callback.
 */
struct CourseChangeRecorder
{
    uint32_t count{0};               ///< Number of CourseChange notifications observed
    Vector lastGeo{0.0, 0.0, 0.0};   ///< Geographic (lat, lon, alt) observed in last callback
    Vector lastEcef{0.0, 0.0, 0.0};  ///< Geocentric ECEF (x, y, z) observed in last callback

    /**
     * CourseChange trace callback.
     *
     * @param model Mobility model that emitted the CourseChange notification.
     */
    void OnCourseChange(Ptr<const MobilityModel> model)
    {
        ++count;
        if (auto geo = DynamicCast<const GeocentricConstantPositionMobilityModel>(model))
        {
            lastGeo = geo->GetGeographicPosition();
            lastEcef = geo->GetGeocentricPosition();
        }
    }
};

/**
 * RAII guard disconnecting a CourseChange trace callback before its target goes out of scope.
 */
struct CourseChangeConnectionGuard
{
    Ptr<MobilityModel> mob;                          ///< Mobility model being observed
    Callback<void, Ptr<const MobilityModel>> cb;     ///< Connected trace callback

    /**
     * Connect @p callback to the CourseChange trace source of @p m.
     *
     * @param m Mobility model to observe.
     * @param callback Callback to connect and disconnect automatically.
     */
    CourseChangeConnectionGuard(Ptr<MobilityModel> m,
                                Callback<void, Ptr<const MobilityModel>> callback)
        : mob(std::move(m)),
          cb(std::move(callback))
    {
        if (mob)
        {
            mob->TraceConnectWithoutContext("CourseChange", cb);
        }
    }

    /**
     * Disconnect the callback from the mobility model.
     */
    ~CourseChangeConnectionGuard()
    {
        if (mob)
        {
            mob->TraceDisconnectWithoutContext("CourseChange", cb);
        }
    }
};

/**
 * @ingroup aerospace-tests
 * Verify AerospaceDynamicUeMobilityModel overrides DoSetGeographicPosition and
 * DoSetGeocentricPosition per the ns-3 GeocentricConstantPositionMobilityModel API contract
 * and 3GPP TR 38.811 Sec. 6.3, and verify MobilityModel::Copy() overrides on both
 * AerospaceDynamicUeMobilityModel and AerospaceSgp4MobilityModel preserve dynamic TypeId,
 * full dynamic/orbital state (including base time, velocity, SGP4/SDP4 orbital elements, and
 * EpochOffset), standalone aggregation semantics, and clone independence without slicing.
 */
class AerospaceGeocentricMobilityApiTestCase : public TestCase
{
  public:
    AerospaceGeocentricMobilityApiTestCase()
        : TestCase("Aerospace geocentric mobility setters and Copy() API contract")
    {
    }

  private:
    /**
     * Verify SetGeographicPosition updates geographic/ECEF state, normalizes longitude,
     * notifies CourseChange with updated state, preserves TR 38.811 geometry, and re-anchors
     * base time when called mid-simulation while moving.
     */
    void RunSetGeographicPositionChecks()
    {
        CourseChangeRecorder recorder;
        SimulatorDestroyGuard simGuard;

        Ptr<AerospaceDynamicUeMobilityModel> ue =
            CreateObject<AerospaceDynamicUeMobilityModel>();
        Ptr<GeocentricConstantPositionMobilityModel> ueGeo = ue;
        CourseChangeConnectionGuard connGuard(
            ue,
            MakeCallback(&CourseChangeRecorder::OnCourseChange, &recorder));

        // 1. Basic SetGeographicPosition via base GeocentricConstantPositionMobilityModel API
        const Vector seoulGeo(37.5665, 126.9780, 150.0);
        const Vector seoulEcef =
            AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(seoulGeo.x,
                                                                 seoulGeo.y,
                                                                 seoulGeo.z);
        ueGeo->SetGeographicPosition(seoulGeo);

        const Vector gotGeo = ueGeo->GetGeographicPosition();
        const Vector gotEcef = ueGeo->GetGeocentricPosition();
        const Vector gotPos = ue->GetPosition();
        NS_TEST_EXPECT_MSG_EQ_TOL(gotGeo.x,
                                  seoulGeo.x,
                                  1e-6,
                                  "SetGeographicPosition must update latitude");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotGeo.y,
                                  seoulGeo.y,
                                  1e-6,
                                  "SetGeographicPosition must update longitude");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotGeo.z,
                                  seoulGeo.z,
                                  1e-3,
                                  "SetGeographicPosition must update altitude");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(gotEcef, seoulEcef),
                              1e-2,
                              "GetGeocentricPosition must match WGS84 ECEF after "
                              "SetGeographicPosition");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(gotPos, seoulEcef),
                              1e-2,
                              "GetPosition must match WGS84 ECEF after SetGeographicPosition");
        NS_TEST_EXPECT_MSG_EQ(recorder.count,
                              1u,
                              "SetGeographicPosition must fire CourseChange once");
        NS_TEST_EXPECT_MSG_EQ_TOL(recorder.lastGeo.x,
                                  seoulGeo.x,
                                  1e-6,
                                  "CourseChange callback must observe updated latitude");
        NS_TEST_EXPECT_MSG_EQ_TOL(recorder.lastGeo.y,
                                  seoulGeo.y,
                                  1e-6,
                                  "CourseChange callback must observe updated longitude");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(recorder.lastEcef, seoulEcef),
                              1e-2,
                              "CourseChange callback must observe updated ECEF position");

        // 2. Longitude normalization into [-180, 180] and alt = 0.0 boundary
        ueGeo->SetGeographicPosition(Vector(-33.8688, 200.0, 0.0));
        const Vector normPosGeo = ueGeo->GetGeographicPosition();
        const Vector normPosEcef =
            AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(-33.8688, -160.0, 0.0);
        NS_TEST_EXPECT_MSG_EQ_TOL(normPosGeo.x,
                                  -33.8688,
                                  1e-6,
                                  "Southern hemisphere latitude mismatch after "
                                  "SetGeographicPosition");
        NS_TEST_EXPECT_MSG_EQ_TOL(normPosGeo.y,
                                  -160.0,
                                  1e-6,
                                  "Longitude > 180 deg must normalize into [-180, 180]");
        NS_TEST_EXPECT_MSG_EQ_TOL(normPosGeo.z,
                                  0.0,
                                  1e-3,
                                  "Zero altitude must be preserved by SetGeographicPosition");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(ueGeo->GetGeocentricPosition(), normPosEcef),
                              1e-2,
                              "Normalized longitude ECEF mismatch");

        ueGeo->SetGeographicPosition(Vector(10.0, -190.0, 25.0));
        const Vector normNegGeo = ueGeo->GetGeographicPosition();
        NS_TEST_EXPECT_MSG_EQ_TOL(normNegGeo.y,
                                  170.0,
                                  1e-6,
                                  "Longitude < -180 deg must normalize into [-180, 180]");
        NS_TEST_EXPECT_MSG_EQ(recorder.count,
                              3u,
                              "Each SetGeographicPosition call must notify CourseChange");

        // 3. 3GPP TR 38.811 Sec. 6.3 distance and elevation angle after SetGeographicPosition
        ueGeo->SetGeographicPosition(Vector(0.0, 127.0, 100.0));
        Ptr<AerospaceDynamicUeMobilityModel> satRef =
            CreateObject<AerospaceDynamicUeMobilityModel>();
        satRef->SetInitialGeographicPosition(0.0, 127.0, 600100.0);
        NS_TEST_EXPECT_MSG_EQ_TOL(ueGeo->GetDistanceFrom(satRef),
                                  600000.0,
                                  1.0,
                                  "GetDistanceFrom must use position set via "
                                  "SetGeographicPosition");
        NS_TEST_EXPECT_MSG_EQ_TOL(satRef->GetDistanceFrom(ueGeo),
                                  600000.0,
                                  1.0,
                                  "Symmetric GetDistanceFrom must match after "
                                  "SetGeographicPosition");
        NS_TEST_EXPECT_MSG_EQ_TOL(ueGeo->GetElevationAngle(satRef),
                                  90.0,
                                  0.1,
                                  "Overhead satellite elevation angle must be 90 deg after "
                                  "SetGeographicPosition");

        // 4. Mid-simulation re-anchoring at t = 10 s while moving at 250 m/s East
        ue->SetSpeedAndHeading(250.0, 90.0, 0.0);
        const Vector tokyoGeo(35.0, 139.0, 5000.0);
        const Vector tokyoEcef =
            AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(tokyoGeo.x,
                                                                 tokyoGeo.y,
                                                                 tokyoGeo.z);
        bool ranT10 = false;
        bool ranT20 = false;

        Simulator::Schedule(Seconds(10.0), [this, ue, ueGeo, tokyoGeo, tokyoEcef, &ranT10]() {
            ranT10 = true;
            ueGeo->SetGeographicPosition(tokyoGeo);
            const Vector g10 = ueGeo->GetGeographicPosition();
            const Vector p10 = ueGeo->GetGeocentricPosition();
            NS_TEST_EXPECT_MSG_EQ_TOL(g10.x,
                                      tokyoGeo.x,
                                      1e-6,
                                      "Mid-sim SetGeographicPosition must re-anchor latitude");
            NS_TEST_EXPECT_MSG_EQ_TOL(g10.y,
                                      tokyoGeo.y,
                                      1e-6,
                                      "Mid-sim SetGeographicPosition must re-anchor longitude");
            NS_TEST_EXPECT_MSG_EQ_TOL(g10.z,
                                      tokyoGeo.z,
                                      1e-3,
                                      "Mid-sim SetGeographicPosition must re-anchor altitude");
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(p10, tokyoEcef),
                                  1e-2,
                                  "Mid-sim SetGeographicPosition must reset base time to Now()");
            NS_TEST_EXPECT_MSG_EQ_TOL(ue->GetVelocity().GetLength(),
                                      250.0,
                                      0.1,
                                      "SetGeographicPosition must preserve configured ENU speed");
        });

        Simulator::Schedule(Seconds(20.0), [this, ueGeo, tokyoGeo, tokyoEcef, &ranT20]() {
            ranT20 = true;
            const Vector p20 = ueGeo->GetGeocentricPosition();
            const Vector g20 = ueGeo->GetGeographicPosition();
            NS_TEST_EXPECT_MSG_EQ_TOL(CalculateDistance(tokyoEcef, p20),
                                      2500.0,
                                      5.0,
                                      "UE must advance 2500 m in 10 s from re-anchored "
                                      "SetGeographicPosition");
            NS_TEST_EXPECT_MSG_GT(g20.y,
                                  tokyoGeo.y,
                                  "Due-East velocity must advance longitude after re-anchor");
            NS_TEST_EXPECT_MSG_EQ_TOL(g20.z,
                                      tokyoGeo.z,
                                      1.0,
                                      "Level velocity must maintain re-anchored altitude");
        });

        Simulator::Stop(Seconds(21.0));
        Simulator::Run();
        NS_TEST_EXPECT_MSG_EQ(ranT10, true, "t = 10 s re-anchor event must run");
        NS_TEST_EXPECT_MSG_EQ(ranT20, true, "t = 20 s post-re-anchor event must run");
    }

    /**
     * Verify SetGeocentricPosition updates WGS84 ECEF and geodetic state consistently with
     * SetPosition, handles surface (alt = 0 m) and airborne positions, notifies CourseChange
     * with updated state, and re-anchors base time when called mid-simulation while moving.
     */
    void RunSetGeocentricPositionChecks()
    {
        CourseChangeRecorder recorder;
        SimulatorDestroyGuard simGuard;

        Ptr<AerospaceDynamicUeMobilityModel> ue =
            CreateObject<AerospaceDynamicUeMobilityModel>();
        Ptr<GeocentricConstantPositionMobilityModel> ueGeo = ue;
        CourseChangeConnectionGuard connGuard(
            ue,
            MakeCallback(&CourseChangeRecorder::OnCourseChange, &recorder));

        // 1. Airborne WGS84 ECEF via base SetGeocentricPosition
        const Vector londonGeo(51.5074, -0.1278, 10000.0);
        const Vector londonEcef =
            AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(londonGeo.x,
                                                                 londonGeo.y,
                                                                 londonGeo.z);
        ueGeo->SetGeocentricPosition(londonEcef);

        const Vector gotEcef = ueGeo->GetGeocentricPosition();
        const Vector gotPos = ue->GetPosition();
        const Vector gotGeo = ueGeo->GetGeographicPosition();
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(gotEcef, londonEcef),
                              0.1,
                              "SetGeocentricPosition must preserve WGS84 ECEF position");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(gotPos, londonEcef),
                              0.1,
                              "GetPosition must match ECEF set via SetGeocentricPosition");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotGeo.x,
                                  londonGeo.x,
                                  1e-5,
                                  "SetGeocentricPosition must derive WGS84 latitude");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotGeo.y,
                                  londonGeo.y,
                                  1e-5,
                                  "SetGeocentricPosition must derive WGS84 longitude");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotGeo.z,
                                  londonGeo.z,
                                  0.1,
                                  "SetGeocentricPosition must derive WGS84 altitude");
        NS_TEST_EXPECT_MSG_EQ(recorder.count,
                              1u,
                              "SetGeocentricPosition must fire CourseChange once");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(recorder.lastEcef, londonEcef),
                              0.1,
                              "CourseChange callback must observe updated ECEF after "
                              "SetGeocentricPosition");

        // Consistency with SetPosition(ecef)
        Ptr<AerospaceDynamicUeMobilityModel> ueViaSetPos =
            CreateObject<AerospaceDynamicUeMobilityModel>();
        ueViaSetPos->SetPosition(londonEcef);
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(gotEcef, ueViaSetPos->GetGeocentricPosition()),
                              1e-3,
                              "SetGeocentricPosition and SetPosition must agree on WGS84 ECEF");

        // 2. Surface UE (alt = 0 m) WGS84 ECEF round-trip via SetGeocentricPosition
        const Vector seoulSurfaceGeo(37.5665, 126.9780, 0.0);
        const Vector seoulSurfaceEcef =
            AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(seoulSurfaceGeo.x,
                                                                 seoulSurfaceGeo.y,
                                                                 seoulSurfaceGeo.z);
        ueGeo->SetGeocentricPosition(seoulSurfaceEcef);
        const Vector gotSurfGeo = ueGeo->GetGeographicPosition();
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(ueGeo->GetGeocentricPosition(), seoulSurfaceEcef),
                              0.1,
                              "Surface SetGeocentricPosition must round-trip ECEF within 0.1 m");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotSurfGeo.x,
                                  seoulSurfaceGeo.x,
                                  1e-5,
                                  "Surface SetGeocentricPosition latitude mismatch");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotSurfGeo.y,
                                  seoulSurfaceGeo.y,
                                  1e-5,
                                  "Surface SetGeocentricPosition longitude mismatch");
        NS_TEST_EXPECT_MSG_EQ_TOL(gotSurfGeo.z,
                                  0.0,
                                  0.1,
                                  "Surface SetGeocentricPosition altitude must stay near 0 m");
        NS_TEST_EXPECT_MSG_EQ(recorder.count,
                              2u,
                              "Second SetGeocentricPosition call must fire CourseChange");

        // 3. Mid-simulation re-anchoring via SetGeocentricPosition at t = 10 s while moving North
        ue->SetLocalEnuVelocity(0.0, 30.0, 0.0);
        const Vector sydneyGeo(-33.8688, 151.2093, 500.0);
        const Vector sydneyEcef =
            AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(sydneyGeo.x,
                                                                 sydneyGeo.y,
                                                                 sydneyGeo.z);
        bool ranT10 = false;
        bool ranT20 = false;

        Simulator::Schedule(Seconds(10.0), [this, ue, ueGeo, sydneyGeo, sydneyEcef, &ranT10]() {
            ranT10 = true;
            ueGeo->SetGeocentricPosition(sydneyEcef);
            const Vector p10 = ueGeo->GetGeocentricPosition();
            const Vector g10 = ueGeo->GetGeographicPosition();
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(p10, sydneyEcef),
                                  0.1,
                                  "Mid-sim SetGeocentricPosition must reset base time to Now()");
            NS_TEST_EXPECT_MSG_EQ_TOL(g10.x,
                                      sydneyGeo.x,
                                      1e-5,
                                      "Mid-sim SetGeocentricPosition latitude mismatch");
            NS_TEST_EXPECT_MSG_EQ_TOL(g10.y,
                                      sydneyGeo.y,
                                      1e-5,
                                      "Mid-sim SetGeocentricPosition longitude mismatch");
            NS_TEST_EXPECT_MSG_EQ_TOL(g10.z,
                                      sydneyGeo.z,
                                      0.1,
                                      "Mid-sim SetGeocentricPosition altitude mismatch");
            NS_TEST_EXPECT_MSG_EQ_TOL(ue->GetVelocity().GetLength(),
                                      30.0,
                                      0.1,
                                      "SetGeocentricPosition must preserve configured ENU speed");
        });

        Simulator::Schedule(Seconds(20.0), [this, ueGeo, sydneyGeo, sydneyEcef, &ranT20]() {
            ranT20 = true;
            const Vector p20 = ueGeo->GetGeocentricPosition();
            const Vector g20 = ueGeo->GetGeographicPosition();
            NS_TEST_EXPECT_MSG_EQ_TOL(CalculateDistance(sydneyEcef, p20),
                                      300.0,
                                      2.0,
                                      "UE must advance 300 m in 10 s from re-anchored "
                                      "SetGeocentricPosition");
            NS_TEST_EXPECT_MSG_GT(g20.x,
                                  sydneyGeo.x,
                                  "Due-North velocity must increase latitude after re-anchor");
            NS_TEST_EXPECT_MSG_EQ_TOL(g20.z,
                                      sydneyGeo.z,
                                      0.5,
                                      "Level velocity must preserve altitude after re-anchor");
        });

        Simulator::Stop(Seconds(21.0));
        Simulator::Run();
        NS_TEST_EXPECT_MSG_EQ(ranT10, true, "t = 10 s geocentric re-anchor event must run");
        NS_TEST_EXPECT_MSG_EQ(ranT20, true, "t = 20 s post-re-anchor event must run");
    }

    /**
     * Verify AerospaceDynamicUeMobilityModel::Copy() preserves dynamic type, coordinates,
     * velocity, and base time across simulation time, while remaining independent from the
     * original instance and its Node aggregation.
     */
    void RunDynamicUeCopyChecks()
    {
        SimulatorDestroyGuard simGuard;

        Ptr<Node> ueNode = CreateObject<Node>();
        Ptr<AerospaceDynamicUeMobilityModel> orig =
            CreateObject<AerospaceDynamicUeMobilityModel>();
        ueNode->AggregateObject(orig);
        orig->SetInitialGeographicPosition(37.5665, 126.9780, 10000.0);
        orig->SetSpeedAndHeading(250.0, 45.0, 5.0);

        Ptr<const MobilityModel> origBase = orig;
        Ptr<MobilityModel> copy0Base = origBase->Copy();
        NS_TEST_ASSERT_MSG_NE(copy0Base, nullptr, "Dynamic UE Copy() must return non-null Ptr");
        NS_TEST_EXPECT_MSG_NE(PeekPointer(copy0Base),
                              PeekPointer(origBase),
                              "Dynamic UE Copy() must allocate a distinct object");
        NS_TEST_EXPECT_MSG_EQ(copy0Base->GetInstanceTypeId(),
                              AerospaceDynamicUeMobilityModel::GetTypeId(),
                              "Dynamic UE Copy() must preserve AerospaceDynamicUeMobilityModel "
                              "TypeId");
        Ptr<AerospaceDynamicUeMobilityModel> copy0 =
            DynamicCast<AerospaceDynamicUeMobilityModel>(copy0Base);
        NS_TEST_EXPECT_MSG_NE(copy0,
                              nullptr,
                              "Dynamic UE Copy() must not slice to base "
                              "GeocentricConstantPosition");
        NS_TEST_EXPECT_MSG_EQ(copy0Base->GetObject<Node>(),
                              nullptr,
                              "Dynamic UE Copy() must return an unaggregated standalone Object");

        NS_TEST_EXPECT_MSG_LT(CalculateDistance(copy0Base->GetPosition(), orig->GetPosition()),
                              1e-6,
                              "Dynamic UE Copy() position at t = 0 must match original");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(copy0Base->GetVelocity(), orig->GetVelocity()),
                              1e-6,
                              "Dynamic UE Copy() velocity at t = 0 must match original");
        if (copy0)
        {
            NS_TEST_EXPECT_MSG_LT(
                CalculateDistance(copy0->GetGeocentricPosition(), orig->GetGeocentricPosition()),
                1e-6,
                "Dynamic UE Copy() geocentric position at t = 0 must match original");
            NS_TEST_EXPECT_MSG_LT(
                CalculateDistance(copy0->GetGeographicPosition(), orig->GetGeographicPosition()),
                1e-9,
                "Dynamic UE Copy() geographic position at t = 0 must match original");
        }

        Ptr<MobilityModel> copy5Base;
        bool ranT5 = false;
        bool ranT15 = false;

        Simulator::Schedule(Seconds(5.0), [this, orig, origBase, copy0Base, &copy5Base, &ranT5]() {
            ranT5 = true;
            NS_TEST_EXPECT_MSG_LT(
                CalculateDistance(copy0Base->GetPosition(), orig->GetPosition()),
                1e-3,
                "Dynamic UE Copy() must track moving trajectory at t = 5 s");
            NS_TEST_EXPECT_MSG_LT(
                CalculateDistance(copy0Base->GetVelocity(), orig->GetVelocity()),
                1e-3,
                "Dynamic UE Copy() must preserve velocity vector at t = 5 s");

            const Vector velBefore = orig->GetVelocity();
            // Change velocity at t = 5 s to re-anchor m_baseTime = 5 s and verify independence
            orig->SetLocalEnuVelocity(100.0, -50.0, 2.0);
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(copy0Base->GetVelocity(), velBefore),
                                  1e-3,
                                  "Mutating original UE must not affect existing Copy()");

            copy5Base = origBase->Copy();
            NS_TEST_EXPECT_MSG_NE(copy5Base,
                                  nullptr,
                                  "Mid-simulation Dynamic UE Copy() must return non-null Ptr");
            if (copy5Base)
            {
                NS_TEST_EXPECT_MSG_EQ(copy5Base->GetInstanceTypeId(),
                                      AerospaceDynamicUeMobilityModel::GetTypeId(),
                                      "Mid-simulation Dynamic UE Copy() must preserve TypeId");
                NS_TEST_EXPECT_MSG_NE(DynamicCast<AerospaceDynamicUeMobilityModel>(copy5Base),
                                      nullptr,
                                      "Mid-simulation Dynamic UE Copy() must not slice");
                NS_TEST_EXPECT_MSG_LT(
                    CalculateDistance(copy5Base->GetPosition(), orig->GetPosition()),
                    1e-3,
                    "Mid-simulation Dynamic UE Copy() must preserve m_baseTime and position");
                NS_TEST_EXPECT_MSG_LT(
                    CalculateDistance(copy5Base->GetVelocity(), orig->GetVelocity()),
                    1e-3,
                    "Mid-simulation Dynamic UE Copy() must preserve updated velocity");
            }
        });

        Simulator::Schedule(Seconds(15.0), [this, orig, &copy5Base, &ranT15]() {
            ranT15 = true;
            if (copy5Base)
            {
                NS_TEST_EXPECT_MSG_LT(
                    CalculateDistance(copy5Base->GetPosition(), orig->GetPosition()),
                    1e-3,
                    "Mid-simulation Dynamic UE Copy() must track trajectory at t = 15 s");
                NS_TEST_EXPECT_MSG_LT(
                    CalculateDistance(copy5Base->GetVelocity(), orig->GetVelocity()),
                    1e-3,
                    "Mid-simulation Dynamic UE Copy() must match velocity at t = 15 s");

                // Mutate clone (e.g., WraparoundModel virtual positioning) and verify original
                const Vector origPosBefore = orig->GetPosition();
                copy5Base->SetPosition(
                    AerospaceDynamicUeMobilityModel::GeodeticToEcefWgs84(0.0, 0.0, 0.0));
                NS_TEST_EXPECT_MSG_LT(CalculateDistance(orig->GetPosition(), origPosBefore),
                                      1e-6,
                                      "Mutating Dynamic UE Copy() must not alter original");
            }
        });

        Simulator::Stop(Seconds(16.0));
        Simulator::Run();
        NS_TEST_EXPECT_MSG_EQ(ranT5, true, "t = 5 s UE copy event must run");
        NS_TEST_EXPECT_MSG_EQ(ranT15, true, "t = 15 s UE copy event must run");
    }

    /**
     * Verify AerospaceSgp4MobilityModel::Copy() preserves dynamic type, SGP4 (near-Earth LEO)
     * and SDP4 (deep-space GEO) orbital elements and constants, non-zero EpochOffset, live
     * orbital propagation over simulation time, standalone aggregation, and clone independence.
     */
    void RunSgp4CopyChecks()
    {
        SimulatorDestroyGuard simGuard;

        // 1. Near-Earth LEO SGP4 TLE (ISS) with non-zero EpochOffset and Node aggregation
        const std::string iss1 =
            "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9005";
        const std::string iss2 =
            "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.49815350425357";

        Ptr<Node> satNode = CreateObject<Node>();
        Ptr<AerospaceSgp4MobilityModel> leo = CreateObject<AerospaceSgp4MobilityModel>();
        satNode->AggregateObject(leo);
        NS_TEST_ASSERT_MSG_EQ(leo->SetTle(iss1, iss2), true, "ISS TLE must parse cleanly");
        leo->SetEpochOffset(Seconds(600.0));

        Ptr<const MobilityModel> leoBase = leo;
        Ptr<MobilityModel> copyBase = leoBase->Copy();
        NS_TEST_ASSERT_MSG_NE(copyBase, nullptr, "SGP4 Copy() must return non-null Ptr");
        NS_TEST_EXPECT_MSG_NE(PeekPointer(copyBase),
                              PeekPointer(leoBase),
                              "SGP4 Copy() must allocate a distinct object");
        NS_TEST_EXPECT_MSG_EQ(copyBase->GetInstanceTypeId(),
                              AerospaceSgp4MobilityModel::GetTypeId(),
                              "SGP4 Copy() must preserve AerospaceSgp4MobilityModel TypeId");
        Ptr<AerospaceSgp4MobilityModel> leoCopy =
            DynamicCast<AerospaceSgp4MobilityModel>(copyBase);
        NS_TEST_EXPECT_MSG_NE(leoCopy,
                              nullptr,
                              "SGP4 Copy() must not slice to base GeocentricConstantPosition");
        NS_TEST_EXPECT_MSG_EQ(copyBase->GetObject<Node>(),
                              nullptr,
                              "SGP4 Copy() must return an unaggregated standalone Object");

        NS_TEST_EXPECT_MSG_LT(CalculateDistance(copyBase->GetPosition(), leo->GetPosition()),
                              1e-3,
                              "SGP4 Copy() ECEF position at t = 0 must match original");
        NS_TEST_EXPECT_MSG_LT(CalculateDistance(copyBase->GetVelocity(), leo->GetVelocity()),
                              1e-3,
                              "SGP4 Copy() ECEF velocity at t = 0 must match original");
        if (leoCopy)
        {
            NS_TEST_EXPECT_MSG_EQ(leoCopy->GetEpochOffset(),
                                  Seconds(600.0),
                                  "SGP4 Copy() must preserve non-zero EpochOffset attribute");
            NS_TEST_EXPECT_MSG_EQ(leoCopy->IsDeepSpace(),
                                  false,
                                  "LEO SGP4 Copy() must preserve near-Earth mode");
            NS_TEST_EXPECT_MSG_EQ(leoCopy->GetOrbitalElements().noradId,
                                  25544u,
                                  "SGP4 Copy() must preserve parsed NORAD ID");
            NS_TEST_EXPECT_MSG_EQ_TOL(leoCopy->GetOrbitalPeriodSeconds(),
                                      leo->GetOrbitalPeriodSeconds(),
                                      1e-6,
                                      "SGP4 Copy() must preserve orbital period");
            NS_TEST_EXPECT_MSG_LT(
                CalculateDistance(leoCopy->GetGeocentricPosition(), leo->GetGeocentricPosition()),
                1e-3,
                "SGP4 Copy() geocentric position must match original");
            NS_TEST_EXPECT_MSG_LT(
                CalculateDistance(leoCopy->GetGeographicPosition(), leo->GetGeographicPosition()),
                1e-6,
                "SGP4 Copy() geographic position must match original");

            auto [pOrig120, vOrig120] = leo->PropagateEcef(Seconds(120.0));
            auto [pCopy120, vCopy120] = leoCopy->PropagateEcef(Seconds(120.0));
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(pCopy120, pOrig120),
                                  1e-3,
                                  "SGP4 Copy() PropagateEcef position at +120 s must match");
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(vCopy120, vOrig120),
                                  1e-3,
                                  "SGP4 Copy() PropagateEcef velocity at +120 s must match");
        }

        // 2. Deep-space GEO SDP4 TLE with non-zero EpochOffset
        const std::string geo1 =
            "1 41866U 16071A   24001.50000000 -.00000100  00000-0  00000-0 0  9990";
        const std::string geo2 =
            "2 41866   0.0500  85.0000 0001500 120.0000 240.0000  1.00270000 25001";

        Ptr<AerospaceSgp4MobilityModel> geo = CreateObject<AerospaceSgp4MobilityModel>();
        NS_TEST_ASSERT_MSG_EQ(geo->SetTle(geo1, geo2), true, "GEO TLE must parse cleanly");
        geo->SetEpochOffset(Hours(3.0));

        Ptr<MobilityModel> geoCopyBase = geo->Copy();
        NS_TEST_ASSERT_MSG_NE(geoCopyBase, nullptr, "GEO SDP4 Copy() must return non-null Ptr");
        NS_TEST_EXPECT_MSG_EQ(geoCopyBase->GetInstanceTypeId(),
                              AerospaceSgp4MobilityModel::GetTypeId(),
                              "GEO SDP4 Copy() must preserve TypeId");
        Ptr<AerospaceSgp4MobilityModel> geoCopy =
            DynamicCast<AerospaceSgp4MobilityModel>(geoCopyBase);
        NS_TEST_EXPECT_MSG_NE(geoCopy,
                              nullptr,
                              "GEO SDP4 Copy() must not slice to base class");
        if (geoCopy)
        {
            NS_TEST_EXPECT_MSG_EQ(geoCopy->IsDeepSpace(),
                                  true,
                                  "GEO SDP4 Copy() must preserve deep-space SDP4 branch");
            NS_TEST_EXPECT_MSG_EQ(geoCopy->GetEpochOffset(),
                                  Hours(3.0),
                                  "GEO SDP4 Copy() must preserve EpochOffset");
            NS_TEST_EXPECT_MSG_EQ(geoCopy->GetOrbitalElements().noradId,
                                  41866u,
                                  "GEO SDP4 Copy() must preserve NORAD ID");
            auto [pGeoOrig, vGeoOrig] = geo->PropagateEcef(Hours(6.0));
            auto [pGeoCopy, vGeoCopy] = geoCopy->PropagateEcef(Hours(6.0));
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(pGeoCopy, pGeoOrig),
                                  1e-3,
                                  "GEO SDP4 Copy() position at +6 h must match original");
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(vGeoCopy, vGeoOrig),
                                  1e-3,
                                  "GEO SDP4 Copy() velocity at +6 h must match original");
        }

        // 3. Live time evolution and clone independence at t = 30 s
        bool ranT30 = false;
        Simulator::Schedule(Seconds(30.0), [this, leo, copyBase, leoCopy, &ranT30]() {
            ranT30 = true;
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(copyBase->GetPosition(), leo->GetPosition()),
                                  1e-3,
                                  "SGP4 Copy() must dynamically propagate ECEF position at t=30 s");
            NS_TEST_EXPECT_MSG_LT(CalculateDistance(copyBase->GetVelocity(), leo->GetVelocity()),
                                  1e-3,
                                  "SGP4 Copy() must dynamically propagate ECEF velocity at t=30 s");

            if (leoCopy)
            {
                const Vector leoPosBefore = leo->GetPosition();
                leoCopy->SetCircularOrbit(1200.0, 87.0, 45.0, 90.0);
                leoCopy->SetEpochOffset(Seconds(0.0));
                NS_TEST_EXPECT_MSG_EQ(leo->GetOrbitalElements().noradId,
                                      25544u,
                                      "Mutating SGP4 Copy() must not alter original orbital "
                                      "elements");
                NS_TEST_EXPECT_MSG_EQ(leo->GetEpochOffset(),
                                      Seconds(600.0),
                                      "Mutating SGP4 Copy() must not alter original EpochOffset");
                NS_TEST_EXPECT_MSG_LT(CalculateDistance(leo->GetPosition(), leoPosBefore),
                                      1e-6,
                                      "Mutating SGP4 Copy() must not alter original position");
                NS_TEST_EXPECT_MSG_GT(CalculateDistance(leo->GetPosition(), leoCopy->GetPosition()),
                                      1e5,
                                      "Reconfigured SGP4 Copy() must diverge from original orbit");
            }
        });

        Simulator::Stop(Seconds(31.0));
        Simulator::Run();
        NS_TEST_EXPECT_MSG_EQ(ranT30, true, "t = 30 s SGP4 copy event must run");
    }

    void DoRun() override
    {
        RunSetGeographicPositionChecks();
        RunSetGeocentricPositionChecks();
        RunDynamicUeCopyChecks();
        RunSgp4CopyChecks();
    }
};

class AerospaceModuleTestSuite : public TestSuite
{
  public:
    AerospaceModuleTestSuite()
        : TestSuite("aerospace-module", Type::UNIT)
    {
        AddTestCase(new AerospaceCommonBasicTestCase(), Duration::QUICK);
        AddTestCase(new AerospacePhase0CoreFixesTestCase(), Duration::QUICK);
        AddTestCase(new AerospaceGeocentricMobilityApiTestCase(), Duration::QUICK);
    }
};

static AerospaceModuleTestSuite g_aerospaceModuleTestSuite;

} // namespace

} // namespace ns3
