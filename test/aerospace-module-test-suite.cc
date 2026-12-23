// SPDX-License-Identifier: GPL-2.0-only

#include "ns3/boolean.h"
#include "ns3/double.h"
#include "ns3/geocentric-ecef-mobility-model.h"
#include "ns3/isotropic-antenna-model.h"
#include "ns3/leo-circular-orbit-mobility-model.h"
#include "ns3/node.h"
#include "ns3/aerospace-common.h"
#include "ns3/pointer.h"
#include "ns3/simulator.h"
#include "ns3/test.h"
#include "ns3/three-gpp-channel-model.h"
#include "ns3/three-gpp-propagation-loss-model.h"
#include "ns3/three-gpp-spectrum-propagation-loss-model.h"
#include "ns3/uinteger.h"
#include "ns3/uniform-planar-array.h"

#include <cmath>

namespace ns3
{

namespace
{

class AerospaceCommonBasicTestCase : public TestCase
{
  public:
    AerospaceCommonBasicTestCase()
        : TestCase("Verify NTN common ephemeris and TA common helpers")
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

        aerospace::AerospaceTaCommonInfo ta;
        ta.taCommonSec = 0.010;
        ta.taCommonDriftSecPerSec = -1e-5;
        ta.taCommonDriftVariant = 2e-6;
        ta.epochTime = Seconds(0.0);
        NS_TEST_ASSERT_MSG_EQ_TOL(ta.Evaluate(Seconds(2.0)),
                                  0.010 - 2e-5 + 4e-6,
                                  1e-12,
                                  "TA common quadratic mismatch");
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

class AerospaceModuleTestSuite : public TestSuite
{
  public:
    AerospaceModuleTestSuite()
        : TestSuite("aerospace-module", Type::UNIT)
    {
        AddTestCase(new AerospaceCommonBasicTestCase(), Duration::QUICK);
        AddTestCase(new AerospacePhase0CoreFixesTestCase(), Duration::QUICK);
    }
};

static AerospaceModuleTestSuite g_aerospaceModuleTestSuite;

} // namespace

} // namespace ns3
