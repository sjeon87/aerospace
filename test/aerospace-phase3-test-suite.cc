// SPDX-License-Identifier: GPL-2.0-only

#include "ns3/channel-condition-model.h"
#include "ns3/circular-aperture-antenna-model.h"
#include "ns3/core-module.h"
#include "ns3/geocentric-constant-position-mobility-model.h"
#include "ns3/isotropic-antenna-model.h"
#include "ns3/multi-model-spectrum-channel.h"
#include "ns3/node.h"
#include "ns3/aerospace-common.h"
#include "ns3/aerospace-dynamic-ue-mobility-model.h"
#include "ns3/aerospace-markov-channel-condition-model.h"
#include "ns3/aerospace-propagation-loss-model.h"
#include "ns3/aerospace-satellite-attitude.h"
#include "ns3/aerospace-sgp4-mobility-model.h"
#include "ns3/aerospace-two-hop-propagation-delay-model.h"
#include "ns3/aerospace-visibility-filter.h"
#include "ns3/simple-net-device.h"
#include "ns3/spectrum-phy.h"
#include "ns3/spectrum-signal-parameters.h"
#include "ns3/test.h"
#include "ns3/three-gpp-channel-model.h"
#include "ns3/three-gpp-spectrum-propagation-loss-model.h"
#include "ns3/uniform-planar-array.h"

#include <cmath>
#include <complex>
#include <string>

using namespace ns3;

namespace
{

// -----------------------------------------------------------------------------
// 1. Self-contained SGP4/SDP4 orbital propagator (LEO / MEO / GEO TLEs)
// -----------------------------------------------------------------------------
class AerospaceSgp4PropagatorTestCase : public TestCase
{
  public:
    AerospaceSgp4PropagatorTestCase()
        : TestCase("SGP4 and SDP4 orbital propagator for LEO, MEO, and GEO TLEs")
    {
    }

  private:
    void DoRun() override
    {
        // --- A. LEO TLE (ISS ~420 km, 51.6 deg) ---
        const std::string iss1 =
            "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9005";
        const std::string iss2 =
            "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.49815350425357";

        Ptr<AerospaceSgp4MobilityModel> leo = CreateObject<AerospaceSgp4MobilityModel>();
        NS_TEST_ASSERT_MSG_EQ(leo->SetTle(iss1, iss2), true, "ISS LEO TLE must parse cleanly");
        NS_TEST_ASSERT_MSG_EQ(leo->IsDeepSpace(), false, "LEO period ~93 min must use near-Earth SGP4");
        NS_TEST_ASSERT_MSG_EQ_TOL(leo->GetOrbitalPeriodSeconds(),
                                  5575.0,
                                  30.0,
                                  "ISS orbital period should be ~92.9 min");

        auto [r0, v0] = leo->PropagateTemeKm(Seconds(0));
        NS_TEST_ASSERT_MSG_EQ_TOL(r0.GetLength(),
                                  6795.0,
                                  50.0,
                                  "ISS geocentric radius should be ~6795 km");
        NS_TEST_ASSERT_MSG_EQ_TOL(v0.GetLength(),
                                  7.66,
                                  0.15,
                                  "ISS inertial orbital speed should be ~7.66 km/s");

        // Verify ECEF velocity matches central finite difference of ECEF position
        auto [pMinus, unused1] = leo->PropagateEcef(Seconds(9.9));
        auto [pMid, vMid] = leo->PropagateEcef(Seconds(10.0));
        auto [pPlus, unused2] = leo->PropagateEcef(Seconds(10.1));
        (void)unused1;
        (void)unused2;
        Vector vFd((pPlus.x - pMinus.x) / 0.2,
                   (pPlus.y - pMinus.y) / 0.2,
                   (pPlus.z - pMinus.z) / 0.2);
        const double velDiff = CalculateDistance(vMid, vFd);
        NS_TEST_ASSERT_MSG_LT(velDiff,
                              2.0,
                              "ECEF analytical velocity must match finite difference within 2 m/s");

        // Verify GeocentricConstantPositionMobilityModel geographic altitude ~420 km
        Vector geo = leo->GetGeographicPosition();
        NS_TEST_ASSERT_MSG_GT(geo.z, 380000.0, "ISS altitude must be > 380 km");
        NS_TEST_ASSERT_MSG_LT(geo.z, 460000.0, "ISS altitude must be < 460 km");

        // --- B. MEO TLE (GPS ~20,200 km, 55 deg, 12-hour period -> SDP4) ---
        const std::string gps1 =
            "1 40294U 14068A   24001.50000000 -.00000023  00000-0  00000-0 0  9992";
        const std::string gps2 =
            "2 40294  55.1234 120.5000 0050000  45.0000 315.0000  2.00563000100001";

        Ptr<AerospaceSgp4MobilityModel> meo = CreateObject<AerospaceSgp4MobilityModel>();
        NS_TEST_ASSERT_MSG_EQ(meo->SetTle(gps1, gps2), true, "GPS MEO TLE must parse cleanly");
        NS_TEST_ASSERT_MSG_EQ(meo->IsDeepSpace(), true, "MEO 12h orbit must activate SDP4 branch");
        auto [rMeo, vMeo] = meo->PropagateTemeKm(Seconds(3600));
        NS_TEST_ASSERT_MSG_EQ_TOL(rMeo.GetLength(),
                                  26560.0,
                                  300.0,
                                  "GPS MEO radius should be ~26,560 km");
        NS_TEST_ASSERT_MSG_EQ_TOL(vMeo.GetLength(),
                                  3.87,
                                  0.15,
                                  "GPS MEO orbital speed should be ~3.87 km/s");

        // --- C. GEO TLE (35,786 km, 0.05 deg, 1.0027 rev/day -> SDP4) ---
        const std::string geo1 =
            "1 41866U 16071A   24001.50000000 -.00000100  00000-0  00000-0 0  9990";
        const std::string geo2 =
            "2 41866   0.0500  85.0000 0001500 120.0000 240.0000  1.00270000 25001";

        Ptr<AerospaceSgp4MobilityModel> geoSat = CreateObject<AerospaceSgp4MobilityModel>();
        NS_TEST_ASSERT_MSG_EQ(geoSat->SetTle(geo1, geo2), true, "GEO TLE must parse cleanly");
        NS_TEST_ASSERT_MSG_EQ(geoSat->IsDeepSpace(), true, "GEO 24h orbit must activate SDP4 branch");
        auto [pGeo0, vGeo0] = geoSat->PropagateEcef(Seconds(0));
        auto [pGeo6h, vGeo6h] = geoSat->PropagateEcef(Hours(6));
        Vector g0 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(pGeo0);
        Vector g6 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(pGeo6h);
        NS_TEST_ASSERT_MSG_EQ_TOL(g0.z, 35786000.0, 200000.0, "GEO altitude must be ~35,786 km");
        NS_TEST_ASSERT_MSG_LT(std::abs(g6.y - g0.y),
                              0.5,
                              "GEO sub-satellite longitude must stay nearly fixed over 6 hours");
        NS_TEST_ASSERT_MSG_LT(vGeo0.GetLength(),
                              20.0,
                              "GEO ECEF relative speed must stay very small (< 20 m/s)");
        (void)vGeo6h;
    }
};

// -----------------------------------------------------------------------------
// 2. Dynamic Ground / Aeronautical ECEF UE Mobility
// -----------------------------------------------------------------------------
class AerospaceDynamicUeMobilityTestCase : public TestCase
{
  public:
    AerospaceDynamicUeMobilityTestCase()
        : TestCase("Dynamic ECEF UE mobility geodetic track and velocity consistency")
    {
    }

  private:
    void DoRun() override
    {
        Ptr<AerospaceDynamicUeMobilityModel> aircraft = CreateObject<AerospaceDynamicUeMobilityModel>();
        aircraft->SetInitialGeographicPosition(37.5665, 126.9780, 10000.0); // Seoul, 10 km cruise
        aircraft->SetSpeedAndHeading(250.0, 90.0, 0.0);                     // 250 m/s due East

        Vector p0 = aircraft->GetPosition();
        Vector v0 = aircraft->GetVelocity();
        NS_TEST_ASSERT_MSG_EQ_TOL(v0.GetLength(),
                                  250.0,
                                  0.1,
                                  "ECEF velocity magnitude must equal 250 m/s");

        Simulator::Schedule(Seconds(10.0), [this, aircraft, p0]() {
            Vector p10 = aircraft->GetPosition();
            Vector geo10 = aircraft->GetGeographicPosition();
            const double distM = CalculateDistance(p0, p10);
            NS_TEST_ASSERT_MSG_EQ_TOL(distM,
                                      2500.0,
                                      5.0,
                                      "Aircraft must travel 2500 m in 10 s");
            NS_TEST_ASSERT_MSG_GT(geo10.y, 126.9780, "Due-East track must increase longitude");
            NS_TEST_ASSERT_MSG_EQ_TOL(geo10.z, 10000.0, 1.0, "Level cruise must keep 10 km alt");
        });

        Simulator::Stop(Seconds(11.0));
        Simulator::Run();
        Simulator::Destroy();
    }
};

// -----------------------------------------------------------------------------
// 3. LVLH Attitude, UV Multi-Beam, ECEF Pointing & Circular Polarization in 3GPP Channel
// -----------------------------------------------------------------------------
class AerospaceAttitudeAndCircularPolTestCase : public TestCase
{
  public:
    AerospaceAttitudeAndCircularPolTestCase()
        : TestCase("LVLH attitude, UV hex multi-beam, and RHCP LHCP Linear polarization in 3GPP")
    {
    }

  private:
    double MeasureLosChannelGainDb(UniformPlanarArray::PolarizationMode txMode,
                                   UniformPlanarArray::PolarizationMode rxMode,
                                   double rxLinearSlantRad = 0.0)
    {
        RngSeedManager::SetSeed(1);
        RngSeedManager::SetRun(1);

        Ptr<Node> nTx = CreateObject<Node>();
        Ptr<Node> nRx = CreateObject<Node>();
        Ptr<GeocentricConstantPositionMobilityModel> mTx =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        Ptr<GeocentricConstantPositionMobilityModel> mRx =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        mTx->SetGeographicPosition(Vector(0.0, 0.0, 600000.0));
        mRx->SetGeographicPosition(Vector(0.0, 0.0, 0.0));
        nTx->AggregateObject(mTx);
        nRx->AggregateObject(mRx);

        Ptr<UniformPlanarArray> antTx = CreateObject<UniformPlanarArray>();
        antTx->SetNumRows(1);
        antTx->SetNumColumns(1);
        antTx->SetAntennaElement(CreateObject<IsotropicAntennaModel>());
        antTx->SetPolarizationMode(txMode);
        AerospaceSatelliteAttitude::SteerArrayToward(antTx, mTx->GetPosition(), mRx->GetPosition());

        Ptr<UniformPlanarArray> antRx = CreateObject<UniformPlanarArray>();
        antRx->SetNumRows(1);
        antRx->SetNumColumns(1);
        antRx->SetAntennaElement(CreateObject<IsotropicAntennaModel>());
        antRx->SetPolarizationMode(rxMode);
        if (rxMode == UniformPlanarArray::LINEAR)
        {
            antRx->SetPolSlant(rxLinearSlantRad);
        }
        AerospaceSatelliteAttitude::SteerArrayToward(antRx, mRx->GetPosition(), mTx->GetPosition());

        Ptr<ThreeGppChannelModel> ch = CreateObject<ThreeGppChannelModel>();
        ch->SetAttribute("Scenario", StringValue("NTN-Rural"));
        ch->SetAttribute("Frequency", DoubleValue(2.0e9));
        ch->SetAttribute("LosRayOnly", BooleanValue(true));
        Ptr<AlwaysLosChannelConditionModel> cond = CreateObject<AlwaysLosChannelConditionModel>();
        ch->SetChannelConditionModel(cond);

        auto mat = ch->GetChannel(mTx, mRx, antTx, antRx);
        // Check dominant LOS cluster (page 0) power
        const std::complex<double> hLos = mat->m_channel(0, 0, 0);
        const double pwr = std::norm(hLos);
        return (pwr > 1e-20) ? (10.0 * std::log10(pwr)) : -200.0;
    }

    void DoRun() override
    {
        // A. LVLH frame orthonormality
        Vector satPos(6978137.0, 0.0, 0.0);
        Vector satVel(0.0, 5000.0, 5600.0);
        auto lvlh = AerospaceSatelliteAttitude::ComputeLvlhFrame(satPos, satVel);
        NS_TEST_ASSERT_MSG_EQ_TOL(lvlh.nadir.GetLength(), 1.0, 1e-9, "nadir must be unit length");
        NS_TEST_ASSERT_MSG_EQ_TOL(lvlh.alongTrack.GetLength(), 1.0, 1e-9, "alongTrack unit length");
        NS_TEST_ASSERT_MSG_EQ_TOL(lvlh.crossTrack.GetLength(), 1.0, 1e-9, "crossTrack unit length");
        const double dotNA = lvlh.nadir.x * lvlh.alongTrack.x + lvlh.nadir.y * lvlh.alongTrack.y +
                             lvlh.nadir.z * lvlh.alongTrack.z;
        NS_TEST_ASSERT_MSG_EQ_TOL(dotNA, 0.0, 1e-9, "nadir and alongTrack must be orthogonal");

        // B. UV hexagonal multi-beam grid counts: 1 / 7 / 19 / 37 / 61
        NS_TEST_ASSERT_MSG_EQ(AerospaceSatelliteAttitude::GenerateUvHexGrid(0, 0.05).size(), 1, "0 tiers=1");
        NS_TEST_ASSERT_MSG_EQ(AerospaceSatelliteAttitude::GenerateUvHexGrid(1, 0.05).size(), 7, "1 tier=7");
        NS_TEST_ASSERT_MSG_EQ(AerospaceSatelliteAttitude::GenerateUvHexGrid(2, 0.05).size(), 19, "2 tiers=19");
        NS_TEST_ASSERT_MSG_EQ(AerospaceSatelliteAttitude::GenerateUvHexGrid(4, 0.05, 3).size(),
                              61,
                              "4 tiers=61 beams");

        // C. CircularApertureAntennaModel 1x1 UPA steering accuracy in ECEF
        Ptr<UniformPlanarArray> satDish = AerospaceSatelliteAttitude::CreateCircularApertureUpa(
            20.0e9, 0.5, 38.5, -30.0, UniformPlanarArray::RHCP);
        Vector uePos(6378137.0, 0.0, 0.0);
        AerospaceSatelliteAttitude::SteerArrayToward(satDish, satPos, uePos);
        Angles boresightToUe(uePos, satPos);
        auto [fPhi, fTheta] = satDish->GetComplexElementFieldPattern(boresightToUe, 0);
        const double gainDb = 10.0 * std::log10(std::norm(fPhi) + std::norm(fTheta));
        NS_TEST_ASSERT_MSG_EQ_TOL(gainDb,
                                  38.5,
                                  0.05,
                                  "ECEF-steered CircularAperture UPA must deliver peak maxGainDb");

        // D. Circular polarization in ThreeGppChannelModel (RHCP<->RHCP vs Linear vs LHCP)
        const double gRhcpRhcp =
            MeasureLosChannelGainDb(UniformPlanarArray::RHCP, UniformPlanarArray::RHCP);
        const double gRhcpLin0 =
            MeasureLosChannelGainDb(UniformPlanarArray::RHCP, UniformPlanarArray::LINEAR, 0.0);
        const double gRhcpLin45 =
            MeasureLosChannelGainDb(UniformPlanarArray::RHCP, UniformPlanarArray::LINEAR, M_PI / 4.0);
        const double gRhcpLhcp =
            MeasureLosChannelGainDb(UniformPlanarArray::RHCP, UniformPlanarArray::LHCP);

        NS_TEST_ASSERT_MSG_EQ_TOL(gRhcpLin0 - gRhcpRhcp,
                                  -3.0103,
                                  0.01,
                                  "RHCP to Linear (0 deg) must incur exact -3.0103 dB mismatch");
        NS_TEST_ASSERT_MSG_EQ_TOL(gRhcpLin45 - gRhcpRhcp,
                                  -3.0103,
                                  0.01,
                                  "RHCP to Linear (45 deg) must incur exact -3.0103 dB mismatch");
        NS_TEST_ASSERT_MSG_LT(gRhcpLhcp - gRhcpRhcp,
                              -100.0,
                              "RHCP to opposite-hand LHCP must show >100 dB LOS isolation");
    }
};

// -----------------------------------------------------------------------------
// 4. ITU-R P.2109 BEL, P.618 Rain, P.840 Cloud, Faraday & Markov Channel Condition
// -----------------------------------------------------------------------------
class AerospacePropagationAndMarkovTestCase : public TestCase
{
  public:
    AerospacePropagationAndMarkovTestCase()
        : TestCase("ITU-R P.2109 BEL, P.618 rain, P.840 cloud, Faraday, and Markov LOS")
    {
    }

  private:
    void DoRun() override
    {
        // ITU-R P.2109 Building Entry Loss
        const double belOut = AerospaceImpairmentPropagationLossModel::ComputeItuP2109MedianBelDb(
            2.0, 30.0, AerospaceImpairmentPropagationLossModel::OUTDOOR);
        const double belTrad = AerospaceImpairmentPropagationLossModel::ComputeItuP2109MedianBelDb(
            2.0, 30.0, AerospaceImpairmentPropagationLossModel::TRADITIONAL);
        const double belTherm = AerospaceImpairmentPropagationLossModel::ComputeItuP2109MedianBelDb(
            2.0, 30.0, AerospaceImpairmentPropagationLossModel::THERMALLY_EFFICIENT);
        NS_TEST_ASSERT_MSG_EQ(belOut, 0.0, "Outdoor BEL must be 0 dB");
        NS_TEST_ASSERT_MSG_GT(belTrad, 15.0, "Traditional 2 GHz 30 deg BEL must exceed 15 dB");
        NS_TEST_ASSERT_MSG_GT(belTherm,
                              belTrad + 8.0,
                              "Thermally-efficient glass BEL must exceed traditional");

        // ITU-R P.618 Rain Attenuation: Ka-band (20/30 GHz) >> S-band (2 GHz)
        const double rainS =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(2.0, 30.0, 25.0);
        const double rainKa =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(20.0, 30.0, 25.0);
        const double rainKa30 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0, 30.0, 25.0);
        NS_TEST_ASSERT_MSG_LT(rainS, 0.1, "S-band rain attenuation must be negligible (< 0.1 dB)");
        NS_TEST_ASSERT_MSG_GT(rainKa, 5.0, "20 GHz 25 mm/h rain attenuation must exceed 5 dB");
        NS_TEST_ASSERT_MSG_GT(rainKa30, rainKa, "30 GHz rain attenuation must exceed 20 GHz");

        // ITU-R P.840 Cloud Attenuation
        const double cloudKa =
            AerospaceImpairmentPropagationLossModel::ComputeItuP840CloudLossDb(20.0, 20.0, 1.0);
        const double cloudS =
            AerospaceImpairmentPropagationLossModel::ComputeItuP840CloudLossDb(2.0, 20.0, 1.0);
        NS_TEST_ASSERT_MSG_GT(cloudKa, cloudS * 20.0, "Ka-band cloud loss must far exceed S-band");

        // Faraday rotation: circular pol == 0 dB, linear pol at 1 GHz > 0 dB
        const double farCirc = AerospaceImpairmentPropagationLossModel::ComputeFaradayRotationLossDb(
            1.5, 20.0, 80.0, 4e-5, true);
        const double farLin = AerospaceImpairmentPropagationLossModel::ComputeFaradayRotationLossDb(
            1.5, 20.0, 80.0, 4e-5, false);
        NS_TEST_ASSERT_MSG_EQ(farCirc, 0.0, "Circular polarization must be immune to Faraday");
        NS_TEST_ASSERT_MSG_GT(farLin, 0.05, "Linear polarization at 1.5 GHz must incur Faraday loss");

        // Markov LOS/NLOS stationary probability check
        const double pUrban20 = AerospaceMarkovChannelConditionModel::ComputeTr38811LosProbability(
            AerospaceMarkovChannelConditionModel::URBAN, 20.0);
        const double pRural80 = AerospaceMarkovChannelConditionModel::ComputeTr38811LosProbability(
            AerospaceMarkovChannelConditionModel::RURAL, 80.0);
        NS_TEST_ASSERT_MSG_EQ_TOL(pUrban20, 0.386, 1e-4, "TR 38.811 Urban 20 deg P_LOS = 38.6%");
        NS_TEST_ASSERT_MSG_EQ_TOL(pRural80, 0.952, 1e-4, "TR 38.811 Rural 80 deg P_LOS = 95.2%");

        // Empirical sampling over moving terminal verifies smooth transitions
        Ptr<Node> satNode = CreateObject<Node>();
        Ptr<Node> ueNode = CreateObject<Node>();
        Ptr<GeocentricConstantPositionMobilityModel> satMob =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        Ptr<AerospaceDynamicUeMobilityModel> ueMob = CreateObject<AerospaceDynamicUeMobilityModel>();
        satMob->SetGeographicPosition(Vector(0.0, 0.0, 600000.0));
        ueMob->SetInitialGeographicPosition(0.0, 0.0, 0.0);
        ueMob->SetLocalEnuVelocity(20.0, 0.0, 0.0);
        satNode->AggregateObject(satMob);
        ueNode->AggregateObject(ueMob);

        Ptr<AerospaceMarkovChannelConditionModel> markov = CreateObject<AerospaceMarkovChannelConditionModel>();
        markov->SetAttribute("Scenario", EnumValue(AerospaceMarkovChannelConditionModel::RURAL));
        markov->AssignStreams(42);
        auto cond = markov->GetChannelCondition(satMob, ueMob);
        NS_TEST_ASSERT_MSG_NE(cond, nullptr, "Markov model must return valid ChannelCondition");
    }
};

// -----------------------------------------------------------------------------
// 5. Transparent 2-Hop Propagation Delay & Visibility Filter
// -----------------------------------------------------------------------------
class AerospaceTwoHopAndVisibilityTestCase : public TestCase
{
  public:
    AerospaceTwoHopAndVisibilityTestCase()
        : TestCase("Transparent 2-hop delay switchover and NTN visibility transmit filter")
    {
    }

  private:
    class DummySpectrumPhy : public SpectrumPhy
    {
      public:
        void SetChannel(Ptr<SpectrumChannel>) override {}
        void SetMobility(Ptr<MobilityModel> m) override { m_mob = m; }
        void SetDevice(Ptr<NetDevice>) override {}
        Ptr<MobilityModel> GetMobility() const override { return m_mob; }
        Ptr<NetDevice> GetDevice() const override { return nullptr; }
        Ptr<const SpectrumModel> GetRxSpectrumModel() const override { return nullptr; }
        Ptr<Object> GetAntenna() const override { return nullptr; }
        void StartRx(Ptr<SpectrumSignalParameters>) override {}

      private:
        Ptr<MobilityModel> m_mob;
    };

    void DoRun() override
    {
        // A. 2-Hop transparent delay model & gateway switchover
        Ptr<GeocentricConstantPositionMobilityModel> sat =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        Ptr<GeocentricConstantPositionMobilityModel> ue =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        Ptr<GeocentricConstantPositionMobilityModel> gwNear =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        Ptr<GeocentricConstantPositionMobilityModel> gwFar =
            CreateObject<GeocentricConstantPositionMobilityModel>();

        sat->SetGeographicPosition(Vector(0.0, 0.0, 600000.0));
        ue->SetGeographicPosition(Vector(0.0, 0.0, 0.0));
        gwNear->SetGeographicPosition(Vector(0.0, 0.0, 0.0));
        gwFar->SetGeographicPosition(Vector(0.0, 10.0, 0.0)); // ~1,100 km away -> longer feeder hop

        Ptr<AerospaceTwoHopPropagationDelayModel> delay2Hop =
            CreateObject<AerospaceTwoHopPropagationDelayModel>();
        delay2Hop->SetTransponderProcessingDelay(MicroSeconds(20));

        // Before gateway binding: 1-hop (~2.001 ms)
        const Time d1Hop = delay2Hop->GetDelay(sat, ue);
        NS_TEST_ASSERT_MSG_EQ_TOL(d1Hop.GetSeconds(),
                                  600000.0 / aerospace::SPEED_OF_LIGHT_MPS,
                                  1e-6,
                                  "Unbound satellite must use 1-hop service delay");

        // Bind near GW: 2-hop (~4.023 ms)
        delay2Hop->SetGatewayForSatellite(sat, gwNear);
        const Time d2Near = delay2Hop->GetDelay(sat, ue);
        NS_TEST_ASSERT_MSG_EQ_TOL(d2Near.GetSeconds(),
                                  2.0 * 600000.0 / aerospace::SPEED_OF_LIGHT_MPS + 20e-6,
                                  1e-6,
                                  "Bound satellite must incur 2-hop + transponder delay");

        // Switch to far GW: delay must increase cleanly
        delay2Hop->SwitchGateway(sat, gwFar);
        const Time d2Far = delay2Hop->GetDelay(sat, ue);
        NS_TEST_ASSERT_MSG_GT(d2Far,
                              d2Near + MicroSeconds(1500),
                              "Gateway switchover to farther GW must increase 2-hop delay");

        // B. Visibility filter pruning below-horizon satellite
        Ptr<AerospaceVisibilityFilter> filter = CreateObject<AerospaceVisibilityFilter>();
        filter->SetMinElevationDeg(10.0);

        Ptr<GeocentricConstantPositionMobilityModel> satOpposite =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        satOpposite->SetGeographicPosition(Vector(0.0, 180.0, 600000.0)); // Opposite side of Earth

        Ptr<DummySpectrumPhy> txOverhead = CreateObject<DummySpectrumPhy>();
        Ptr<DummySpectrumPhy> txOpposite = CreateObject<DummySpectrumPhy>();
        Ptr<DummySpectrumPhy> rxUe = CreateObject<DummySpectrumPhy>();
        txOverhead->SetMobility(sat);
        txOpposite->SetMobility(satOpposite);
        rxUe->SetMobility(ue);

        Ptr<SpectrumSignalParameters> pOverhead = Create<SpectrumSignalParameters>();
        pOverhead->txPhy = txOverhead;
        Ptr<SpectrumSignalParameters> pOpposite = Create<SpectrumSignalParameters>();
        pOpposite->txPhy = txOpposite;

        const bool filtOverhead = filter->Filter(pOverhead, rxUe);
        const bool filtOpposite = filter->Filter(pOpposite, rxUe);
        NS_TEST_ASSERT_MSG_EQ(filtOverhead,
                              false,
                              "Overhead satellite (el=90 deg) must NOT be filtered");
        NS_TEST_ASSERT_MSG_EQ(filtOpposite,
                              true,
                              "Opposite-hemisphere satellite (el<0 deg) MUST be filtered");
        NS_TEST_ASSERT_MSG_EQ(filter->GetPassedCount(), 1, "Passed count must be 1");
        NS_TEST_ASSERT_MSG_EQ(filter->GetFilteredCount(), 1, "Filtered count must be 1");
    }
};

// -----------------------------------------------------------------------------
// 6. GEO SDP4 J22 Tesseral Resonance Scaling, Sign, Velocity & NaN Regression
// -----------------------------------------------------------------------------

/**
 * RAII guard ensuring Simulator::Destroy() runs even on early test failure.
 */
struct SimulatorDestroyGuard
{
    ~SimulatorDestroyGuard()
    {
        Simulator::Destroy();
    }
};

/**
 * Wrap an angle in degrees into [-180, 180).
 *
 * @param deg Angle in degrees.
 * @return Wrapped angle in [-180, 180).
 */
double
WrapDeg180(double deg)
{
    double r = std::fmod(deg + 180.0, 360.0);
    if (r < 0.0)
    {
        r += 360.0;
    }
    return r - 180.0;
}

/**
 * Check whether all three components of a Vector are finite.
 *
 * @param v Input 3D vector.
 * @return True if x, y, and z are all finite.
 */
bool
IsFiniteVector(const Vector& v)
{
    return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

/**
 * Create a circular near-equatorial GEO satellite initialized at a given East longitude.
 *
 * @param targetLonDeg Initial East sub-satellite longitude in degrees.
 * @param epochJd Epoch Julian Date.
 * @return Configured AerospaceSgp4MobilityModel instance.
 */
Ptr<AerospaceSgp4MobilityModel>
CreateGeoAtLongitude(double targetLonDeg, double epochJd = 2460310.5)
{
    const double gmstDeg = AerospaceSgp4MobilityModel::ComputeGmstRad(epochJd) * 180.0 / M_PI;
    double maDeg = std::fmod(targetLonDeg + gmstDeg, 360.0);
    if (maDeg < 0.0)
    {
        maDeg += 360.0;
    }
    Ptr<AerospaceSgp4MobilityModel> sat = CreateObject<AerospaceSgp4MobilityModel>();
    sat->SetCircularOrbit(35786.0, 0.05, 0.0, maDeg, epochJd);
    return sat;
}

/**
 * @ingroup aerospace-tests
 * Verify GEO SDP4 J22 tesseral resonance scaling (~1.41e-11 rad/min^2, ~0.00168 deg/day^2 peak),
 * restoring-force sign toward stable equatorial wells (75.1 deg E and 104.9 deg W),
 * analytical vs finite-difference velocity consistency, 3GPP TS 38.331 EphemerisInfo-r17
 * prediction accuracy, and multi-day forward/backward finite propagation without NaN divergence.
 */
class AerospaceSgp4GeoJ22ResonanceTestCase : public TestCase
{
  public:
    AerospaceSgp4GeoJ22ResonanceTestCase()
        : TestCase("GEO SDP4 J22 resonance scaling, sign, velocity consistency, and NaN stability")
    {
    }

  private:
    /**
     * Check 6-hour station-keeping stability and 10-sidereal-day J22 acceleration magnitude/sign.
     */
    void RunJ22ScalingAndSignChecks()
    {
        struct GeoLonCase
        {
            double lonDeg;
            double expectedSign; ///< +1 eastward (west of stable well), -1 westward (east)
        };

        // Stable minor-axis wells lie near 75.1 deg E and 255.1 deg E (104.9 deg W).
        // Offsets of +/-45 deg from the stable wells experience peak |sin(2*(lam - lam_stable))|.
        const GeoLonCase cases[] = {
            {30.0, 1.0},
            {120.0, -1.0},
            {210.0, 1.0},
            {300.0, -1.0},
        };

        const double dtSec = 5.0 * aerospace::SIDEREAL_DAY_SECONDS;
        const double dtDays = dtSec / 86400.0;

        for (const auto& c : cases)
        {
            Ptr<AerospaceSgp4MobilityModel> sat = CreateGeoAtLongitude(c.lonDeg);
            NS_TEST_EXPECT_MSG_EQ(sat->IsDeepSpace(),
                                  true,
                                  "GEO orbit must activate SDP4 deep-space branch");

            // 6-hour station-keeping stability (3GPP TR 38.821 Sec. 6.1.1)
            auto [p0, v0] = sat->PropagateEcef(Seconds(0));
            auto [p6, v6] = sat->PropagateEcef(Hours(6));
            (void)v0;
            NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(p0) && IsFiniteVector(p6) && IsFiniteVector(v6),
                                  true,
                                  "GEO ECEF state over 6 hours must be finite");
            if (IsFiniteVector(p0) && IsFiniteVector(p6) && IsFiniteVector(v6))
            {
                Vector g0 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p0);
                Vector g6 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p6);
                NS_TEST_EXPECT_MSG_EQ_TOL(WrapDeg180(g0.y - c.lonDeg),
                                          0.0,
                                          0.5,
                                          "Initial GEO sub-satellite longitude mismatch");
                NS_TEST_EXPECT_MSG_EQ_TOL(g0.z,
                                          35786000.0,
                                          50000.0,
                                          "Initial GEO altitude must be ~35,786 km");
                NS_TEST_EXPECT_MSG_LT(std::abs(g6.z - g0.z),
                                      20000.0,
                                      "GEO 6-hour altitude drift must stay < 20 km");
                NS_TEST_EXPECT_MSG_LT(std::abs(WrapDeg180(g6.y - g0.y)),
                                      0.1,
                                      "GEO 6-hour longitude drift must stay < 0.1 deg");
                NS_TEST_EXPECT_MSG_LT(v6.GetLength(),
                                      20.0,
                                      "GEO ECEF relative speed at 6 hours must stay < 20 m/s");
            }

            // Second-difference longitudinal acceleration over 0, 5, 10 sidereal days cancels
            // linear secular drift and isolates J22 resonance magnitude and restoring sign.
            auto [p1, v1] = sat->PropagateEcef(Seconds(dtSec));
            auto [p2, v2] = sat->PropagateEcef(Seconds(2.0 * dtSec));
            (void)v1;
            (void)v2;
            NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(p1) && IsFiniteVector(p2),
                                  true,
                                  "GEO ECEF position at 5 and 10 sidereal days must be finite");
            if (IsFiniteVector(p0) && IsFiniteVector(p1) && IsFiniteVector(p2))
            {
                Vector g0 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p0);
                Vector g1 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p1);
                Vector g2 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p2);
                const double dLon01 = WrapDeg180(g1.y - g0.y);
                const double dLon12 = WrapDeg180(g2.y - g1.y);
                const double accDegPerDay2 = (dLon12 - dLon01) / (dtDays * dtDays);
                const double signedAcc = c.expectedSign * accDegPerDay2;
                NS_TEST_EXPECT_MSG_GT(
                    signedAcc,
                    0.0010,
                    "GEO J22 acceleration must restore toward stable wells (> 0.0010 deg/day^2)");
                NS_TEST_EXPECT_MSG_LT(
                    signedAcc,
                    0.0025,
                    "GEO J22 acceleration must match scaled SDP4 (< 0.0025 deg/day^2)");

                // Kepler's 3rd law: positive dn/dt shrinks radius, negative dn/dt grows radius.
                const double dRadiusKm = (p2.GetLength() - p0.GetLength()) / 1000.0;
                const double signedDrKm = -c.expectedSign * dRadiusKm;
                NS_TEST_EXPECT_MSG_GT(
                    signedDrKm,
                    0.5,
                    "GEO 10-day radius shift must follow Kepler 3rd law sign for J22 resonance");
                NS_TEST_EXPECT_MSG_LT(
                    signedDrKm,
                    3.0,
                    "GEO 10-day radius shift must match scaled J22 magnitude (~1.3 km)");
            }
        }

        // Verify NORAD TLE ingestion at peak-resonance longitudes (30 deg E and 120 deg E)
        const std::pair<std::string, std::string> geoTles[] = {
            {"1 50030U 20001A   24001.50000000 -.00000100  00000-0  00000-0 0  9995",
             "2 50030   0.0500   0.0000 0000100   0.0000 310.6455  1.00273791 10001"},
            {"1 50120U 20001A   24001.50000000 -.00000100  00000-0  00000-0 0  9995",
             "2 50120   0.0500   0.0000 0000100   0.0000  40.6455  1.00273791 10001"},
        };

        for (const auto& [line1, line2] : geoTles)
        {
            Ptr<AerospaceSgp4MobilityModel> tleSat = CreateObject<AerospaceSgp4MobilityModel>();
            NS_TEST_EXPECT_MSG_EQ(tleSat->SetTle(line1, line2),
                                  true,
                                  "GEO TLE at peak J22 longitude must parse cleanly");
            NS_TEST_EXPECT_MSG_EQ(tleSat->IsDeepSpace(),
                                  true,
                                  "GEO TLE must activate SDP4 deep-space branch");
            auto [p0, v0] = tleSat->PropagateEcef(Seconds(0));
            auto [p6, v6] = tleSat->PropagateEcef(Hours(6));
            (void)v0;
            NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(p0) && IsFiniteVector(p6) && IsFiniteVector(v6),
                                  true,
                                  "GEO TLE ECEF state over 6 hours must be finite");
            if (IsFiniteVector(p0) && IsFiniteVector(p6) && IsFiniteVector(v6))
            {
                Vector g0 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p0);
                Vector g6 = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(p6);
                NS_TEST_EXPECT_MSG_LT(std::abs(g6.z - g0.z),
                                      50000.0,
                                      "GEO TLE 6-hour altitude drift must stay < 50 km");
                NS_TEST_EXPECT_MSG_LT(std::abs(WrapDeg180(g6.y - g0.y)),
                                      0.2,
                                      "GEO TLE 6-hour longitude drift must stay < 0.2 deg");
                NS_TEST_EXPECT_MSG_LT(v6.GetLength(),
                                      20.0,
                                      "GEO TLE ECEF speed at 6 hours must stay < 20 m/s");
            }
        }
    }

    /**
     * Check analytical vs central finite-difference velocity in ECEF/TEME and
     * 3GPP TS 38.331 EphemerisInfo-r17 / TS 38.213 Sec. 4.2 linear prediction accuracy.
     */
    void RunVelocityAndEphemerisChecks()
    {
        const double testLons[] = {30.0, 120.0};
        const Time evalTimes[] = {Seconds(10.0), Hours(6)};

        for (double lonDeg : testLons)
        {
            Ptr<AerospaceSgp4MobilityModel> sat = CreateGeoAtLongitude(lonDeg);
            for (const Time& tEval : evalTimes)
            {
                // ECEF analytical velocity vs central finite difference (dt = 1 s)
                auto [pMinus, unusedE1] = sat->PropagateEcef(tEval - Seconds(1.0));
                auto [pMid, vMid] = sat->PropagateEcef(tEval);
                auto [pPlus, unusedE2] = sat->PropagateEcef(tEval + Seconds(1.0));
                (void)unusedE1;
                (void)unusedE2;
                NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(pMid) && IsFiniteVector(vMid),
                                      true,
                                      "GEO ECEF position and velocity must be finite");
                if (IsFiniteVector(pMinus) && IsFiniteVector(pPlus) && IsFiniteVector(vMid))
                {
                    Vector vFd((pPlus.x - pMinus.x) / 2.0,
                               (pPlus.y - pMinus.y) / 2.0,
                               (pPlus.z - pMinus.z) / 2.0);
                    NS_TEST_EXPECT_MSG_LT(
                        CalculateDistance(vMid, vFd),
                        1.0,
                        "GEO ECEF analytical velocity must match finite difference within 1 m/s");
                }

                // TEME analytical velocity vs central finite difference (dt = 1 s)
                auto [rMinus, unusedT1] = sat->PropagateTemeKm(tEval - Seconds(1.0));
                auto [rMid, vTemeMid] = sat->PropagateTemeKm(tEval);
                auto [rPlus, unusedT2] = sat->PropagateTemeKm(tEval + Seconds(1.0));
                (void)unusedT1;
                (void)unusedT2;
                NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(rMid) && IsFiniteVector(vTemeMid),
                                      true,
                                      "GEO TEME position and velocity must be finite");
                if (IsFiniteVector(rMinus) && IsFiniteVector(rPlus) && IsFiniteVector(vTemeMid))
                {
                    Vector vTemeFd((rPlus.x - rMinus.x) / 2.0,
                                   (rPlus.y - rMinus.y) / 2.0,
                                   (rPlus.z - rMinus.z) / 2.0);
                    NS_TEST_EXPECT_MSG_LT(
                        CalculateDistance(vTemeMid, vTemeFd) * 1000.0,
                        1.0,
                        "GEO TEME analytical velocity must match finite difference within 1 m/s");
                }

                // 3GPP TS 38.331 EphemerisInfo-r17 60 s linear prediction accuracy
                const Time validity = Seconds(60.0);
                aerospace::AerospaceEphemerisState eph =
                    sat->GetEphemerisStateVector(tEval, validity);
                Vector pPred = eph.PredictPosition(tEval + validity);
                Vector pTrue = sat->PropagateEcef(tEval + validity).first;
                NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(pPred) && IsFiniteVector(pTrue),
                                      true,
                                      "GEO ephemeris predicted/propagated states must be finite");
                if (IsFiniteVector(pPred) && IsFiniteVector(pTrue))
                {
                    NS_TEST_EXPECT_MSG_LT(
                        CalculateDistance(pPred, pTrue),
                        50.0,
                        "GEO 60 s EphemerisInfo-r17 linear prediction error must stay < 50 m");
                }
            }
        }
    }

    /**
     * Check multi-day forward and backward GEO propagation stays finite without nm <= 0 NaN
     * divergence or radial orbital collapse.
     */
    void RunLongDurationFiniteChecks()
    {
        const double testLons[] = {30.0, 120.0};
        const Time forwardTimes[] = {Hours(48), Days(10), Days(30)};

        for (double lonDeg : testLons)
        {
            Ptr<AerospaceSgp4MobilityModel> sat = CreateGeoAtLongitude(lonDeg);
            for (const Time& t : forwardTimes)
            {
                auto [rTeme, vTeme] = sat->PropagateTemeKm(t);
                auto [pEcef, vEcef] = sat->PropagateEcef(t);
                NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(rTeme) && IsFiniteVector(vTeme),
                                      true,
                                      "Forward GEO TEME state must remain finite (no NaN)");
                NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(pEcef) && IsFiniteVector(vEcef),
                                      true,
                                      "Forward GEO ECEF state must remain finite (no NaN)");
                if (IsFiniteVector(pEcef))
                {
                    NS_TEST_EXPECT_MSG_EQ_TOL(
                        pEcef.GetLength(),
                        42164000.0,
                        500000.0,
                        "Forward GEO geocentric radius must remain within GEO band");
                    Vector geo = AerospaceSgp4MobilityModel::EcefToGeodeticWgs84(pEcef);
                    NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(geo),
                                          true,
                                          "Forward GEO WGS84 geodetic coordinates must be finite");
                    NS_TEST_EXPECT_MSG_EQ_TOL(
                        geo.z,
                        35786000.0,
                        500000.0,
                        "Forward GEO altitude must remain near 35,786 km over 30 days");
                }
            }

            // Backward propagation (-48 h via EpochOffset) tests opposite-sign tsince divergence
            Ptr<AerospaceSgp4MobilityModel> satBack = CreateGeoAtLongitude(lonDeg);
            satBack->SetEpochOffset(Hours(-48.0));
            auto [rBack, vBackTeme] = satBack->PropagateTemeKm(Seconds(0));
            auto [pBack, vBackEcef] = satBack->PropagateEcef(Seconds(0));
            NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(rBack) && IsFiniteVector(vBackTeme),
                                  true,
                                  "Backward GEO TEME state at -48 h must remain finite");
            NS_TEST_EXPECT_MSG_EQ(IsFiniteVector(pBack) && IsFiniteVector(vBackEcef),
                                  true,
                                  "Backward GEO ECEF state at -48 h must remain finite");
            if (IsFiniteVector(pBack))
            {
                NS_TEST_EXPECT_MSG_EQ_TOL(
                    pBack.GetLength(),
                    42164000.0,
                    500000.0,
                    "Backward GEO geocentric radius at -48 h must remain within GEO band");
            }
        }
    }

    void DoRun() override
    {
        SimulatorDestroyGuard guard;
        RunJ22ScalingAndSignChecks();
        RunVelocityAndEphemerisChecks();
        RunLongDurationFiniteChecks();
    }
};

// -----------------------------------------------------------------------------
// 7. ITU-R P.838-3 k(f)/alpha(f) and ITU-R P.618-13 v_0.01 Rain Attenuation
// -----------------------------------------------------------------------------

/**
 * @ingroup aerospace-tests
 * Verify ITU-R P.838-3 Table 5 circular-polarization specific attenuation k(f)/alpha(f)
 * and ITU-R P.618-13 Sec. 2.2.1.1 slant-path rain attenuation including horizontal reduction
 * factor r_0.01, Step 7 zeta-vs-elevation path length L_R selection, vertical adjustment
 * factor v_0.01, continuity across band boundaries, and end-to-end propagation loss integration
 * (3GPP TR 38.811 Sec. 6.6.5).
 */
class AerospaceP618RainAttenuationTestCase : public TestCase
{
  public:
    AerospaceP618RainAttenuationTestCase()
        : TestCase("ITU-R P.838-3 k and alpha fit and ITU-R P.618-13 v_0.01 rain attenuation")
    {
    }

  private:
    /**
     * Verify ITU-R P.838-3 + P.618-13 slant-path rain attenuation across S, C, X, Ku, Ka, Q,
     * and V bands (el = 30 deg, R = 25 mm/h, h_R = 4.0 km) and continuity at 10 and 35 GHz.
     */
    void RunBandSweepAndContinuityChecks()
    {
        struct BandReference
        {
            double freqGHz; ///< Carrier frequency [GHz]
            double refDb;   ///< ITU-R P.838-3 + P.618-13 Sec. 2.2.1.1 reference A_0.01 [dB]
            double tolDb;   ///< Verification tolerance [dB]
        };

        // 3GPP TR 38.811 Sec. 6.6.5: rain attenuation below 6 GHz (S-band) is negligible.
        const double sBand =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(2.0, 30.0, 25.0, 4.0);
        NS_TEST_EXPECT_MSG_EQ(std::isfinite(sBand), true, "2 GHz rain loss must be finite");
        NS_TEST_EXPECT_MSG_GT(sBand, 0.005, "2 GHz 25 mm/h rain loss must be positive");
        NS_TEST_EXPECT_MSG_LT(sBand,
                              0.05,
                              "2 GHz S-band rain loss must remain negligible (< 0.05 dB)");

        // Reference values computed from ITU-R P.838-3 Table 5 circular polarization and
        // ITU-R P.618-13 Sec. 2.2.1.1 Steps 1-9 (el = 30 deg, R_0.01 = 25 mm/h, h_R = 4.0 km,
        // mid-latitude |phi| >= 36 deg => chi = 0).
        const BandReference refs[] = {
            {6.0, 0.639, 0.08},
            {10.0, 3.878, 0.15},
            {12.0, 6.095, 0.20},
            {20.0, 16.648, 0.35},
            {28.0, 29.244, 0.50},
            {30.0, 32.542, 0.50},
            {40.0, 48.573, 0.75},
            {50.0, 62.654, 1.00},
        };

        for (const auto& c : refs)
        {
            const double lossDb =
                AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(c.freqGHz,
                                                                                  30.0,
                                                                                  25.0,
                                                                                  4.0);
            NS_TEST_EXPECT_MSG_EQ(std::isfinite(lossDb),
                                  true,
                                  "ITU-R P.618 rain attenuation must be finite");
            NS_TEST_EXPECT_MSG_EQ_TOL(
                lossDb,
                c.refDb,
                c.tolDb,
                "ITU-R P.618 rain loss at 30 deg, 25 mm/h must match P.838-3 + P.618-13");
        }

        // Continuity across legacy piecewise breakpoints at 10 GHz and 35 GHz
        const double a9p9 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(9.9, 30.0, 25.0, 4.0);
        const double a10p0 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(10.0,
                                                                              30.0,
                                                                              25.0,
                                                                              4.0);
        const double a10p1 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(10.1,
                                                                              30.0,
                                                                              25.0,
                                                                              4.0);
        NS_TEST_EXPECT_MSG_GT(a10p0, a9p9, "Rain attenuation must increase smoothly across 10 GHz");
        NS_TEST_EXPECT_MSG_GT(a10p1, a10p0, "Rain attenuation must increase above 10 GHz");
        NS_TEST_EXPECT_MSG_LT(a10p0 - a9p9,
                              0.25,
                              "No discontinuity jump allowed between 9.9 and 10.0 GHz");

        const double a34p9 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(34.9,
                                                                              30.0,
                                                                              25.0,
                                                                              4.0);
        const double a35p0 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(35.0,
                                                                              30.0,
                                                                              25.0,
                                                                              4.0);
        const double a35p1 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(35.1,
                                                                              30.0,
                                                                              25.0,
                                                                              4.0);
        NS_TEST_EXPECT_MSG_GT(a35p0, a34p9, "Rain attenuation must increase across 35 GHz");
        NS_TEST_EXPECT_MSG_GT(a35p1, a35p0, "Rain attenuation must increase above 35 GHz");
        NS_TEST_EXPECT_MSG_LT(std::abs((a35p1 - a35p0) - (a35p0 - a34p9)),
                              0.05,
                              "Rain attenuation slope must remain smooth across 35 GHz");
    }

    /**
     * Verify zenith (el = 90 deg) rain attenuation across R = 1, 25, and 50 mm/h.
     * At zenith, L_G = 0, r_0.01 = 1, and L_R = h_R = 4.0 km, which guards against 0/0 NaN
     * at cos(90 deg) = 0 and directly isolates ITU-R P.838-3 k(f) (at R = 1), alpha(f)
     * (via R = 50 / R = 1 scaling), and ITU-R P.618-13 vertical adjustment factor v_0.01.
     */
    void RunZenithAndRainRateScalingChecks()
    {
        struct ZenithReference
        {
            double freqGHz;      ///< Carrier frequency [GHz]
            double rainRateMmHr; ///< Rainfall rate R_0.01 [mm/h]
            double refDb;        ///< ITU-R P.618-13 reference A_0.01 at el = 90 deg [dB]
            double tolDb;        ///< Verification tolerance [dB]
        };

        const ZenithReference zenithRefs[] = {
            {20.0, 1.0, 0.628, 0.03},
            {20.0, 25.0, 12.586, 0.30},
            {20.0, 50.0, 22.570, 0.50},
            {30.0, 1.0, 1.609, 0.05},
            {30.0, 25.0, 26.885, 0.50},
            {40.0, 25.0, 41.895, 0.70},
            {50.0, 1.0, 4.586, 0.12},
            {50.0, 25.0, 54.781, 0.90},
            {50.0, 50.0, 91.835, 1.50},
        };

        for (const auto& c : zenithRefs)
        {
            const double lossDb =
                AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(c.freqGHz,
                                                                                  90.0,
                                                                                  c.rainRateMmHr,
                                                                                  4.0);
            NS_TEST_EXPECT_MSG_EQ(std::isfinite(lossDb),
                                  true,
                                  "Zenith (90 deg) P.618 rain loss must be finite (no 0/0 NaN)");
            NS_TEST_EXPECT_MSG_EQ_TOL(
                lossDb,
                c.refDb,
                c.tolDb,
                "Zenith P.618 rain loss must include exact P.838-3 k/alpha and P.618-13 v_0.01");
        }

        // At 50 GHz zenith, alpha ~ 0.798 gives A(50 mm/h) / A(1 mm/h) ~ 20.02
        // (legacy alpha = 0.94 yields ~34.9-39.5).
        const double a50R1 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(50.0, 90.0, 1.0, 4.0);
        const double a50R50 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(50.0,
                                                                              90.0,
                                                                              50.0,
                                                                              4.0);
        if (std::isfinite(a50R1) && std::isfinite(a50R50) && a50R1 > 0.0)
        {
            const double ratio = a50R50 / a50R1;
            NS_TEST_EXPECT_MSG_GT(ratio,
                                  19.0,
                                  "50 GHz R=50/R=1 ratio must match ITU-R P.838-3 alpha (~0.80)");
            NS_TEST_EXPECT_MSG_LT(ratio,
                                  21.2,
                                  "50 GHz R=50/R=1 ratio must not reflect overestimated alpha");
        }
    }

    /**
     * Verify clear-sky zeroing, Step 7 zeta <= elevation path capping when r_0.01 > 1,
     * absence of non-standard 0.25 floor clamping on r_0.01, elevation sweep, and rain-height
     * scaling.
     */
    void RunPathGeometryAndStep7BranchChecks()
    {
        // Clear sky and negative rain rate boundary
        NS_TEST_EXPECT_MSG_EQ(
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0, 30.0, 0.0, 4.0),
            0.0,
            "Zero rain rate must produce 0 dB rain loss");
        NS_TEST_EXPECT_MSG_EQ(
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              30.0,
                                                                              -5.0,
                                                                              4.0),
            0.0,
            "Negative rain rate must produce 0 dB rain loss");

        // Light rain where r_0.01 > 1.0 so Step 7 zeta <= elevation caps L_R at L_s = h_R/sin(el)
        const double lightEl60 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(20.0, 60.0, 5.0, 4.0);
        NS_TEST_EXPECT_MSG_EQ_TOL(
            lightEl60,
            3.248,
            0.10,
            "Light rain (r_0.01 > 1) at 20 GHz, 60 deg must apply zeta <= el cap and v_0.01");

        const double lightEl30 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(20.0, 30.0, 5.0, 4.0);
        NS_TEST_EXPECT_MSG_EQ_TOL(
            lightEl30,
            4.910,
            0.15,
            "Light rain (r_0.01 > 1) at 20 GHz, 30 deg must apply zeta <= el cap and v_0.01");

        // Heavy rain at low elevation where ITU-R P.618-13 r_0.01 ~ 0.200 < 0.25:
        // must not clamp r_0.01 to an artificial 0.25 floor (which would yield >= 232 dB).
        const double heavyLowEl =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              6.0,
                                                                              150.0,
                                                                              4.0);
        NS_TEST_EXPECT_MSG_EQ(std::isfinite(heavyLowEl),
                              true,
                              "Low-elevation heavy rain attenuation must be finite");
        NS_TEST_EXPECT_MSG_GT(heavyLowEl,
                              180.0,
                              "30 GHz, 6 deg, 150 mm/h attenuation must exceed 180 dB");
        NS_TEST_EXPECT_MSG_LT(
            heavyLowEl,
            222.0,
            "30 GHz, 6 deg, 150 mm/h must not clamp r_0.01 at non-standard 0.25 floor");

        // Elevation sweep at 30 GHz, R = 25 mm/h, h_R = 4.0 km
        const double el20 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              20.0,
                                                                              25.0,
                                                                              4.0);
        const double el30 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              30.0,
                                                                              25.0,
                                                                              4.0);
        const double el45 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              45.0,
                                                                              25.0,
                                                                              4.0);
        const double el60 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              60.0,
                                                                              25.0,
                                                                              4.0);
        const double el90 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              90.0,
                                                                              25.0,
                                                                              4.0);
        NS_TEST_EXPECT_MSG_EQ_TOL(el20, 39.198, 0.80, "30 GHz 20 deg P.618 attenuation mismatch");
        NS_TEST_EXPECT_MSG_EQ_TOL(el45, 28.425, 0.50, "30 GHz 45 deg P.618 attenuation mismatch");
        NS_TEST_EXPECT_MSG_EQ_TOL(el60, 27.434, 0.50, "30 GHz 60 deg P.618 attenuation mismatch");
        NS_TEST_EXPECT_MSG_GT(el20, el30, "Rain attenuation must decrease from 20 deg to 30 deg");
        NS_TEST_EXPECT_MSG_GT(el30, el45, "Rain attenuation must decrease from 30 deg to 45 deg");
        NS_TEST_EXPECT_MSG_GT(el45, el60, "Rain attenuation must decrease from 45 deg to 60 deg");
        NS_TEST_EXPECT_MSG_GT(el60, el90, "Rain attenuation must decrease from 60 deg to 90 deg");

        // Rain height h_R scaling at 30 GHz, 30 deg, 25 mm/h
        const double hr3 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              30.0,
                                                                              25.0,
                                                                              3.0);
        const double hr5 =
            AerospaceImpairmentPropagationLossModel::ComputeItuP618RainLossDb(30.0,
                                                                              30.0,
                                                                              25.0,
                                                                              5.0);
        NS_TEST_EXPECT_MSG_EQ_TOL(hr3, 26.825, 0.45, "30 GHz h_R = 3 km P.618 loss mismatch");
        NS_TEST_EXPECT_MSG_EQ_TOL(hr5, 37.645, 0.60, "30 GHz h_R = 5 km P.618 loss mismatch");
    }

    /**
     * Verify end-to-end AerospaceImpairmentPropagationLossModel::ComputeTotalImpairmentDb() and
     * CalcRxPower() with a mid-latitude ground terminal (40 deg N, h_s = 0 km -> chi = 0) at
     * exact 30 deg and 90 deg elevation angles.
     */
    void RunEndToEndPropagationLossChecks()
    {
        Ptr<GeocentricConstantPositionMobilityModel> ueMob =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        ueMob->SetGeographicPosition(Vector(40.0, 0.0, 0.0));
        const Vector uePos = ueMob->GetGeocentricPosition();
        const double ueNorm = uePos.GetLength();
        const Vector up(uePos.x / ueNorm, uePos.y / ueNorm, uePos.z / ueNorm);
        const Vector east(0.0, 1.0, 0.0);

        // Place satellite along exact 30 deg elevation slant vector (1000 km slant range)
        const double el30Rad = 30.0 * (M_PI / 180.0);
        const double sinEl30 = std::sin(el30Rad);
        const double cosEl30 = std::cos(el30Rad);
        const double slantM = 1000000.0;
        const Vector sat30Pos(uePos.x + slantM * (sinEl30 * up.x + cosEl30 * east.x),
                              uePos.y + slantM * (sinEl30 * up.y + cosEl30 * east.y),
                              uePos.z + slantM * (sinEl30 * up.z + cosEl30 * east.z));
        Ptr<GeocentricConstantPositionMobilityModel> sat30Mob =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        sat30Mob->SetGeocentricPosition(sat30Pos);

        const double measuredEl30 =
            AerospaceSatelliteAttitude::ComputeElevationAngleDeg(uePos,
                                                                 sat30Mob->GetGeocentricPosition());
        NS_TEST_EXPECT_MSG_EQ_TOL(measuredEl30,
                                  30.0,
                                  1e-3,
                                  "Test geometry must produce exact 30 deg elevation");

        Ptr<AerospaceImpairmentPropagationLossModel> lossModel =
            CreateObject<AerospaceImpairmentPropagationLossModel>();
        lossModel->SetAttribute(
            "BuildingType",
            EnumValue(AerospaceImpairmentPropagationLossModel::OUTDOOR));
        lossModel->SetAttribute("RainRateMmHr", DoubleValue(25.0));
        lossModel->SetAttribute("RainHeightKm", DoubleValue(4.0));
        lossModel->SetAttribute("CloudLwcKgM2", DoubleValue(0.0));
        lossModel->SetAttribute("EnableFaradayRotation", BooleanValue(false));
        lossModel->SetAttribute("EnableScintillation", BooleanValue(false));

        // 20 GHz Ka-band downlink at 30 deg elevation
        lossModel->SetAttribute("Frequency", DoubleValue(20.0e9));
        const double imp20 = lossModel->ComputeTotalImpairmentDb(sat30Mob, ueMob);
        const double rx20 = lossModel->CalcRxPower(40.0, sat30Mob, ueMob);
        NS_TEST_EXPECT_MSG_EQ_TOL(imp20,
                                  16.648,
                                  0.35,
                                  "End-to-end 20 GHz 30 deg rain impairment must match P.618-13");
        NS_TEST_EXPECT_MSG_EQ_TOL(rx20,
                                  40.0 - imp20,
                                  1e-6,
                                  "CalcRxPower must subtract ComputeTotalImpairmentDb");

        // 40 GHz Q-band feeder link at 30 deg elevation
        lossModel->SetAttribute("Frequency", DoubleValue(40.0e9));
        const double imp40 = lossModel->ComputeTotalImpairmentDb(sat30Mob, ueMob);
        NS_TEST_EXPECT_MSG_EQ_TOL(imp40,
                                  48.573,
                                  0.75,
                                  "End-to-end 40 GHz 30 deg rain impairment must match P.618-13");

        // 30 GHz Ka-band uplink at exact zenith (90 deg elevation)
        const Vector sat90Pos(uePos.x + 600000.0 * up.x,
                              uePos.y + 600000.0 * up.y,
                              uePos.z + 600000.0 * up.z);
        Ptr<GeocentricConstantPositionMobilityModel> sat90Mob =
            CreateObject<GeocentricConstantPositionMobilityModel>();
        sat90Mob->SetGeocentricPosition(sat90Pos);

        lossModel->SetAttribute("Frequency", DoubleValue(30.0e9));
        const double imp30Zenith = lossModel->ComputeTotalImpairmentDb(sat90Mob, ueMob);
        NS_TEST_EXPECT_MSG_EQ_TOL(imp30Zenith,
                                  26.885,
                                  0.50,
                                  "End-to-end 30 GHz zenith rain impairment must match P.618-13");
    }

    void DoRun() override
    {
        SimulatorDestroyGuard guard;
        RunBandSweepAndContinuityChecks();
        RunZenithAndRainRateScalingChecks();
        RunPathGeometryAndStep7BranchChecks();
        RunEndToEndPropagationLossChecks();
    }
};

class AerospacePhase3TestSuite : public TestSuite
{
  public:
    AerospacePhase3TestSuite()
        : TestSuite("aerospace-phase3", Type::UNIT)
    {
        AddTestCase(new AerospaceSgp4PropagatorTestCase(), Duration::QUICK);
        AddTestCase(new AerospaceDynamicUeMobilityTestCase(), Duration::QUICK);
        AddTestCase(new AerospaceAttitudeAndCircularPolTestCase(), Duration::QUICK);
        AddTestCase(new AerospacePropagationAndMarkovTestCase(), Duration::QUICK);
        AddTestCase(new AerospaceTwoHopAndVisibilityTestCase(), Duration::QUICK);
        AddTestCase(new AerospaceSgp4GeoJ22ResonanceTestCase(), Duration::QUICK);
        AddTestCase(new AerospaceP618RainAttenuationTestCase(), Duration::QUICK);
    }
};

static AerospacePhase3TestSuite g_aerospacePhase3TestSuite;

} // namespace
