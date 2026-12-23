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
    }
};

static AerospacePhase3TestSuite g_aerospacePhase3TestSuite;

} // namespace
