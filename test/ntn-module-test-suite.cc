// SPDX-License-Identifier: GPL-2.0-only

#include "ns3/ntn-common.h"
#include "ns3/test.h"

namespace ns3
{

namespace
{

class NtnCommonBasicTestCase : public TestCase
{
  public:
    NtnCommonBasicTestCase()
        : TestCase("Verify NTN common ephemeris and TA common helpers")
    {
    }

  private:
    void DoRun() override
    {
        ntn::NtnEphemerisState eph;
        eph.positionEcef = Vector(7000e3, 0.0, 0.0);
        eph.velocityEcef = Vector(0.0, 7500.0, 0.0);
        eph.epochTime = Seconds(1.0);
        Vector p = eph.PredictPosition(Seconds(3.0));
        NS_TEST_ASSERT_MSG_EQ_TOL(p.x, 7000e3, 1e-6, "X mismatch");
        NS_TEST_ASSERT_MSG_EQ_TOL(p.y, 15000.0, 1e-6, "Y mismatch");

        ntn::NtnTaCommonInfo ta;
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

class NtnModuleTestSuite : public TestSuite
{
  public:
    NtnModuleTestSuite()
        : TestSuite("ntn-module", Type::UNIT)
    {
        AddTestCase(new NtnCommonBasicTestCase(), Duration::QUICK);
    }
};

static NtnModuleTestSuite g_ntnModuleTestSuite;

} // namespace

} // namespace ns3
