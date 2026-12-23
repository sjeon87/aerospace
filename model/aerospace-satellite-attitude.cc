// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-satellite-attitude.h"

#include "aerospace-common.h"

#include "ns3/circular-aperture-antenna-model.h"
#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/uinteger.h"

#include <algorithm>
#include <cmath>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("AerospaceSatelliteAttitude");

namespace
{
Vector
Normalize(const Vector& v)
{
    const double n = v.GetLength();
    if (n < 1e-12)
    {
        return Vector(1.0, 0.0, 0.0);
    }
    return Vector(v.x / n, v.y / n, v.z / n);
}

Vector
Cross(const Vector& a, const Vector& b)
{
    return Vector(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}

double
Dot(const Vector& a, const Vector& b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
} // namespace

AerospaceSatelliteAttitude::LvlhFrame
AerospaceSatelliteAttitude::ComputeLvlhFrame(const Vector& satPosEcef, const Vector& satVelEcef)
{
    LvlhFrame f;
    f.nadir = Normalize(Vector(-satPosEcef.x, -satPosEcef.y, -satPosEcef.z));

    // Project velocity orthogonal to nadir; fall back to East/North if velocity is ~0 (GEO)
    Vector vRef = satVelEcef;
    if (vRef.GetLength() < 1e-3)
    {
        vRef = Cross(Vector(0.0, 0.0, 1.0), satPosEcef);
        if (vRef.GetLength() < 1e-3)
        {
            vRef = Vector(1.0, 0.0, 0.0);
        }
    }
    const double proj = Dot(vRef, f.nadir);
    Vector vTang(vRef.x - proj * f.nadir.x, vRef.y - proj * f.nadir.y, vRef.z - proj * f.nadir.z);
    f.alongTrack = Normalize(vTang);
    f.crossTrack = Normalize(Cross(f.nadir, f.alongTrack));
    return f;
}

std::pair<double, double>
AerospaceSatelliteAttitude::ComputeGcsPointingAngles(const Vector& originEcef, const Vector& targetEcef)
{
    // In UniformPlanarArray (3GPP TR 38.901 Eq. 7.1-4), LCS boresight x'=(1,0,0) maps to GCS:
    //   dir = (cos(alpha)*cos(beta), sin(alpha)*cos(beta), -sin(beta))
    // Solving for bearing alpha and downtilt beta:
    const Vector d = Normalize(Vector(targetEcef.x - originEcef.x,
                                      targetEcef.y - originEcef.y,
                                      targetEcef.z - originEcef.z));
    const double alpha = std::atan2(d.y, d.x);
    const double beta = -std::asin(std::clamp(d.z, -1.0, 1.0));
    return {alpha, beta};
}

void
AerospaceSatelliteAttitude::SteerArrayToward(Ptr<UniformPlanarArray> upa,
                                       const Vector& originEcef,
                                       const Vector& targetEcef)
{
    if (!upa)
    {
        return;
    }
    auto [alpha, beta] = ComputeGcsPointingAngles(originEcef, targetEcef);
    upa->SetAlpha(alpha);
    upa->SetBeta(beta);
}

double
AerospaceSatelliteAttitude::ComputeOffBoresightAngleRad(const Vector& originEcef,
                                                  const Vector& beamUnitDirEcef,
                                                  const Vector& targetEcef)
{
    const Vector toTarget = Normalize(Vector(targetEcef.x - originEcef.x,
                                             targetEcef.y - originEcef.y,
                                             targetEcef.z - originEcef.z));
    const Vector bUnit = Normalize(beamUnitDirEcef);
    return std::acos(std::clamp(Dot(toTarget, bUnit), -1.0, 1.0));
}

double
AerospaceSatelliteAttitude::ComputeElevationAngleDeg(const Vector& terminalEcef, const Vector& satEcef)
{
    const Vector up = Normalize(terminalEcef);
    const Vector los = Normalize(Vector(satEcef.x - terminalEcef.x,
                                        satEcef.y - terminalEcef.y,
                                        satEcef.z - terminalEcef.z));
    const double sinEl = std::clamp(Dot(up, los), -1.0, 1.0);
    return std::asin(sinEl) * (180.0 / M_PI);
}

std::vector<AerospaceSatelliteAttitude::UvBeamSpec>
AerospaceSatelliteAttitude::GenerateUvHexGrid(uint32_t numTiers,
                                        double beamSpacingUv,
                                        uint8_t freqReuseFactor)
{
    // Hexagonal axial lattice (q, r) in UV space:
    //   u = d * (q + 0.5 * r)
    //   v = d * (sqrt(3)/2 * r)
    std::vector<UvBeamSpec> beams;
    const int maxRing = static_cast<int>(numTiers);
    const double sqrt3Half = 0.5 * std::sqrt(3.0);
    uint32_t nextId = 0;

    for (int ring = 0; ring <= maxRing; ++ring)
    {
        for (int q = -ring; q <= ring; ++q)
        {
            for (int r = -ring; r <= ring; ++r)
            {
                const int s = -q - r;
                const int hexDist = std::max({std::abs(q), std::abs(r), std::abs(s)});
                if (hexDist != ring)
                {
                    continue;
                }
                const double u = beamSpacingUv * (static_cast<double>(q) + 0.5 * r);
                const double v = beamSpacingUv * (sqrt3Half * r);
                const double rho = std::hypot(u, v);
                if (rho >= 0.999)
                {
                    continue; // Beyond Earth horizon
                }
                UvBeamSpec spec;
                spec.beamId = nextId++;
                spec.tier = static_cast<uint32_t>(ring);
                spec.u = u;
                spec.v = v;
                spec.offNadirRad = std::asin(rho);
                if (freqReuseFactor == 3)
                {
                    int c = (q - r) % 3;
                    spec.freqReuseColor = static_cast<uint8_t>(c < 0 ? c + 3 : c);
                }
                else if (freqReuseFactor == 4)
                {
                    spec.freqReuseColor = static_cast<uint8_t>(((q & 1) << 1) | (r & 1));
                }
                else
                {
                    spec.freqReuseColor = 0;
                }
                beams.push_back(spec);
            }
        }
    }
    return beams;
}

Vector
AerospaceSatelliteAttitude::UvToEcefDirection(const LvlhFrame& lvlh, double u, double v)
{
    const double w = std::sqrt(std::max(0.0, 1.0 - u * u - v * v));
    return Normalize(Vector(u * lvlh.alongTrack.x + v * lvlh.crossTrack.x + w * lvlh.nadir.x,
                            u * lvlh.alongTrack.y + v * lvlh.crossTrack.y + w * lvlh.nadir.y,
                            u * lvlh.alongTrack.z + v * lvlh.crossTrack.z + w * lvlh.nadir.z));
}

Vector
AerospaceSatelliteAttitude::IntersectBeamWithEarth(const Vector& satPosEcef, const Vector& beamDirEcef)
{
    const Vector d = Normalize(beamDirEcef);
    const double R = aerospace::WGS84_A_M;
    const double b = Dot(satPosEcef, d);
    const double c = Dot(satPosEcef, satPosEcef) - R * R;
    const double disc = b * b - c;
    if (disc < 0.0)
    {
        // Ray misses Earth; return sub-satellite nadir surface point
        const Vector satUnit = Normalize(satPosEcef);
        return Vector(satUnit.x * R, satUnit.y * R, satUnit.z * R);
    }
    const double t = -b - std::sqrt(disc);
    if (t <= 0.0)
    {
        const Vector satUnit = Normalize(satPosEcef);
        return Vector(satUnit.x * R, satUnit.y * R, satUnit.z * R);
    }
    return Vector(satPosEcef.x + t * d.x, satPosEcef.y + t * d.y, satPosEcef.z + t * d.z);
}

Ptr<UniformPlanarArray>
AerospaceSatelliteAttitude::CreateCircularApertureUpa(double freqHz,
                                                double apertureRadiusM,
                                                double maxGainDb,
                                                double minGainDb,
                                                UniformPlanarArray::PolarizationMode polMode)
{
    Ptr<CircularApertureAntennaModel> elem = CreateObject<CircularApertureAntennaModel>();
    elem->SetOperatingFrequency(freqHz);
    elem->SetApertureRadius(apertureRadiusM);
    elem->SetMaxGain(maxGainDb);
    elem->SetMinGain(minGainDb);

    Ptr<UniformPlanarArray> upa = CreateObject<UniformPlanarArray>();
    upa->SetNumRows(1);
    upa->SetNumColumns(1);
    upa->SetAntennaElement(elem);
    upa->SetPolarizationMode(polMode);
    return upa;
}

} // namespace ns3
