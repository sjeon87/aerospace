// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-common.h"

#include "ns3/geocentric-constant-position-mobility-model.h"

namespace ns3
{

namespace aerospace
{

Vector
AerospaceEphemerisState::PredictPosition(Time now) const
{
    const double dt = (now - epochTime).GetSeconds();
    return Vector(positionEcef.x + velocityEcef.x * dt,
                  positionEcef.y + velocityEcef.y * dt,
                  positionEcef.z + velocityEcef.z * dt);
}

std::string
ToString(AerospaceOrbitType type)
{
    switch (type)
    {
    case AerospaceOrbitType::LEO:
        return "LEO";
    case AerospaceOrbitType::MEO:
        return "MEO";
    case AerospaceOrbitType::GEO:
        return "GEO";
    case AerospaceOrbitType::HEO:
        return "HEO";
    case AerospaceOrbitType::HAPS:
        return "HAPS";
    }
    return "UNKNOWN";
}

std::ostream&
operator<<(std::ostream& os, AerospaceOrbitType type)
{
    return os << ToString(type);
}

Vector
GetEcefPosition(Ptr<const MobilityModel> mob)
{
    if (!mob)
    {
        return Vector(0.0, 0.0, 0.0);
    }
    if (auto geo = DynamicCast<const GeocentricConstantPositionMobilityModel>(mob))
    {
        return geo->GetGeocentricPosition();
    }
    return mob->GetPosition();
}

} // namespace aerospace

} // namespace ns3
