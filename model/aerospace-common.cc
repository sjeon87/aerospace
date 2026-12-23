// SPDX-License-Identifier: GPL-2.0-only

#include "aerospace-common.h"

#include "ns3/geocentric-constant-position-mobility-model.h"

#include <algorithm>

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

double
AerospaceTaCommonInfo::Evaluate(Time now) const
{
    const double dt = (now - epochTime).GetSeconds();
    const double ta =
        taCommonSec + taCommonDriftSecPerSec * dt + 0.5 * taCommonDriftVariant * dt * dt;
    return std::max(0.0, ta);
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

std::string
ToString(AerospacePayloadType type)
{
    switch (type)
    {
    case AerospacePayloadType::TRANSPARENT:
        return "TRANSPARENT";
    case AerospacePayloadType::REGENERATIVE_FULL_GNB:
        return "REGENERATIVE_FULL_GNB";
    case AerospacePayloadType::REGENERATIVE_DU:
        return "REGENERATIVE_DU";
    }
    return "UNKNOWN";
}

std::string
ToString(AerospaceTerminalType type)
{
    switch (type)
    {
    case AerospaceTerminalType::HANDHELD:
        return "HANDHELD";
    case AerospaceTerminalType::VSAT:
        return "VSAT";
    case AerospaceTerminalType::BACKHAUL:
        return "BACKHAUL";
    }
    return "UNKNOWN";
}

std::string
ToString(AerospaceCellType type)
{
    switch (type)
    {
    case AerospaceCellType::EARTH_FIXED:
        return "EARTH_FIXED";
    case AerospaceCellType::EARTH_MOVING:
        return "EARTH_MOVING";
    }
    return "UNKNOWN";
}

std::ostream&
operator<<(std::ostream& os, AerospaceOrbitType type)
{
    return os << ToString(type);
}

std::ostream&
operator<<(std::ostream& os, AerospacePayloadType type)
{
    return os << ToString(type);
}

std::ostream&
operator<<(std::ostream& os, AerospaceTerminalType type)
{
    return os << ToString(type);
}

std::ostream&
operator<<(std::ostream& os, AerospaceCellType type)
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
