// SPDX-License-Identifier: GPL-2.0-only

#include "ntn-common.h"

#include "ns3/geocentric-constant-position-mobility-model.h"

#include <algorithm>

namespace ns3
{

namespace ntn
{

Vector
NtnEphemerisState::PredictPosition(Time now) const
{
    const double dt = (now - epochTime).GetSeconds();
    return Vector(positionEcef.x + velocityEcef.x * dt,
                  positionEcef.y + velocityEcef.y * dt,
                  positionEcef.z + velocityEcef.z * dt);
}

double
NtnTaCommonInfo::Evaluate(Time now) const
{
    const double dt = (now - epochTime).GetSeconds();
    const double ta =
        taCommonSec + taCommonDriftSecPerSec * dt + 0.5 * taCommonDriftVariant * dt * dt;
    return std::max(0.0, ta);
}

std::string
ToString(NtnOrbitType type)
{
    switch (type)
    {
    case NtnOrbitType::LEO:
        return "LEO";
    case NtnOrbitType::MEO:
        return "MEO";
    case NtnOrbitType::GEO:
        return "GEO";
    case NtnOrbitType::HEO:
        return "HEO";
    case NtnOrbitType::HAPS:
        return "HAPS";
    }
    return "UNKNOWN";
}

std::string
ToString(NtnPayloadType type)
{
    switch (type)
    {
    case NtnPayloadType::TRANSPARENT:
        return "TRANSPARENT";
    case NtnPayloadType::REGENERATIVE_FULL_GNB:
        return "REGENERATIVE_FULL_GNB";
    case NtnPayloadType::REGENERATIVE_DU:
        return "REGENERATIVE_DU";
    }
    return "UNKNOWN";
}

std::string
ToString(NtnTerminalType type)
{
    switch (type)
    {
    case NtnTerminalType::HANDHELD:
        return "HANDHELD";
    case NtnTerminalType::VSAT:
        return "VSAT";
    case NtnTerminalType::BACKHAUL:
        return "BACKHAUL";
    }
    return "UNKNOWN";
}

std::string
ToString(NtnCellType type)
{
    switch (type)
    {
    case NtnCellType::EARTH_FIXED:
        return "EARTH_FIXED";
    case NtnCellType::EARTH_MOVING:
        return "EARTH_MOVING";
    }
    return "UNKNOWN";
}

std::ostream&
operator<<(std::ostream& os, NtnOrbitType type)
{
    return os << ToString(type);
}

std::ostream&
operator<<(std::ostream& os, NtnPayloadType type)
{
    return os << ToString(type);
}

std::ostream&
operator<<(std::ostream& os, NtnTerminalType type)
{
    return os << ToString(type);
}

std::ostream&
operator<<(std::ostream& os, NtnCellType type)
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

} // namespace ntn

} // namespace ns3
