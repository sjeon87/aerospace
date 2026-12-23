# ns-3 Aerospace Module (`contrib/aerospace`)

Standalone ns-3 module providing radio-technology-agnostic Non-Terrestrial Network (NTN) building blocks for LEO, MEO, GEO, and HEO satellite constellations:

- Self-contained C++17 SGP4/SDP4 orbital propagator & NORAD TLE parser
- Dynamic ECEF ground/maritime/aeronautical UE mobility models
- 3-axis LVLH satellite attitude & 3GPP TR 38.821 UV-plane multi-beam helpers
- Circular polarization (RHCP/LHCP) antenna helpers
- 3GPP TR 38.811 propagation extensions (ITU-R P.2109 BEL, ITU-R P.618 rain, ITU-R P.840 cloud, Faraday rotation, elevation-aware Markov LOS/NLOS)
- Single-hop & 2-hop transparent bent-pipe propagation delay models
- Elevation/footprint `SpectrumTransmitFilter` for large-constellation scalability
- Dynamic feeder-link and Inter-Satellite Link (ISL) network channel & routing primitives
