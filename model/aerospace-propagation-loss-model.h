// SPDX-License-Identifier: GPL-2.0-only

#ifndef AEROSPACE_PROPAGATION_LOSS_MODEL_H
#define AEROSPACE_PROPAGATION_LOSS_MODEL_H

#include "ns3/nstime.h"
#include "ns3/aerospace-export.h"
#include "ns3/propagation-loss-model.h"
#include "ns3/random-variable-stream.h"

#include <cstdint>
#include <unordered_map>

namespace ns3
{

/**
 * @ingroup aerospace
 * @brief 3GPP TR 38.811 & ITU-R atmospheric, rain, cloud, indoor BEL, Faraday, and scintillation
 *        propagation impairment model (chainable onto ThreeGppNTNPropagationLossModel via SetNext).
 *
 * Implements the NTN propagation terms absent from upstream ns-3:
 *  - ITU-R P.2109 Building Entry Loss (BEL) for indoor handheld terminals (Traditional / ThermallyEfficient)
 *  - ITU-R P.618 slant-path Rain Attenuation (frequency-dependent k*R^alpha * L_eff(h_R, el))
 *  - ITU-R P.840 Cloud & Fog Attenuation (K_l(f) * L_wc / sin(el))
 *  - Ionospheric Faraday Rotation polarization loss for linear-polarized FR1 handhelds (0 dB for CP)
 *  - Time-correlated ionospheric/tropospheric scintillation fading (AR(1) log-normal)
 */
class AEROSPACE_EXPORT AerospaceImpairmentPropagationLossModel : public PropagationLossModel
{
  public:
    enum BuildingType : uint8_t
    {
        OUTDOOR = 0,             //!< Outdoor UE (0 dB BEL)
        TRADITIONAL = 1,         //!< ITU-R P.2109 Traditional building
        THERMALLY_EFFICIENT = 2, //!< ITU-R P.2109 Thermally-efficient (metallized glass) building
    };

    static TypeId GetTypeId();

    AerospaceImpairmentPropagationLossModel();
    ~AerospaceImpairmentPropagationLossModel() override = default;

    /**
     * @brief Compute ITU-R P.2109 median Building Entry Loss [dB] at frequency @p freqGHz and
     *        elevation @p elevDeg.
     */
    static double ComputeItuP2109MedianBelDb(double freqGHz,
                                             double elevDeg,
                                             BuildingType buildingType);

    /**
     * @brief Compute ITU-R P.618 slant-path rain attenuation [dB] given frequency @p freqGHz,
     *        elevation @p elevDeg, rainfall rate @p rainRateMmHr [mm/h], and rain height @p rainHeightKm.
     */
    static double ComputeItuP618RainLossDb(double freqGHz,
                                           double elevDeg,
                                           double rainRateMmHr,
                                           double rainHeightKm = 4.0);

    /**
     * @brief Compute ITU-R P.840 cloud/fog attenuation [dB] given frequency @p freqGHz,
     *        elevation @p elevDeg, and columnar liquid water content @p cloudLwcKgM2 [kg/m^2].
     */
    static double ComputeItuP840CloudLossDb(double freqGHz,
                                            double elevDeg,
                                            double cloudLwcKgM2);

    /**
     * @brief Compute Faraday rotation polarization loss [dB] (0 dB if @p isCircularPol is true).
     */
    static double ComputeFaradayRotationLossDb(double freqGHz,
                                               double elevDeg,
                                               double vtecTecU,
                                               double bParallelTesla,
                                               bool isCircularPol);

    /**
     * @brief Compute total deterministic + stochastic NTN impairment loss [dB] for a link.
     */
    double ComputeTotalImpairmentDb(Ptr<MobilityModel> a, Ptr<MobilityModel> b) const;

  private:
    double DoCalcRxPower(double txPowerDbm,
                         Ptr<MobilityModel> a,
                         Ptr<MobilityModel> b) const override;
    int64_t DoAssignStreams(int64_t stream) override;

    double m_frequencyHz{2.0e9};
    BuildingType m_buildingType{OUTDOOR};
    double m_rainRateMmHr{0.0};     //!< Rainfall rate R_0.01 [mm/h] (0 = clear sky)
    double m_rainHeightKm{4.0};     //!< 0 C isotherm rain height h_R [km]
    double m_cloudLwcKgM2{0.0};     //!< Columnar cloud liquid water content [kg/m^2]
    bool m_enableFaraday{false};    //!< Enable ionospheric Faraday rotation loss
    bool m_isCircularPol{true};     //!< True if both ends use circular polarization (0 dB Faraday)
    double m_vtecTecU{40.0};        //!< Vertical TEC [TECU = 10^16 e-/m^2]
    double m_bParallelTesla{3.5e-5}; //!< Geomagnetic field component along ray [T]
    bool m_enableScintillation{false};
    double m_scintStdDb{0.5};       //!< Scintillation fading std dev [dB]
    Time m_scintCorrTime{Seconds(1.0)};

    struct ScintState
    {
        Time lastTime{Seconds(0)};
        double valueDb{0.0};
    };
    mutable std::unordered_map<uint64_t, ScintState> m_scintMap;
    Ptr<NormalRandomVariable> m_rng;
};

} // namespace ns3

#endif // AEROSPACE_PROPAGATION_LOSS_MODEL_H
