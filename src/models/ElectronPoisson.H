// One-dimensional electron models with a fixed neutralising ion background
// and the electric field from Gauss's law (Electron13MePoisson and
// Electron10MePoisson). Used for Landau damping and, with sim.neutralGas,
// for the neutral-gas shock tubes.

#pragma once

#include "TwoFluidBase.H"

#include <algorithm>
#include <cmath>

namespace r13 {

class Electron13MPoisson : public TwoFluidBase {
public:
    explicit Electron13MPoisson(const Inputs& in);

    std::string name() const override;
    void consToPrim(State& U) const override;
    void primToCons(State& U) const override;
    void initialState(const PointData& pd, State& U) const override;
    Real sourceTimeStep(const State& U, const Real* dx) const override;
    void regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    void resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    Real chargeDensity(const State& U) const override;
    bool isOddReflection(int n, int d) const override;

    static constexpr int RHO_I = 0, RHO_E = 1, MOM_E = 2, ENE_E = 3, ENE_E_X = 4, H_E = 5;
    static constexpr int MAG_X = 6, ELEC_X = 9, NCONS = 12;
    static constexpr int VEL_E = 12, PRE_E = 13, PRE_E_X = 14, Q_E = 15, PRE_GAS = 16;

protected:
    void physicalFlux(const State& W, int d, State& F) const override;
    Real maxWaveIon(const State& W) const override;
    Real maxWaveElectron(const State& W) const override { return maxWaveIon(W); }
    void twoFluidSource(State& U, const State& W, Real dt) const override;

    Real getRegNuEff(Real n, Real T) const
    {
        const Real nuRaw = m_nuMaxwell ? n : n / std::pow(T, 1.5);
        return std::max(m_regNuFactor * m_regPr * nuRaw, m_regNuFloor);
    }

    std::string m_closure = "None";
    bool m_heatFlux = false;
    Real m_Kn = 0.0;
    Real m_regPr = 1.0, m_regNuFactor = 1.0, m_regNuFloor = 0.0;
    bool m_neutralGas = false, m_collisions = false, m_nuMaxwell = false;
};

class Electron10MPoisson : public TwoFluidBase {
public:
    explicit Electron10MPoisson(const Inputs& in);

    std::string name() const override;
    void consToPrim(State& U) const override;
    void primToCons(State& U) const override;
    void initialState(const PointData& pd, State& U) const override;
    Real sourceTimeStep(const State& U, const Real* dx) const override;
    void regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    void resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    Real chargeDensity(const State& U) const override;
    bool isOddReflection(int n, int d) const override;

    static constexpr int RHO_I = 0, RHO_E = 1, MOM_E = 2, ENE_E = 3, ENE_E_X = 4;
    static constexpr int MAG_X = 5, ELEC_X = 8, NCONS = 11;
    static constexpr int VEL_E = 11, PRE_E = 12, PRE_E_X = 13, PRE_GAS = 14;

protected:
    void physicalFlux(const State& W, int d, State& F) const override;
    Real maxWaveIon(const State& W) const override;
    Real maxWaveElectron(const State& W) const override { return maxWaveIon(W); }
    void twoFluidSource(State& U, const State& W, Real dt) const override;

    std::string m_closure = "None";
    bool m_heatFlux = false;
    Real m_Kn = 0.0;
    Real m_kappa = 1.0;
    std::string m_landauVariant = "trace_free";
};

} // namespace r13
