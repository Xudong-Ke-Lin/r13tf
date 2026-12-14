// Two-fluid 10-moment model (TwoFluid10MPlasma): density, momentum
// and the full pressure tensor of each species, with zero heat flux or with
// the local trace-free Landau-fluid closure of Allmann-Rahn et al.
// (swi.useHeatFlux = 1 with sim.solveResistiveTerms = 1).

#pragma once

#include "TwoFluidBase.H"

namespace r13 {

class TwoFluid10M : public TwoFluidBase {
public:
    explicit TwoFluid10M(const Inputs& in);

    std::string name() const override;
    void consToPrim(State& U) const override;
    void primToCons(State& U) const override;
    void initialState(const PointData& pd, State& U) const override;

    Real sourceTimeStep(const State& U, const Real* dx) const override;
    void resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    Real chargeDensity(const State& U) const override;
    bool isOddReflection(int n, int d) const override;

    // Variable indices (plotfile order). Diagonal blocks hold XX, YY, ZZ,
    // off-diagonal blocks XY, YZ, XZ.
    static constexpr int RHO_I = 0, MOM_I = 1, ENE_I = 4, ENE_I_OFF = 7;
    static constexpr int RHO_E = 10, MOM_E = 11, ENE_E = 14, ENE_E_OFF = 17;
    static constexpr int MAG_X = 20, ELEC_X = 23, NCONS = 26;
    static constexpr int VEL_I = 26, PRE_I = 29, PRE_I_OFF = 32;
    static constexpr int VEL_E = 35, PRE_E = 38, PRE_E_OFF = 41;
    static constexpr int PRE_GAS = 44, PRE_GAS_I = 45, NALL = 46;

protected:
    void physicalFlux(const State& W, int d, State& F) const override;
    Real maxWaveIon(const State& W) const override;
    Real maxWaveElectron(const State& W) const override;
    void twoFluidSource(State& U, const State& W, Real dt) const override;

    std::string m_closure = "None";
    bool m_heatFlux = false;
    // Inverse wavenumbers of the Landau closure: lambda_i = 1/r_i (ion inertial
    // length) and lambda_e = lambda_i/sqrt(m_i/m_e), so k0 = 1/lambda per species.
    Real lambda_i = 1.0, lambda_e = 1.0;
};

} // namespace r13
