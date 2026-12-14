// Two-fluid 13-moment model (TwoFluid13MPlasma) with the Grad,
// R13 (GradReg, GradRegLinear) and Pearson closures.

#pragma once

#include "TwoFluidBase.H"

namespace r13 {

class TwoFluid13M : public TwoFluidBase {
public:
    explicit TwoFluid13M(const Inputs& in);

    std::string name() const override;
    void consToPrim(State& U) const override;
    void primToCons(State& U) const override;
    void initialState(const PointData& pd, State& U) const override;

    Real sourceTimeStep(const State& U, const Real* dx) const override;
    void regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    // Pressure and heat-flux diffusion
    // (swi.useHeatFlux = 1 with sim.solveResistiveTerms = 1).
    void resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const override;
    Real chargeDensity(const State& U) const override;
    bool isOddReflection(int n, int d) const override;

    // Variable indices (plotfile order).
    static constexpr int RHO_I = 0, MOM_I = 1, ENE_I = 4, ENE_I_OFF = 7, H_I = 10;
    static constexpr int RHO_E = 13, MOM_E = 14, ENE_E = 17, ENE_E_OFF = 20, H_E = 23;
    static constexpr int MAG_X = 26, ELEC_X = 29, NCONS = 32;
    static constexpr int VEL_I = 32, PRE_I = 35, PRE_I_OFF = 38, Q_I = 41;
    static constexpr int VEL_E = 44, PRE_E = 47, PRE_E_OFF = 50, Q_E = 53;
    static constexpr int PRE_GAS = 56, PRE_GAS_I = 57, NALL = 58;
    // Symmetric-tensor slots: XX, YY, ZZ at +0..2 of the diagonal block,
    // XY, YZ, XZ at +0..2 of the off-diagonal block.

protected:
    void physicalFlux(const State& W, int d, State& F) const override;
    Real maxWaveIon(const State& W) const override;
    Real maxWaveElectron(const State& W) const override;
    void twoFluidSource(State& U, const State& W, Real dt) const override;

    Real getRegInvNu(Real invNuRaw) const
    {
        const Real cap = (m_regInvNuCap > 0.0) ? m_regInvNuCap : m_Kn;
        return std::min(invNuRaw / m_regNuFactor, cap);
    }

    std::string m_closure = "Grad";
    bool m_heatFlux = false;
    bool m_regularization = false;
    Real m_Kn = 0.1;
    Real m_regNuFactor = 1.0;
    Real m_regDtFactor = 1.0;
    Real m_regInvNuCap = -1.0;
    bool m_reflectShearAtWall = false;
    bool m_dtEq = false;
};

} // namespace r13
