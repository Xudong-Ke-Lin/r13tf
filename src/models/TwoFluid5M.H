// Two-fluid 5-moment model (TwoFluidPlasma): density, momentum and
// total energy of each species with an ideal-gas closure.

#pragma once

#include "TwoFluidBase.H"

namespace r13 {

class TwoFluid5M : public TwoFluidBase {
public:
    explicit TwoFluid5M(const Inputs& in);

    std::string name() const override { return "TwoFluidPlasma"; }
    void consToPrim(State& U) const override;
    void primToCons(State& U) const override;
    void initialState(const PointData& pd, State& U) const override;
    Real chargeDensity(const State& U) const override;
    bool isOddReflection(int n, int d) const override;

    // Variable indices (plotfile order).
    static constexpr int RHO_I = 0, MOM_I = 1, ENE_I = 4;
    static constexpr int RHO_E = 5, MOM_E = 6, ENE_E = 9;
    static constexpr int MAG_X = 10, ELEC_X = 13, NCONS = 16;
    static constexpr int VEL_I = 16, PRE_I = 19, VEL_E = 20, PRE_E = 23;
    static constexpr int PRE_GAS = 24, PRE_GAS_I = 25, NALL = 26;

protected:
    void physicalFlux(const State& W, int d, State& F) const override;
    Real maxWaveIon(const State& W) const override;
    Real maxWaveElectron(const State& W) const override;
    void twoFluidSource(State& U, const State& W, Real dt) const override;
};

} // namespace r13
