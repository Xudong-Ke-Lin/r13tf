#include "TwoFluid5M.H"
#include "EMSource.H"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace r13 {

namespace {
[[noreturn]] void fail(const std::string& m) { std::cerr << m << std::endl; std::exit(1); }
}

TwoFluid5M::TwoFluid5M(const Inputs& in) : TwoFluidBase(in)
{
    std::string closure = "None";
    in.query("swi.closure", closure);
    // The 5-moment class only acts on swi.closure = "MaxwellianReg", which the
    // paper does not use. Any other value leaves the model unchanged.
    if (closure == "MaxwellianReg") fail("TwoFluidPlasma closure MaxwellianReg is not part of this release");
    if (m_resistivity) fail("TwoFluidPlasma has no resistive source (sim.solveResistiveTerms must be 0)");

    m_nCons = NCONS;
    m_names = {"rho_i", "mom_i_x", "mom_i_y", "mom_i_z", "E_i",
               "rho_e", "mom_e_x", "mom_e_y", "mom_e_z", "E_e",
               "B_x", "B_y", "B_z", "E_x", "E_y", "E_z",
               "u_i_x", "u_i_y", "u_i_z", "p_i",
               "u_e_x", "u_e_y", "u_e_z", "p_e",
               "p_gas", "p_gas_i"};
    MAG = MAG_X;
    ELEC = ELEC_X;
    finishSetup();
}

Real TwoFluid5M::chargeDensity(const State& U) const
{
    return m_clight * m_clight / l_r * (r_i * U(RHO_I) + r_e * U(RHO_E));
}

void TwoFluid5M::consToPrim(State& U) const
{
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    Real kineticE_i = 0.0, kineticE_e = 0.0;
    for (int dir = 0; dir < 3; ++dir) {
        const Real vel_i = U(MOM_I + dir) / rho_i;
        const Real vel_e = U(MOM_E + dir) / rho_e;
        U(VEL_I + dir) = vel_i;
        U(VEL_E + dir) = vel_e;
        kineticE_i += vel_i * vel_i;
        kineticE_e += vel_e * vel_e;
    }
    kineticE_i *= 0.5 * rho_i;
    kineticE_e *= 0.5 * rho_e;
    const Real e_i = (U(ENE_I) - kineticE_i) / rho_i;
    const Real e_e = (U(ENE_E) - kineticE_e) / rho_e;
    U(PRE_I) = (gamma - 1.0) * rho_i * e_i;
    U(PRE_E) = (gamma - 1.0) * rho_e * e_e;
    U(PRE_GAS) = U(PRE_I) + U(PRE_E);
    U(PRE_GAS_I) = U(PRE_I);
}

void TwoFluid5M::primToCons(State& U) const
{
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    Real kineticE_i = 0.0, kineticE_e = 0.0;
    for (int dir = 0; dir < 3; ++dir) {
        const Real vel_i = U(VEL_I + dir), vel_e = U(VEL_E + dir);
        U(MOM_I + dir) = rho_i * vel_i;
        U(MOM_E + dir) = rho_e * vel_e;
        kineticE_i += vel_i * vel_i;
        kineticE_e += vel_e * vel_e;
    }
    kineticE_i *= 0.5 * rho_i;
    kineticE_e *= 0.5 * rho_e;
    const Real e_i = U(PRE_I) / ((gamma - 1.0) * rho_i);
    const Real e_e = U(PRE_E) / ((gamma - 1.0) * rho_e);
    U(ENE_I) = rho_i * e_i + kineticE_i;
    U(ENE_E) = rho_e * e_e + kineticE_e;
}

void TwoFluid5M::initialState(const PointData& pd, State& U) const
{
    State W;
    W(RHO_I) = pd.rho;
    W(VEL_I) = pd.u; W(VEL_I + 1) = pd.v; W(VEL_I + 2) = pd.w;
    W(MAG_X) = pd.Bx; W(MAG_X + 1) = pd.By; W(MAG_X + 2) = pd.Bz;
    W(RHO_E) = pd.rho / mass;          // eta is not used here
    W(VEL_E) = pd.jx; W(VEL_E + 1) = pd.jy; W(VEL_E + 2) = pd.jz;
    W(ELEC_X) = pd.Ex; W(ELEC_X + 1) = pd.Ey; W(ELEC_X + 2) = pd.Ez;
    W(PRE_GAS) = pd.p;
    W(PRE_E) = pd.p / 2.0;
    if (pd.pe > 1e-14) W(PRE_E) = pd.pe;
    W(PRE_I) = pd.p - W(PRE_E);
    if (W(PRE_I) < 1e-12) {
        W(PRE_I) = 0.0001 * W(PRE_GAS);
        W(PRE_E) = W(PRE_GAS) - W(PRE_I);
    }
    W(PRE_GAS_I) = W(PRE_I);
    primToCons(W);
    U = W;
}

Real TwoFluid5M::maxWaveIon(const State& W) const
{
    const Real soundSpeed = std::sqrt(gamma * W(PRE_I) / W(RHO_I));
    Real waveSpeed = soundSpeed;
    for (int d = 0; d < DIM; ++d)
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_I + d) / W(RHO_I)) + soundSpeed);
    return waveSpeed;
}

Real TwoFluid5M::maxWaveElectron(const State& W) const
{
    // The sum of both species' pressures over the electron density.
    const Real soundSpeed = std::sqrt(gamma * (W(PRE_I) + W(PRE_E)) / W(RHO_E));
    Real waveSpeed = soundSpeed;
    for (int d = 0; d < DIM; ++d)
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_E + d) / W(RHO_E)) + soundSpeed);
    return waveSpeed;
}

void TwoFluid5M::physicalFlux(const State& W, int d, State& F) const
{
    const Real vel_i = W(VEL_I + d), vel_e = W(VEL_E + d);
    const Real p_i = W(PRE_I), p_e = W(PRE_E);
    F(RHO_I) = W(MOM_I + d);
    F(RHO_E) = W(MOM_E + d);
    for (int dir = 0; dir < 3; ++dir) {
        F(MOM_I + dir) = W(MOM_I + dir) * vel_i;
        F(MOM_E + dir) = W(MOM_E + dir) * vel_e;
    }
    F(MOM_I + d) += p_i;
    F(MOM_E + d) += p_e;
    F(ENE_I) = vel_i * (W(ENE_I) + p_i);
    F(ENE_E) = vel_e * (W(ENE_E) + p_e);
}

void TwoFluid5M::twoFluidSource(State& U, const State& /*W*/, Real dt) const
{
    using namespace emsource;
    const Params params{r_i, r_e, l_r, m_clight};
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    const Real B[3] = {U(MAG_X), U(MAG_X + 1), U(MAG_X + 2)};
    const Real momIOld[3] = {U(MOM_I), U(MOM_I + 1), U(MOM_I + 2)};
    const Real momEOld[3] = {U(MOM_E), U(MOM_E + 1), U(MOM_E + 2)};
    const Real Ub[9] = {U(MOM_I), U(MOM_I + 1), U(MOM_I + 2), U(MOM_E), U(MOM_E + 1), U(MOM_E + 2),
                        U(ELEC_X), U(ELEC_X + 1), U(ELEC_X + 2)};
    const MomentumElectricResult ub = solveMomentumElectricMidpoint(rho_i, rho_e, B, Ub, dt, params);
    for (int c = 0; c < 3; ++c) {
        U(MOM_I + c) = ub.Ub_new[c];
        U(MOM_E + c) = ub.Ub_new[3 + c];
        U(ELEC_X + c) = ub.Ub_new[6 + c];
    }
    // Total energy changes by the change of kinetic energy (updateScalarEnergyFromKineticChange).
    auto ke = [](Real rho, const Real* m) { return 0.5 * (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / rho; };
    U(ENE_I) += ke(rho_i, &ub.Ub_new[0]) - ke(rho_i, momIOld);
    U(ENE_E) += ke(rho_e, &ub.Ub_new[3]) - ke(rho_e, momEOld);
}

bool TwoFluid5M::isOddReflection(int n, int d) const
{
    if (n == MOM_I + d || n == MOM_E + d) return true;
    if (n == MAG + d) return true;
    if ((n == ELEC_X || n == ELEC_X + 1 || n == ELEC_X + 2) && n != ELEC + d) return true;
    return false;
}

} // namespace r13
