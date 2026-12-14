#include "TwoFluid10M.H"
#include "EMSource.H"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace r13 {

namespace {
[[noreturn]] void fail(const std::string& m) { std::cerr << m << std::endl; std::exit(1); }
}

TwoFluid10M::TwoFluid10M(const Inputs& in) : TwoFluidBase(in)
{
    in.query("swi.closure", m_closure);
    // Only GaussianReg and LandauReg would change the model; any other value is ignored
    // (a 13-moment deck with swi.closure = "GradReg" runs the plain 10-moment model).
    if (m_closure == "GaussianReg" || m_closure == "LandauReg")
        fail("TwoFluid10MPlasma closure " + m_closure + " is not part of this release");
    int b = 0;
    if (in.query("swi.useHeatFlux", b)) m_heatFlux = (b != 0);
    if (m_heatFlux && !m_resistivity) fail("Resistivity needs to be positive because heat flux is defined there");
    if (!m_heatFlux && m_resistivity) fail("Should be true");   // getResistiveSource without the heat flux

    lambda_i = 1. / r_i;
    lambda_e = lambda_i / std::sqrt(mass);

    m_nCons = NCONS;
    m_names = {"rho_i", "mom_i_x", "mom_i_y", "mom_i_z",
               "E_i_xx", "E_i_yy", "E_i_zz", "E_i_xy", "E_i_yz", "E_i_xz",
               "rho_e", "mom_e_x", "mom_e_y", "mom_e_z",
               "E_e_xx", "E_e_yy", "E_e_zz", "E_e_xy", "E_e_yz", "E_e_xz",
               "B_x", "B_y", "B_z", "E_x", "E_y", "E_z",
               "u_i_x", "u_i_y", "u_i_z",
               "p_i_xx", "p_i_yy", "p_i_zz", "p_i_xy", "p_i_yz", "p_i_xz",
               "u_e_x", "u_e_y", "u_e_z",
               "p_e_xx", "p_e_yy", "p_e_zz", "p_e_xy", "p_e_yz", "p_e_xz",
               "p_gas", "p_gas_i"};
    MAG = MAG_X;
    ELEC = ELEC_X;
    finishSetup();
    std::cout << "TwoFluid10MPlasma: " << (m_heatFlux ? "trace-free Landau closure, k0_i = " : "zero heat flux")
              << (m_heatFlux ? std::to_string(1. / lambda_i) + ", k0_e = " + std::to_string(1. / lambda_e) : "")
              << "\n";
}

std::string TwoFluid10M::name() const
{
    return m_heatFlux ? "TwoFluid10MPlasmaWithHeatFlux" : "TwoFluid10MPlasma";
}

Real TwoFluid10M::chargeDensity(const State& U) const
{
    return m_clight * m_clight / l_r * (r_i * U(RHO_I) + r_e * U(RHO_E));
}

// ---------------------------------------------------------------------------
// Conversions

void TwoFluid10M::consToPrim(State& U) const
{
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    for (int dir = 0; dir < 3; ++dir) {
        U(VEL_I + dir) = U(MOM_I + dir) / rho_i;
        U(VEL_E + dir) = U(MOM_E + dir) / rho_e;
    }
    const Real ui[3] = {U(VEL_I), U(VEL_I + 1), U(VEL_I + 2)};
    const Real ue[3] = {U(VEL_E), U(VEL_E + 1), U(VEL_E + 2)};
    U(PRE_I + 0) = U(ENE_I + 0) - rho_i * ui[0] * ui[0];      // xx
    U(PRE_I_OFF + 0) = U(ENE_I_OFF + 0) - rho_i * ui[0] * ui[1];   // xy
    U(PRE_I_OFF + 2) = U(ENE_I_OFF + 2) - rho_i * ui[0] * ui[2];   // xz
    U(PRE_I + 1) = U(ENE_I + 1) - rho_i * ui[1] * ui[1];      // yy
    U(PRE_I_OFF + 1) = U(ENE_I_OFF + 1) - rho_i * ui[1] * ui[2];   // yz
    U(PRE_I + 2) = U(ENE_I + 2) - rho_i * ui[2] * ui[2];      // zz
    U(PRE_E + 0) = U(ENE_E + 0) - rho_e * ue[0] * ue[0];
    U(PRE_E_OFF + 0) = U(ENE_E_OFF + 0) - rho_e * ue[0] * ue[1];
    U(PRE_E_OFF + 2) = U(ENE_E_OFF + 2) - rho_e * ue[0] * ue[2];
    U(PRE_E + 1) = U(ENE_E + 1) - rho_e * ue[1] * ue[1];
    U(PRE_E_OFF + 1) = U(ENE_E_OFF + 1) - rho_e * ue[1] * ue[2];
    U(PRE_E + 2) = U(ENE_E + 2) - rho_e * ue[2] * ue[2];
    U(PRE_GAS_I) = (U(PRE_I) + U(PRE_I + 1) + U(PRE_I + 2)) / 3.;
    U(PRE_GAS) = U(PRE_GAS_I) + (U(PRE_E) + U(PRE_E + 1) + U(PRE_E + 2)) / 3.;
}

void TwoFluid10M::primToCons(State& U) const
{
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    for (int dir = 0; dir < 3; ++dir) {
        U(MOM_I + dir) = rho_i * U(VEL_I + dir);
        U(MOM_E + dir) = rho_e * U(VEL_E + dir);
    }
    const Real ui[3] = {U(VEL_I), U(VEL_I + 1), U(VEL_I + 2)};
    const Real ue[3] = {U(VEL_E), U(VEL_E + 1), U(VEL_E + 2)};
    U(ENE_I + 0) = U(PRE_I + 0) + rho_i * ui[0] * ui[0];
    U(ENE_I_OFF + 0) = U(PRE_I_OFF + 0) + rho_i * ui[0] * ui[1];
    U(ENE_I_OFF + 2) = U(PRE_I_OFF + 2) + rho_i * ui[0] * ui[2];
    U(ENE_I + 1) = U(PRE_I + 1) + rho_i * ui[1] * ui[1];
    U(ENE_I_OFF + 1) = U(PRE_I_OFF + 1) + rho_i * ui[1] * ui[2];
    U(ENE_I + 2) = U(PRE_I + 2) + rho_i * ui[2] * ui[2];
    U(ENE_E + 0) = U(PRE_E + 0) + rho_e * ue[0] * ue[0];
    U(ENE_E_OFF + 0) = U(PRE_E_OFF + 0) + rho_e * ue[0] * ue[1];
    U(ENE_E_OFF + 2) = U(PRE_E_OFF + 2) + rho_e * ue[0] * ue[2];
    U(ENE_E + 1) = U(PRE_E + 1) + rho_e * ue[1] * ue[1];
    U(ENE_E_OFF + 1) = U(PRE_E_OFF + 1) + rho_e * ue[1] * ue[2];
    U(ENE_E + 2) = U(PRE_E + 2) + rho_e * ue[2] * ue[2];
}

void TwoFluid10M::initialState(const PointData& pd, State& U) const
{
    State W;
    W(RHO_I) = pd.rho;
    W(VEL_I) = pd.u; W(VEL_I + 1) = pd.v; W(VEL_I + 2) = pd.w;
    W(MAG_X) = pd.Bx; W(MAG_X + 1) = pd.By; W(MAG_X + 2) = pd.Bz;
    W(RHO_E) = pd.rho / mass;
    if (std::abs(pd.eta) > 1e-14) W(RHO_E) = pd.eta;
    W(VEL_E) = pd.jx; W(VEL_E + 1) = pd.jy; W(VEL_E + 2) = pd.jz;
    W(ELEC_X) = pd.Ex; W(ELEC_X + 1) = pd.Ey; W(ELEC_X + 2) = pd.Ez;
    W(PRE_GAS) = pd.p;
    for (int c = 0; c < 3; ++c) W(PRE_E + c) = pd.p / 2.0;
    if (pd.pe > 1e-14)
        for (int c = 0; c < 3; ++c) W(PRE_E + c) = pd.pe;
    for (int c = 0; c < 3; ++c) W(PRE_I + c) = pd.p - W(PRE_E + c);
    W(PRE_GAS_I) = pd.p - W(PRE_E);
    primToCons(W);
    U = W;
}

// ---------------------------------------------------------------------------
// Wave speeds and time steps

Real TwoFluid10M::maxWaveIon(const State& W) const
{
    Real waveSpeed = 0.0;
    const Real rho = W(RHO_I);
    for (int d = 0; d < DIM; ++d) {
        const Real speed10M = std::max({std::sqrt(W(PRE_I + d) / rho),
                                        W(PRE_I_OFF + d) / std::sqrt(rho * W(PRE_I + (1 + d) % 3)),
                                        W(PRE_I_OFF + (2 + d) % 3) / std::sqrt(rho * W(PRE_I + (2 + d) % 3))});
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_I + d) / W(RHO_I)) + speed10M);
    }
    return waveSpeed;
}

Real TwoFluid10M::maxWaveElectron(const State& W) const
{
    // The ion density and the summed normal pressures, scaled by sqrt(m_i/m_e).
    Real waveSpeed = 0.0;
    for (int d = 0; d < DIM; ++d) {
        const Real rho = W(RHO_I);
        const Real p_xx = std::max(W(PRE_I + d) + W(PRE_E + d), 1e-14);
        const Real speed10M = std::sqrt(mass) * std::sqrt(3.0 * p_xx / rho);
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_E + d) / W(RHO_E)) + speed10M);
    }
    return waveSpeed;
}

Real TwoFluid10M::sourceTimeStep(const State& U, const Real* dx) const
{
    if (!m_heatFlux) return 1e20;
    const Real pi = std::acos(-1.0);
    const Real k_i = 1. / lambda_i, k_e = 1. / lambda_e;
    const Real chi = 2. * std::sqrt(2. / pi);
    State W = U;
    consToPrim(W);
    const Real n_i = W(RHO_I);
    const Real n_e = W(RHO_E) * mass;
    const Real p_i = (W(PRE_I) + W(PRE_I + 1) + W(PRE_I + 2)) / 3.;
    const Real p_e = (W(PRE_E) + W(PRE_E + 1) + W(PRE_E + 2)) / 3.;
    const Real T_i = p_i / n_i, T_e = p_e / n_e;
    const Real vth_i = std::sqrt(T_i);
    const Real vth_e = std::sqrt(T_e * mass);
    const Real diffusivity = std::max(chi / k_i * vth_i, chi / k_e * vth_e);
    Real dt = 1e20;
    for (int d = 0; d < DIM; ++d) dt = std::min(dt, 0.5 * dx[d] * dx[d] / diffusivity);
    return dt;
}

// ---------------------------------------------------------------------------
// Flux and sources

void TwoFluid10M::physicalFlux(const State& W, int d, State& F) const
{
    const int d1 = (1 + d) % 3, d2 = (2 + d) % 3;
    auto species = [&](int RHO, int MOM, int VEL, int ENE, int ENE_OFF, int PRE, int PRE_OFF) {
        const Real rho = W(RHO);
        // Velocity and pressure tensor in the frame whose x axis is direction d.
        const Real v[3] = {W(VEL + d), W(VEL + d1), W(VEL + d2)};
        const Real pxx = W(PRE + d), pyy = W(PRE + d1), pzz = W(PRE + d2);
        const Real pxy = W(PRE_OFF + d), pyz = W(PRE_OFF + d1), pxz = W(PRE_OFF + d2);
        const Real P[3][3] = {{pxx, pxy, pxz}, {pxy, pyy, pyz}, {pxz, pyz, pzz}};
        F(RHO) = W(MOM + d);
        F(MOM + d) = rho * v[0] * v[0] + pxx;
        F(MOM + d1) = rho * v[0] * v[1] + pxy;
        F(MOM + d2) = rho * v[0] * v[2] + pxz;
        // H_ijx = rho v_i v_j v_x + v_i P_jx + v_j P_ix + v_x P_ij
        auto H = [&](int i, int j) {
            return rho * v[i] * v[j] * v[0] + v[i] * P[j][0] + v[j] * P[i][0] + v[0] * P[i][j];
        };
        F(ENE + d) = H(0, 0);
        F(ENE + d1) = H(1, 1);
        F(ENE + d2) = H(2, 2);
        F(ENE_OFF + d) = H(0, 1);
        F(ENE_OFF + d1) = H(1, 2);
        F(ENE_OFF + d2) = H(0, 2);
    };
    species(RHO_I, MOM_I, VEL_I, ENE_I, ENE_I_OFF, PRE_I, PRE_I_OFF);
    species(RHO_E, MOM_E, VEL_E, ENE_E, ENE_E_OFF, PRE_E, PRE_E_OFF);
}

void TwoFluid10M::twoFluidSource(State& U, const State& W, Real dt) const
{
    using namespace emsource;
    const Params params{r_i, r_e, l_r, m_clight};
    auto sym6 = [](const State& S, int diag, int off, Real (&a)[6]) {
        a[XX] = S(diag + 0); a[XY] = S(off + 0); a[XZ] = S(off + 2);
        a[YY] = S(diag + 1); a[YZ] = S(off + 1); a[ZZ] = S(diag + 2);
    };
    auto writeSym6 = [](State& S, int diag, int off, const Real (&a)[6]) {
        S(diag + 0) = a[XX]; S(off + 0) = a[XY]; S(off + 2) = a[XZ];
        S(diag + 1) = a[YY]; S(off + 1) = a[YZ]; S(diag + 2) = a[ZZ];
    };
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    const Real B[3] = {U(MAG_X), U(MAG_X + 1), U(MAG_X + 2)};
    Real EcalIOld[6], EcalEOld[6], pIOld[6], pEOld[6];
    sym6(U, ENE_I, ENE_I_OFF, EcalIOld);
    sym6(U, ENE_E, ENE_E_OFF, EcalEOld);
    sym6(W, PRE_I, PRE_I_OFF, pIOld);
    sym6(W, PRE_E, PRE_E_OFF, pEOld);
    const Real Ub[9] = {U(MOM_I), U(MOM_I + 1), U(MOM_I + 2), U(MOM_E), U(MOM_E + 1), U(MOM_E + 2),
                        U(ELEC_X), U(ELEC_X + 1), U(ELEC_X + 2)};
    const MomentumElectricResult ub = solveMomentumElectricMidpoint(rho_i, rho_e, B, Ub, dt, params);
    for (int c = 0; c < 3; ++c) {
        U(MOM_I + c) = ub.Ub_new[c];
        U(MOM_E + c) = ub.Ub_new[3 + c];
        U(ELEC_X + c) = ub.Ub_new[6 + c];
    }
    const PressureResult pi = solvePressureMidpoint(EcalIOld, pIOld, rho_i, ub.u_i_bar, ub.u_i_new,
                                                    ub.E_bar, B, params.r_i, dt, params.l_r);
    const PressureResult pe = solvePressureMidpoint(EcalEOld, pEOld, rho_e, ub.u_e_bar, ub.u_e_new,
                                                    ub.E_bar, B, params.r_e, dt, params.l_r);
    writeSym6(U, ENE_I, ENE_I_OFF, pi.Ecal_new);
    writeSym6(U, ENE_E, ENE_E_OFF, pe.Ecal_new);
}

// Trace-free Landau-fluid closure (Allmann-Rahn et al. 2021, "AllmannPres"):
// d_t P_jk += (chi/k0) v_th d_dd (P_jk - p delta_jk) for each direction d,
// with chi = 2 sqrt(2/pi), v_th and k0 per species. The trace (energy) is unchanged.
void TwoFluid10M::resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    if (!m_heatFlux) fail("Should be true");
    const int nx = U.nx(), ny = U.ny();
    const Real pi = 4.0 * std::atan(1.0);
    const Real k_i = 1. / lambda_i, k_e = 1. / lambda_e;
    const Real chi = 2. * std::sqrt(2. / pi);
    auto prim = [&](int i, int j) {
        State S;
        const Real* c = U.cell(i, j);
        for (int n = 0; n < NCONS; ++n) S(n) = c[n];
        consToPrim(S);
        return S;
    };
    // Trace-free pressure tensors of both species in the order
    // xx, xy, xz, yy, yz, zz (ion) then the same for the electrons.
    auto traceFree = [&](const State& S, Real (&a)[12]) {
        const int base[2] = {PRE_I, PRE_E}, off[2] = {PRE_I_OFF, PRE_E_OFF};
        for (int s = 0; s < 2; ++s) {
            const Real p = (S(base[s]) + S(base[s] + 1) + S(base[s] + 2)) / 3.;
            a[6 * s + 0] = S(base[s] + 0) - p;
            a[6 * s + 1] = S(off[s] + 0);
            a[6 * s + 2] = S(off[s] + 2);
            a[6 * s + 3] = S(base[s] + 1) - p;
            a[6 * s + 4] = S(off[s] + 1);
            a[6 * s + 5] = S(base[s] + 2) - p;
        }
    };
    const int eneI[6] = {ENE_I + 0, ENE_I_OFF + 0, ENE_I_OFF + 2, ENE_I + 1, ENE_I_OFF + 1, ENE_I + 2};
    const int eneE[6] = {ENE_E + 0, ENE_E_OFF + 0, ENE_E_OFF + 2, ENE_E + 1, ENE_E_OFF + 1, ENE_E + 2};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const State p0 = prim(i, j);
            const Real n_i = p0(RHO_I);
            const Real n_e = p0(RHO_E) * mass;
            const Real P_i = (p0(PRE_I) + p0(PRE_I + 1) + p0(PRE_I + 2)) / 3.;
            const Real P_e = (p0(PRE_E) + p0(PRE_E + 1) + p0(PRE_E + 2)) / 3.;
            const Real vth_i = std::sqrt(P_i / n_i);
            const Real vth_e = std::sqrt(P_e / n_e * mass);
            Real a0[12];
            traceFree(p0, a0);
            for (int d = 0; d < DIM; ++d) {
                const int di = (d == 0) ? 1 : 0, dj = (d == 1) ? 1 : 0;
                Real aP[12], aM[12];
                traceFree(prim(i + di, j + dj), aP);
                traceFree(prim(i - di, j - dj), aM);
                const Real h2 = dx[d] * dx[d];
                for (int c = 0; c < 6; ++c) {
                    U1(i, j, eneI[c]) += dt * chi / k_i * vth_i * (aP[c] - 2. * a0[c] + aM[c]) / h2;
                    U1(i, j, eneE[c]) += dt * chi / k_e * vth_e * (aP[6 + c] - 2. * a0[6 + c] + aM[6 + c]) / h2;
                }
            }
        }
}

bool TwoFluid10M::isOddReflection(int n, int d) const
{
    if (n == MOM_I + d || n == MOM_E + d) return true;
    if (n == MAG + d) return true;
    if ((n == ELEC_X || n == ELEC_X + 1 || n == ELEC_X + 2) && n != ELEC + d) return true;
    return false;
}

} // namespace r13
