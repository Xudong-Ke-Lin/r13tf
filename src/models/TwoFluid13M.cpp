#include "TwoFluid13M.H"
#include "EMSource.H"
#include "../closures/Pearson.H"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace r13 {

namespace {

using Mat3 = Real[3][3];
using Ten3 = Real[3][3][3];

inline Real kron(int i, int j) { return (i == j) ? 1.0 : 0.0; }

// Index of the symmetric component (a,b) of a tensor stored as a diagonal
// block (XX, YY, ZZ) followed by an off-diagonal block (XY, YZ, XZ).
inline int symIndex(int diagBase, int offBase, int a, int b)
{
    if (a == b) return diagBase + a;
    const int lo = std::min(a, b), hi = std::max(a, b);
    if (lo == 0 && hi == 1) return offBase + 0;
    if (lo == 1 && hi == 2) return offBase + 1;
    return offBase + 2;   // (0,2)
}

} // namespace

TwoFluid13M::TwoFluid13M(const Inputs& in) : TwoFluidBase(in)
{
    in.query("swi.closure", m_closure);
    int hf = 0;
    in.query("swi.useHeatFlux", hf);
    m_heatFlux = (hf != 0);
    if (m_closure == "GradReg" || m_closure == "GradRegLinear" || (m_closure == "Pearson" && m_heatFlux)) {
        in.query("sim.Kn", m_Kn);
        if (m_closure == "GradReg" || m_closure == "GradRegLinear") m_regularization = true;
        in.query("sim.regNuFactor", m_regNuFactor);
        m_regInvNuCap = m_Kn;
        Real regNuFloor = -1.0;
        in.query("sim.regNuFloor", regNuFloor);
        if (regNuFloor > 0.0) m_regInvNuCap = 1.0 / regNuFloor;
        if (m_regNuFactor <= 0.0) { std::cerr << "sim.regNuFactor must be positive\n"; std::exit(1); }
        in.query("sim.regDtFactor", m_regDtFactor);
        if (m_regDtFactor <= 0.0 || m_regDtFactor > 1.0) { std::cerr << "sim.regDtFactor must be in (0, 1]\n"; std::exit(1); }
        std::cout << "TwoFluid13MPlasma regularisation: closure = " << m_closure << ", Kn = " << m_Kn
                  << ", a = " << m_regNuFactor << ", floor f = " << 1.0 / m_regInvNuCap
                  << ", sub-step factor = " << m_regDtFactor << "\n";
        int sub = 0;
        in.query("swi.useSourceSubCycling", sub);
        if (!sub) { std::cerr << "Set useSourceSubCycling to true\n"; std::exit(1); }
    }
    int b = 0;
    if (in.query("sim.dtEq", b)) m_dtEq = (b != 0);
    if (in.query("sim.reflectShearAtWall", b)) m_reflectShearAtWall = (b != 0);
    if (!(m_closure == "Grad" || m_closure == "GradReg" || m_closure == "GradRegLinear" || m_closure == "Pearson")) {
        std::cerr << "TwoFluid13MPlasma: closure " << m_closure << " is not supported\n";
        std::exit(1);
    }

    m_nCons = NCONS;
    m_names = {"rho_i", "mom_i_x", "mom_i_y", "mom_i_z",
               "E_i_xx", "E_i_yy", "E_i_zz", "E_i_xy", "E_i_yz", "E_i_xz",
               "H_i_x", "H_i_y", "H_i_z",
               "rho_e", "mom_e_x", "mom_e_y", "mom_e_z",
               "E_e_xx", "E_e_yy", "E_e_zz", "E_e_xy", "E_e_yz", "E_e_xz",
               "H_e_x", "H_e_y", "H_e_z",
               "B_x", "B_y", "B_z", "E_x", "E_y", "E_z",
               "u_i_x", "u_i_y", "u_i_z",
               "p_i_xx", "p_i_yy", "p_i_zz", "p_i_xy", "p_i_yz", "p_i_xz",
               "q_i_x", "q_i_y", "q_i_z",
               "u_e_x", "u_e_y", "u_e_z",
               "p_e_xx", "p_e_yy", "p_e_zz", "p_e_xy", "p_e_yz", "p_e_xz",
               "q_e_x", "q_e_y", "q_e_z",
               "p_gas", "p_gas_i"};
    MAG = MAG_X;
    ELEC = ELEC_X;
    finishSetup();
}

std::string TwoFluid13M::name() const
{
    if (m_closure == "Grad") return "TwoFluid13MPlasmaGrad";
    if (m_closure == "GradReg") return "TwoFluid13MPlasmaGradReg";
    if (m_closure == "GradRegLinear") return "TwoFluid13MPlasmaGradRegLinear";
    if (m_closure == "Pearson") return "TwoFluid13MPlasmaPearson";
    return "TwoFluid13MPlasma";
}

Real TwoFluid13M::chargeDensity(const State& U) const
{
    return m_clight * m_clight / l_r * (r_i * U(RHO_I) + r_e * U(RHO_E));
}

// ---------------------------------------------------------------------------
// Conversions (TwoFluid13MPlasma::conservativeToPrimitive / primitiveToConservative)

void TwoFluid13M::consToPrim(State& U) const
{
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    for (int d = 0; d < 3; ++d) {
        U(VEL_I + d) = U(MOM_I + d) / rho_i;
        U(VEL_E + d) = U(MOM_E + d) / rho_e;
    }
    const int XX = 0, YY = 1, ZZ = 2, XY = 0, YZ = 1, XZ = 2;
    const Real uix = U(VEL_I), uiy = U(VEL_I + 1), uiz = U(VEL_I + 2);
    const Real uex = U(VEL_E), uey = U(VEL_E + 1), uez = U(VEL_E + 2);
    U(PRE_I + XX) = U(ENE_I + XX) - rho_i * uix * uix;
    U(PRE_I_OFF + XY) = U(ENE_I_OFF + XY) - rho_i * uix * uiy;
    U(PRE_I_OFF + XZ) = U(ENE_I_OFF + XZ) - rho_i * uix * uiz;
    U(PRE_I + YY) = U(ENE_I + YY) - rho_i * uiy * uiy;
    U(PRE_I_OFF + YZ) = U(ENE_I_OFF + YZ) - rho_i * uiy * uiz;
    U(PRE_I + ZZ) = U(ENE_I + ZZ) - rho_i * uiz * uiz;
    U(PRE_E + XX) = U(ENE_E + XX) - rho_e * uex * uex;
    U(PRE_E_OFF + XY) = U(ENE_E_OFF + XY) - rho_e * uex * uey;
    U(PRE_E_OFF + XZ) = U(ENE_E_OFF + XZ) - rho_e * uex * uez;
    U(PRE_E + YY) = U(ENE_E + YY) - rho_e * uey * uey;
    U(PRE_E_OFF + YZ) = U(ENE_E_OFF + YZ) - rho_e * uey * uez;
    U(PRE_E + ZZ) = U(ENE_E + ZZ) - rho_e * uez * uez;

    const Real vi_ii = uix * uix + uiy * uiy + uiz * uiz;
    const Real ve_ii = uex * uex + uey * uey + uez * uez;
    const Real pi_ii = U(PRE_I + XX) + U(PRE_I + YY) + U(PRE_I + ZZ);
    const Real pe_ii = U(PRE_E + XX) + U(PRE_E + YY) + U(PRE_E + ZZ);
    const Real Pixx = U(PRE_I + XX), Piyy = U(PRE_I + YY), Pizz = U(PRE_I + ZZ);
    const Real Pixy = U(PRE_I_OFF + XY), Piyz = U(PRE_I_OFF + YZ), Pixz = U(PRE_I_OFF + XZ);
    const Real Pexx = U(PRE_E + XX), Peyy = U(PRE_E + YY), Pezz = U(PRE_E + ZZ);
    const Real Pexy = U(PRE_E_OFF + XY), Peyz = U(PRE_E_OFF + YZ), Pexz = U(PRE_E_OFF + XZ);
    U(Q_I + 0) = U(H_I + 0) - 0.5 * (rho_i * uix * vi_ii + uix * pi_ii) - (uix * Pixx + uiy * Pixy + uiz * Pixz);
    U(Q_I + 1) = U(H_I + 1) - 0.5 * (rho_i * uiy * vi_ii + uiy * pi_ii) - (uix * Pixy + uiy * Piyy + uiz * Piyz);
    U(Q_I + 2) = U(H_I + 2) - 0.5 * (rho_i * uiz * vi_ii + uiz * pi_ii) - (uix * Pixz + uiy * Piyz + uiz * Pizz);
    U(Q_E + 0) = U(H_E + 0) - 0.5 * (rho_e * uex * ve_ii + uex * pe_ii) - (uex * Pexx + uey * Pexy + uez * Pexz);
    U(Q_E + 1) = U(H_E + 1) - 0.5 * (rho_e * uey * ve_ii + uey * pe_ii) - (uex * Pexy + uey * Peyy + uez * Peyz);
    U(Q_E + 2) = U(H_E + 2) - 0.5 * (rho_e * uez * ve_ii + uez * pe_ii) - (uex * Pexz + uey * Peyz + uez * Pezz);
    U(PRE_GAS_I) = pi_ii / 3.;
    U(PRE_GAS) = pi_ii / 3. + pe_ii / 3.;
}

void TwoFluid13M::primToCons(State& U) const
{
    const Real rho_i = U(RHO_I), rho_e = U(RHO_E);
    for (int d = 0; d < 3; ++d) {
        U(MOM_I + d) = rho_i * U(VEL_I + d);
        U(MOM_E + d) = rho_e * U(VEL_E + d);
    }
    const int XX = 0, YY = 1, ZZ = 2, XY = 0, YZ = 1, XZ = 2;
    const Real uix = U(VEL_I), uiy = U(VEL_I + 1), uiz = U(VEL_I + 2);
    const Real uex = U(VEL_E), uey = U(VEL_E + 1), uez = U(VEL_E + 2);
    U(ENE_I + XX) = U(PRE_I + XX) + rho_i * uix * uix;
    U(ENE_I_OFF + XY) = U(PRE_I_OFF + XY) + rho_i * uix * uiy;
    U(ENE_I_OFF + XZ) = U(PRE_I_OFF + XZ) + rho_i * uix * uiz;
    U(ENE_I + YY) = U(PRE_I + YY) + rho_i * uiy * uiy;
    U(ENE_I_OFF + YZ) = U(PRE_I_OFF + YZ) + rho_i * uiy * uiz;
    U(ENE_I + ZZ) = U(PRE_I + ZZ) + rho_i * uiz * uiz;
    U(ENE_E + XX) = U(PRE_E + XX) + rho_e * uex * uex;
    U(ENE_E_OFF + XY) = U(PRE_E_OFF + XY) + rho_e * uex * uey;
    U(ENE_E_OFF + XZ) = U(PRE_E_OFF + XZ) + rho_e * uex * uez;
    U(ENE_E + YY) = U(PRE_E + YY) + rho_e * uey * uey;
    U(ENE_E_OFF + YZ) = U(PRE_E_OFF + YZ) + rho_e * uey * uez;
    U(ENE_E + ZZ) = U(PRE_E + ZZ) + rho_e * uez * uez;

    const Real vi_ii = uix * uix + uiy * uiy + uiz * uiz;
    const Real ve_ii = uex * uex + uey * uey + uez * uez;
    const Real pi_ii = U(PRE_I + XX) + U(PRE_I + YY) + U(PRE_I + ZZ);
    const Real pe_ii = U(PRE_E + XX) + U(PRE_E + YY) + U(PRE_E + ZZ);
    const Real Pixx = U(PRE_I + XX), Piyy = U(PRE_I + YY), Pizz = U(PRE_I + ZZ);
    const Real Pixy = U(PRE_I_OFF + XY), Piyz = U(PRE_I_OFF + YZ), Pixz = U(PRE_I_OFF + XZ);
    const Real Pexx = U(PRE_E + XX), Peyy = U(PRE_E + YY), Pezz = U(PRE_E + ZZ);
    const Real Pexy = U(PRE_E_OFF + XY), Peyz = U(PRE_E_OFF + YZ), Pexz = U(PRE_E_OFF + XZ);
    U(H_I + 0) = U(Q_I + 0) + 0.5 * (rho_i * uix * vi_ii + uix * pi_ii) + (uix * Pixx + uiy * Pixy + uiz * Pixz);
    U(H_I + 1) = U(Q_I + 1) + 0.5 * (rho_i * uiy * vi_ii + uiy * pi_ii) + (uix * Pixy + uiy * Piyy + uiz * Piyz);
    U(H_I + 2) = U(Q_I + 2) + 0.5 * (rho_i * uiz * vi_ii + uiz * pi_ii) + (uix * Pixz + uiy * Piyz + uiz * Pizz);
    U(H_E + 0) = U(Q_E + 0) + 0.5 * (rho_e * uex * ve_ii + uex * pe_ii) + (uex * Pexx + uey * Pexy + uez * Pexz);
    U(H_E + 1) = U(Q_E + 1) + 0.5 * (rho_e * uey * ve_ii + uey * pe_ii) + (uex * Pexy + uey * Peyy + uez * Peyz);
    U(H_E + 2) = U(Q_E + 2) + 0.5 * (rho_e * uez * ve_ii + uez * pe_ii) + (uex * Pexz + uey * Peyz + uez * Pezz);
}

void TwoFluid13M::initialState(const PointData& pd, State& U) const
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
    W(PRE_E + 0) = pd.p / 2.0;
    W(PRE_E + 1) = pd.p / 2.0;
    W(PRE_E + 2) = pd.p / 2.0;
    if (pd.pe > 1e-14) { W(PRE_E + 0) = pd.pe; W(PRE_E + 1) = pd.pe; W(PRE_E + 2) = pd.pe; }
    W(PRE_I + 0) = pd.p - W(PRE_E + 0);
    W(PRE_I + 1) = pd.p - W(PRE_E + 1);
    W(PRE_I + 2) = pd.p - W(PRE_E + 2);
    W(PRE_GAS_I) = pd.p - W(PRE_E + 0);
    primToCons(W);
    U = W;
}

// ---------------------------------------------------------------------------
// Wave speeds and time steps

Real TwoFluid13M::maxWaveIon(const State& W) const
{
    Real waveSpeed = 0.0;
    const Real rho = W(RHO_I);
    for (int d = 0; d < DIM; ++d) {
        const Real speed13M = std::max({std::sqrt(W(PRE_I + d) / rho),
                                        W(PRE_I_OFF + d) / std::sqrt(rho * W(PRE_I + (1 + d) % 3)),
                                        W(PRE_I_OFF + (2 + d) % 3) / std::sqrt(rho * W(PRE_I + (2 + d) % 3))});
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_I + d) / W(RHO_I)) + speed13M);
    }
    return waveSpeed;
}

Real TwoFluid13M::maxWaveElectron(const State& W) const
{
    Real waveSpeed = 0.0;
    for (int d = 0; d < DIM; ++d) {
        const Real ued = W(MOM_E + d) / W(RHO_E);
        if (m_dtEq) {
            // Torrilhon 2011 eq. 92 with the ideal-gas sound speed.
            const Real pp = W(PRE_I + d) + W(PRE_E);
            const Real soundSpeed = std::sqrt(gamma * pp / W(RHO_E));
            waveSpeed = std::max(waveSpeed, std::abs(ued) + 1.65 * soundSpeed);
        } else {
            const Real rho = W(RHO_I) + W(RHO_E);
            const Real p_i = (W(PRE_I) + W(PRE_I + 1) + W(PRE_I + 2)) / 3.;
            const Real p_e = (W(PRE_E) + W(PRE_E + 1) + W(PRE_E + 2)) / 3.;
            const Real p = std::max(p_i + p_e, 1e-14);
            const Real p_xx = std::max(W(PRE_I + d) + W(PRE_E + d), 1e-14);
            const Real p_yy = std::max(W(PRE_I + (1 + d) % 3) + W(PRE_E + (1 + d) % 3), 1e-14);
            const Real p_zz = std::max(W(PRE_I + (2 + d) % 3) + W(PRE_E + (2 + d) % 3), 1e-14);
            const Real q_x = W(Q_I + d) + W(Q_E + d);
            const Real uBar = std::sqrt(mass) * std::sqrt(p / rho);
            const Real uxxBar = std::sqrt(mass) * std::sqrt(p_xx / rho);
            const Real vx = std::sqrt(uxxBar * uxxBar + 3. * uBar * uBar);
            const Real mux = std::sqrt(mass) * 2. * q_x / (rho * vx * vx);
            Real speed13M = std::max({std::sqrt(mass) * std::sqrt(3.0 * p_xx / rho),
                                      std::abs(mux) + std::sqrt(mux * mux + uxxBar * uxxBar)});
            const Real A = 1. / (2. + (p_yy + p_zz) / p_xx);
            const Real B = mux * mux / (vx * vx);
            const Real a3 = 2. * (-2. * A * (A + 1.) + B * (2. * A + 5.)) * vx * vx;
            const Real a4 = -2. * (A + 3.) * mux;
            speed13M = std::max(speed13M, (2. * std::sqrt(std::max(6. * a4 * a4 - 10. * a3, 1e-14)) - a4) / 5.);
            waveSpeed = std::max(waveSpeed, std::abs(ued) + speed13M);
        }
    }
    return waveSpeed;
}

Real TwoFluid13M::sourceTimeStep(const State& U, const Real* dx) const
{
    State W = U;
    consToPrim(W);
    const Real n_i = W(RHO_I), n_e = W(RHO_E) * mass;
    const Real p_i = (W(PRE_I) + W(PRE_I + 1) + W(PRE_I + 2)) / 3.;
    const Real p_e = (W(PRE_E) + W(PRE_E + 1) + W(PRE_E + 2)) / 3.;
    const Real T_i = p_i / n_i, T_e = p_e / n_e;
    const Real m_e = 1. / mass;
    const Real Kn_e = getRegInvNu(std::sqrt(m_e) * std::pow(T_e, 1.5) / n_e) * (T_e * mass);
    const Real Kn_i = getRegInvNu(std::pow(T_i, 1.5) / n_i) * (T_i);
    const Real Kn = std::max(Kn_i, Kn_e);
    Real dt = 1e20;
    for (int d = 0; d < DIM; ++d) {
        if (m_regularization) {
            const Real factor = (28. / 15.) / 1.0 + (4. / 3.) / 1.0;
            dt = std::min(dt, m_regDtFactor * 0.5 * dx[d] * dx[d] / (factor * Kn));
        } else if (m_heatFlux) {
            dt = std::min(dt, 0.5 * dx[d] * dx[d] / Kn);
        } else {
            std::cerr << "Choose either regularization of heat flux\n";
            std::exit(1);
        }
    }
    return dt;
}

// ---------------------------------------------------------------------------
// Hyperbolic flux (TwoFluid13MPlasma::getFlux), in the frame rotated to d.

void TwoFluid13M::physicalFlux(const State& prim, int d, State& flux) const
{
    const int d1 = (1 + d) % 3, d2 = (2 + d) % 3;
    const Real rho_i = std::max(prim(RHO_I), 1e-14);
    const Real rho_e = std::max(prim(RHO_E), 1e-14);
    const Real vi[3] = {prim(VEL_I + d), prim(VEL_I + d1), prim(VEL_I + d2)};
    const Real ve[3] = {prim(VEL_E + d), prim(VEL_E + d1), prim(VEL_E + d2)};
    const Real Pi[3][3] = {{prim(PRE_I + d), prim(PRE_I_OFF + d), prim(PRE_I_OFF + d2)},
                           {prim(PRE_I_OFF + d), prim(PRE_I + d1), prim(PRE_I_OFF + d1)},
                           {prim(PRE_I_OFF + d2), prim(PRE_I_OFF + d1), prim(PRE_I + d2)}};
    const Real Pe[3][3] = {{prim(PRE_E + d), prim(PRE_E_OFF + d), prim(PRE_E_OFF + d2)},
                           {prim(PRE_E_OFF + d), prim(PRE_E + d1), prim(PRE_E_OFF + d1)},
                           {prim(PRE_E_OFF + d2), prim(PRE_E_OFF + d1), prim(PRE_E + d2)}};
    const Real qi[3] = {prim(Q_I + d), prim(Q_I + d1), prim(Q_I + d2)};
    const Real qe[3] = {prim(Q_E + d), prim(Q_E + d1), prim(Q_E + d2)};

    flux(RHO_I) = prim(MOM_I + d);
    flux(RHO_E) = prim(MOM_E + d);
    flux(MOM_I + d) = rho_i * vi[0] * vi[0] + Pi[0][0];
    flux(MOM_I + d1) = rho_i * vi[0] * vi[1] + Pi[0][1];
    flux(MOM_I + d2) = rho_i * vi[0] * vi[2] + Pi[0][2];
    flux(MOM_E + d) = rho_e * ve[0] * ve[0] + Pe[0][0];
    flux(MOM_E + d1) = rho_e * ve[0] * ve[1] + Pe[0][1];
    flux(MOM_E + d2) = rho_e * ve[0] * ve[2] + Pe[0][2];

    auto species = [&](Real rho, const Real (&v)[3], const Real (&P)[3][3], const Real (&q)[3],
                       Real (&Hx)[3][3], Real (&Gx)[3]) {
        const Real v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        const Real trP = P[0][0] + P[1][1] + P[2][2];
        const Real p = trP / 3.;
        Real Q[3][3][3], g[3][3];
        if (m_closure == "Pearson") {
            Real Y, N[3];
            computeClosurePearson(P, q, rho, Y, N);
            const Real N2 = N[0] * N[0] + N[1] * N[1] + N[2] * N[2];
            const Real Y2 = Y * Y;
            const Real K = (1.0 / rho) + 0.25 * Y2;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k)
                        Q[i][j][k] = 0.5 * Y * (N[i] * P[j][k] + N[j] * P[k][i] + N[k] * P[i][j] - N[i] * N[j] * N[k]);
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    g[i][j] = 0.25 * Y2 * N2 * P[i][j] + (3.0 * K * p) * P[i][j];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                    g[i][j] += 0.75 * Y2 * (p - N2) * (N[i] * N[j]);
                    for (int k = 0; k < 3; ++k) {
                        g[i][j] += 0.25 * Y2 * 2. * (N[j] * P[i][k] * N[k] + N[i] * P[j][k] * N[k]);
                        g[i][j] += 2. * K * P[i][k] * P[k][j];
                    }
                }
        } else {   // Grad, GradReg, GradRegLinear
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k)
                        Q[i][j][k] = 2. / 5. * (q[i] * kron(j, k) + q[j] * kron(i, k) + q[k] * kron(i, j));
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    g[i][j] = 5. * p * p / rho * kron(i, j) + 7. * p / rho * (P[i][j] - p * kron(i, j));
        }
        // Third-moment flux H_ijx and contracted fourth-moment flux G_ix.
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                Hx[i][j] = rho * v[i] * v[j] * v[0] + v[i] * P[j][0] + v[j] * P[i][0] + v[0] * P[i][j] + Q[i][j][0];
        for (int i = 0; i < 3; ++i) {
            Real G = 0.5 * (rho * v2 * v[i] * v[0] + trP * v[i] * v[0] + v2 * P[i][0])
                   + 0.5 * (2. * v[i] * q[0] + 2. * q[i] * v[0] + g[i][0]);
            for (int j = 0; j < 3; ++j)
                G += (v[i] * v[j] * P[j][0] + v[j] * v[0] * P[i][j] + v[j] * Q[i][j][0]);
            Gx[i] = G;
        }
    };

    Real Hi[3][3], He[3][3], Gi[3], Ge[3];
    species(rho_i, vi, Pi, qi, Hi, Gi);
    species(rho_e, ve, Pe, qe, He, Ge);

    flux(ENE_I + d) = Hi[0][0];
    flux(ENE_I + d1) = Hi[1][1];
    flux(ENE_I + d2) = Hi[2][2];
    flux(ENE_I_OFF + d) = Hi[0][1];
    flux(ENE_I_OFF + d1) = Hi[1][2];
    flux(ENE_I_OFF + d2) = Hi[0][2];
    flux(ENE_E + d) = He[0][0];
    flux(ENE_E + d1) = He[1][1];
    flux(ENE_E + d2) = He[2][2];
    flux(ENE_E_OFF + d) = He[0][1];
    flux(ENE_E_OFF + d1) = He[1][2];
    flux(ENE_E_OFF + d2) = He[0][2];
    flux(H_I + d) = Gi[0];
    flux(H_I + d1) = Gi[1];
    flux(H_I + d2) = Gi[2];
    flux(H_E + d) = Ge[0];
    flux(H_E + d1) = Ge[1];
    flux(H_E + d2) = Ge[2];

    if (!m_implicitMaxwell) {
        flux(MAG + d1) = -prim(ELEC + d2);
        flux(MAG + d2) = prim(ELEC + d1);
        flux(ELEC + d1) = m_clight * m_clight * prim(MAG + d2);
        flux(ELEC + d2) = -m_clight * m_clight * prim(MAG + d1);
        flux(MAG + d) = 0.0;
        flux(ELEC + d) = 0.0;
    }
}

// ---------------------------------------------------------------------------
// Electromagnetic source (TwoFluid13MPlasma::getTwoFluidSource)

void TwoFluid13M::twoFluidSource(State& U, const State& W, Real dt) const
{
    using namespace emsource;
    const Params params{r_i, r_e, l_r, m_clight};
    // Symmetric tensors in the source order XX, XY, XZ, YY, YZ, ZZ.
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
    const Real HIOld[3] = {U(H_I), U(H_I + 1), U(H_I + 2)};
    const Real HEOld[3] = {U(H_E), U(H_E + 1), U(H_E + 2)};
    const Real qIOld[3] = {W(Q_I), W(Q_I + 1), W(Q_I + 2)};
    const Real qEOld[3] = {W(Q_E), W(Q_E + 1), W(Q_E + 2)};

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
    Real HINew[3], HENew[3];
    solveHeatFluxMidpoint(HIOld, qIOld, rho_i, ub.u_i_bar, ub.u_i_new, ub.E_bar, B,
                          pi.p_bar, pi.p_new, pi.Ecal_bar, params.r_i, dt, params.l_r, HINew);
    solveHeatFluxMidpoint(HEOld, qEOld, rho_e, ub.u_e_bar, ub.u_e_new, ub.E_bar, B,
                          pe.p_bar, pe.p_new, pe.Ecal_bar, params.r_e, dt, params.l_r, HENew);
    for (int c = 0; c < 3; ++c) { U(H_I + c) = HINew[c]; U(H_E + c) = HENew[c]; }
}

// ---------------------------------------------------------------------------
// R13 regularisation (TwoFluid13MPlasma::getNumericalFluxReg)

namespace {

struct Prim13 {
    Real rho, logRho, p, theta, T;
    Real u[3], q[3], P[3][3], sigma[3][3];
};

} // namespace

void TwoFluid13M::regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    const bool linear = (m_closure == "GradRegLinear");
    const Real coeffM = 3.0, coeffR = 28.0 / 5.0, coeffD = 8.0;
    const Real factorR = 0.5, factorD = 0.5;
    const int nx = U.nx(), ny = U.ny();
    const int gy = (DIM == 2) ? 1 : 0;

    // Primitive data of both species in the valid cells and one ghost layer
    // (getPrimitiveFromCell, evaluated once per cell).
    const int NX = nx + 2, NY = ny + 2 * gy;
    std::vector<Prim13> cache(static_cast<std::size_t>(NX) * NY * 2);
    auto cidx = [&](int i, int j, int s) -> std::size_t {
        return (static_cast<std::size_t>(j + gy) * NX + (i + 1)) * 2 + s;
    };
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = -gy; j < ny + gy; ++j)
        for (int i = -1; i < nx + 1; ++i) {
            State W;
            const Real* c = U.cell(i, j);
            for (int n = 0; n < NCONS; ++n) W(n) = c[n];
            consToPrim(W);
            for (int s = 0; s < 2; ++s) {
                const bool ion = (s == 0);
                Prim13& P = cache[cidx(i, j, s)];
                const int R = ion ? RHO_I : RHO_E, V = ion ? VEL_I : VEL_E, Q = ion ? Q_I : Q_E;
                const int D = ion ? PRE_I : PRE_E, O = ion ? PRE_I_OFF : PRE_E_OFF;
                P.rho = W(R);
                for (int a = 0; a < 3; ++a) { P.u[a] = W(V + a); P.q[a] = W(Q + a); }
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) P.P[a][b] = W(symIndex(D, O, a, b));
                P.rho = std::max(P.rho, 1.0e-14);
                P.logRho = std::log(P.rho);
                P.p = (P.P[0][0] + P.P[1][1] + P.P[2][2]) / 3.0;
                P.p = std::max(P.p, 1.0e-14);
                P.theta = P.p / P.rho;
                P.T = ion ? P.theta : (1.0 / mass) * P.theta;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) P.sigma[a][b] = P.P[a][b] - P.p * kron(a, b);
            }
        }

    struct FaceData {
        Real rho, logRho, p, theta, T, invNu;
        Real u[3], q[3], sigma[3][3];
        Real gradRho[3], gradLogRho[3], gradTheta[3];
        Real gradU[3][3], gradQ[3][3], gradSigma[3][3][3];   // gradU[c][a] = d_a u_c
    };

    auto faceData = [&](int i, int j, int d, int s) {
        const int iL = i - (d == 0 ? 1 : 0), jL = j - (d == 1 ? 1 : 0);
        const Prim13& L = cache[cidx(iL, jL, s)];
        const Prim13& R = cache[cidx(i, j, s)];
        FaceData F{};
        F.rho = 0.5 * (L.rho + R.rho);
        F.logRho = std::log(std::max(F.rho, 1.0e-14));
        F.p = 0.5 * (L.p + R.p);
        F.theta = F.p / F.rho;
        F.T = 0.5 * (L.T + R.T);
        Real Pf[3][3];
        for (int a = 0; a < 3; ++a) {
            F.u[a] = 0.5 * (L.u[a] + R.u[a]);
            F.q[a] = 0.5 * (L.q[a] + R.q[a]);
            for (int b = 0; b < 3; ++b) Pf[a][b] = 0.5 * (L.P[a][b] + R.P[a][b]);
        }
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) F.sigma[a][b] = Pf[a][b] - F.p * kron(a, b);
        for (int a = 0; a < DIM; ++a) {
            if (a == d) {
                const Real invDx = 1.0 / dx[a];
                F.gradRho[a] = (R.rho - L.rho) * invDx;
                F.gradLogRho[a] = (R.logRho - L.logRho) * invDx;
                F.gradTheta[a] = (R.theta - L.theta) * invDx;
                for (int c = 0; c < 3; ++c) {
                    F.gradU[c][a] = (R.u[c] - L.u[c]) * invDx;
                    F.gradQ[c][a] = (R.q[c] - L.q[c]) * invDx;
                }
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c) F.gradSigma[r][c][a] = (R.sigma[r][c] - L.sigma[r][c]) * invDx;
            } else {
                const int si = (a == 0) ? 1 : 0, sj = (a == 1) ? 1 : 0;
                const Prim13& Lp = cache[cidx(iL + si, jL + sj, s)];
                const Prim13& Lm = cache[cidx(iL - si, jL - sj, s)];
                const Prim13& Rp = cache[cidx(i + si, j + sj, s)];
                const Prim13& Rm = cache[cidx(i - si, j - sj, s)];
                const Real inv4Dx = 1.0 / (4.0 * dx[a]);
                F.gradRho[a] = (Lp.rho - Lm.rho + Rp.rho - Rm.rho) * inv4Dx;
                F.gradLogRho[a] = (Lp.logRho - Lm.logRho + Rp.logRho - Rm.logRho) * inv4Dx;
                F.gradTheta[a] = (Lp.theta - Lm.theta + Rp.theta - Rm.theta) * inv4Dx;
                for (int c = 0; c < 3; ++c) {
                    F.gradU[c][a] = (Lp.u[c] - Lm.u[c] + Rp.u[c] - Rm.u[c]) * inv4Dx;
                    F.gradQ[c][a] = (Lp.q[c] - Lm.q[c] + Rp.q[c] - Rm.q[c]) * inv4Dx;
                }
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        F.gradSigma[r][c][a] = (Lp.sigma[r][c] - Lm.sigma[r][c] + Rp.sigma[r][c] - Rm.sigma[r][c]) * inv4Dx;
            }
        }
        return F;
    };

    auto stf2 = [](const Real (&A)[3][3], Real (&S)[3][3]) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) S[i][j] = 0.5 * (A[i][j] + A[j][i]);
        const Real tr = S[0][0] + S[1][1] + S[2][2];
        for (int i = 0; i < 3; ++i) S[i][i] -= tr / 3.0;
    };

    // Closure terms m_ijk, R_ij, Delta of one species at a face.
    auto closure = [&](const FaceData& D, Real (&m)[3][3][3], Real (&Rm)[3][3], Real& Delta) {
        // m_ijk
        Real raw[3][3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    raw[i][j][k] = linear ? D.theta * D.gradSigma[i][j][k]
                                          : D.theta * D.gradSigma[i][j][k]
                                            - D.theta * D.sigma[i][j] * D.gradLogRho[k]
                                            + (4.0 / 5.0) * D.q[i] * D.gradU[j][k];
        Real S[3][3][3], tv[3] = {0.0, 0.0, 0.0};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    S[i][j][k] = (raw[i][j][k] + raw[i][k][j] + raw[j][i][k]
                                + raw[j][k][i] + raw[k][i][j] + raw[k][j][i]) / 6.0;
        for (int i = 0; i < 3; ++i)
            for (int l = 0; l < 3; ++l) tv[i] += S[i][l][l];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k) {
                    const Real stf = S[i][j][k] - (1.0 / 5.0) * (tv[i] * kron(j, k) + tv[j] * kron(i, k) + tv[k] * kron(i, j));
                    m[i][j][k] = -coeffM * D.invNu * stf;
                }
        // R_ij and Delta
        Real divQ = 0.0;
        for (int k = 0; k < 3; ++k) divQ += D.gradQ[k][k];
        if (linear) {
            Real rawT[3][3], ST[3][3];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) rawT[i][j] = D.theta * D.gradQ[i][j];
            stf2(rawT, ST);
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) Rm[i][j] = -coeffR * D.invNu * ST[i][j];
            Delta = -coeffD * D.invNu * D.theta * divQ;
            return;
        }
        Real divU = 0.0;
        for (int k = 0; k < 3; ++k) divU += D.gradU[k][k];
        Real rawT[3][3], rawA[3][3], rawB[3][3], ss[3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                rawT[i][j] = D.theta * D.gradQ[i][j] + D.q[i] * D.gradTheta[j] - D.theta * D.q[i] * D.gradLogRho[j];
                rawA[i][j] = 0.0; rawB[i][j] = 0.0; ss[i][j] = 0.0;
                for (int k = 0; k < 3; ++k) {
                    rawA[i][j] += D.sigma[k][i] * D.gradU[j][k];
                    rawB[i][j] += D.sigma[k][i] * D.gradU[k][j];
                    ss[i][j] += D.sigma[k][i] * D.sigma[j][k];
                }
            }
        Real ST[3][3], AB[3][3], SAB[3][3], Sss[3][3];
        stf2(rawT, ST);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) AB[i][j] = rawA[i][j] + rawB[i][j];
        stf2(AB, SAB);
        stf2(ss, Sss);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const Real velocityBracket = SAB[i][j] - (2.0 / 3.0) * D.sigma[i][j] * divU;
                const Real fullBracket = ST[i][j] + (5.0 / 7.0) * D.theta * velocityBracket;
                Rm[i][j] = -coeffR * D.invNu * fullBracket + factorR * Sss[i][j] / D.rho;
            }
        Real qDotGradTheta = 0.0, qDotGradLogRho = 0.0, sigmaGradU = 0.0, sigmaDotSigma = 0.0;
        for (int k = 0; k < 3; ++k) {
            qDotGradTheta += D.q[k] * D.gradTheta[k];
            qDotGradLogRho += D.q[k] * D.gradLogRho[k];
        }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                sigmaGradU += D.sigma[i][j] * D.gradU[i][j];
                sigmaDotSigma += D.sigma[i][j] * D.sigma[i][j];
            }
        const Real bracket = D.theta * divQ + (5.0 / 2.0) * qDotGradTheta - D.theta * qDotGradLogRho + D.theta * sigmaGradU;
        Delta = -coeffD * D.invNu * bracket + factorD * sigmaDotSigma / D.rho;
    };

    const Real me = 1.0 / mass;
    auto faceFlux = [&](int i, int j, int d, Real (&F)[NCONS]) {
        for (int n = 0; n < NCONS; ++n) F[n] = 0.0;
        FaceData Di = faceData(i, j, d, 0);
        FaceData De = faceData(i, j, d, 1);
        const Real n_i = std::max(Di.rho, 1.0e-14), T_i = std::max(Di.T, 1.0e-14);
        const Real n_e = mass * std::max(De.rho, 1.0e-14), T_e = std::max(De.T, 1.0e-14);
        Di.invNu = getRegInvNu(std::pow(T_i, 1.5) / n_i);
        De.invNu = getRegInvNu(std::sqrt(me) * std::pow(T_e, 1.5) / n_e);
        for (int s = 0; s < 2; ++s) {
            const FaceData& D = (s == 0) ? Di : De;
            Real m[3][3][3], Rm[3][3], Delta;
            closure(D, m, Rm, Delta);
            const int ED = (s == 0) ? ENE_I : ENE_E, EO = (s == 0) ? ENE_I_OFF : ENE_E_OFF, H = (s == 0) ? H_I : H_E;
            F[ED + 0] = m[0][0][d];
            F[ED + 1] = m[1][1][d];
            F[ED + 2] = m[2][2][d];
            F[EO + 0] = m[0][1][d];
            F[EO + 1] = m[1][2][d];
            F[EO + 2] = m[0][2][d];
            for (int a = 0; a < 3; ++a) {
                Real h = 0.0;
                for (int k = 0; k < 3; ++k) h += D.u[k] * m[a][d][k];
                h += 0.5 * Rm[a][d];
                h += (1.0 / 6.0) * Delta * kron(a, d);
                F[H + a] = h;
            }
        }
    };

    // Unsplit update: x faces then y faces, U1 += dt/dx (F_L - F_R).
    const std::vector<int>& upd = m_updatedVars;
    for (int d = 0; d < DIM; ++d) {
        const int fx = nx + (d == 0 ? 1 : 0), fy = ny + (d == 1 ? 1 : 0);
        std::vector<Real> flux(static_cast<std::size_t>(fx) * fy * NCONS);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int j = 0; j < fy; ++j)
            for (int i = 0; i < fx; ++i) {
                Real F[NCONS];
                faceFlux(i, j, d, F);
                std::copy(F, F + NCONS, &flux[(static_cast<std::size_t>(j) * fx + i) * NCONS]);
            }
        const Real dtdx = dt / dx[d];
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const Real* FL = &flux[(static_cast<std::size_t>(j) * fx + i) * NCONS];
                const Real* FR = &flux[(static_cast<std::size_t>(j + (d == 1)) * fx + i + (d == 0)) * NCONS];
                Real* u1 = U1.cell(i, j);
                for (int n : upd) u1[n] += dtdx * (FL[n] - FR[n]);
            }
    }
}

// ---------------------------------------------------------------------------

bool TwoFluid13M::isOddReflection(int n, int d) const
{
    if (n == MOM_I + d || n == MOM_E + d) return true;
    if (m_reflectShearAtWall &&
        (n == ENE_I_OFF + d || n == ENE_I_OFF + (2 + d) % 3 || n == ENE_E_OFF + d || n == ENE_E_OFF + (2 + d) % 3))
        return true;
    if (n == H_I + d || n == H_E + d) return true;
    if (n == MAG + d) return true;
    if ((n == ELEC_X || n == ELEC_X + 1 || n == ELEC_X + 2) && n != ELEC + d) return true;
    return false;
}

// ---------------------------------------------------------------------------
// Pressure and heat-flux diffusion (TwoFluid13MPlasma::getResistiveSource),
// active with swi.useHeatFlux = 1 and sim.solveResistiveTerms = 1. For each
// direction d and species, with face values of theta = T (ions) or m_i T_e/m_e
// (electrons) averaged from the cells,
//   E_jk += dt d_d (Kn theta d_d (P_jk - p delta_jk)),
//   H_k  += dt d_d (Kn theta d_d (u_j (P_jk - p delta_jk) + q_k)),
// with Kn = min(T^(3/2)/n, 0.1) (times sqrt(m_e/m_i) for the electrons) taken
// in the centre cell.

void TwoFluid13M::resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    if (!m_heatFlux && m_closure == "Pearson") { std::cerr << "Should be true\n"; std::exit(1); }
    if (!m_heatFlux) return;
    const int nx = U.nx(), ny = U.ny();
    const Real m_e = 1. / mass;
    struct Sp { Real n, T, Ptf[6], qvp[3]; };   // Ptf in the order xx xy xz yy yz zz
    auto species = [&](const State& W, int s) {
        Sp a;
        const int RHO = s == 0 ? RHO_I : RHO_E, VEL = s == 0 ? VEL_I : VEL_E;
        const int PRE = s == 0 ? PRE_I : PRE_E, OFF = s == 0 ? PRE_I_OFF : PRE_E_OFF, Q = s == 0 ? Q_I : Q_E;
        a.n = (s == 0) ? W(RHO) : W(RHO) * mass;
        const Real p = (W(PRE) + W(PRE + 1) + W(PRE + 2)) / 3.;
        a.T = p / a.n;
        const Real Pxx = W(PRE) - p, Pyy = W(PRE + 1) - p, Pzz = W(PRE + 2) - p;
        const Real Pxy = W(OFF), Pyz = W(OFF + 1), Pxz = W(OFF + 2);
        a.Ptf[0] = Pxx; a.Ptf[1] = Pxy; a.Ptf[2] = Pxz; a.Ptf[3] = Pyy; a.Ptf[4] = Pyz; a.Ptf[5] = Pzz;
        const Real vx = W(VEL), vy = W(VEL + 1), vz = W(VEL + 2);
        a.qvp[0] = vx * Pxx + vy * Pxy + vz * Pxz + W(Q);
        a.qvp[1] = vx * Pxy + vy * Pyy + vz * Pyz + W(Q + 1);
        a.qvp[2] = vx * Pxz + vy * Pyz + vz * Pzz + W(Q + 2);
        return a;
    };
    auto prim = [&](int i, int j) {
        State S;
        const Real* c = U.cell(i, j);
        for (int n = 0; n < NCONS; ++n) S(n) = c[n];
        consToPrim(S);
        return S;
    };
    auto diff = [](Real fm, Real f0, Real fp, Real tm, Real t0, Real tp, Real h, Real param) {
        const Real Fp = param * 0.5 * (t0 + tp) * (fp - f0) / h;
        const Real Fm = param * 0.5 * (tm + t0) * (f0 - fm) / h;
        return (Fp - Fm) / h;
    };
    const int eneI[6] = {ENE_I + 0, ENE_I_OFF + 0, ENE_I_OFF + 2, ENE_I + 1, ENE_I_OFF + 1, ENE_I + 2};
    const int eneE[6] = {ENE_E + 0, ENE_E_OFF + 0, ENE_E_OFF + 2, ENE_E + 1, ENE_E_OFF + 1, ENE_E + 2};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const State W0 = prim(i, j);
            const Sp i0 = species(W0, 0), e0 = species(W0, 1);
            const Real Kn_e = std::min(std::sqrt(m_e) * std::pow(e0.T, 1.5) / e0.n, 0.1);
            const Real Kn_i = std::min(std::pow(i0.T, 1.5) / i0.n, 0.1);
            for (int d = 0; d < DIM; ++d) {
                const int di = (d == 0) ? 1 : 0, dj = (d == 1) ? 1 : 0;
                const State WP = prim(i + di, j + dj), WM = prim(i - di, j - dj);
                const Sp iP = species(WP, 0), eP = species(WP, 1), iM = species(WM, 0), eM = species(WM, 1);
                const Real h = dx[d];
                for (int c = 0; c < 6; ++c) {
                    U1(i, j, eneI[c]) += dt * diff(iM.Ptf[c], i0.Ptf[c], iP.Ptf[c], iM.T, i0.T, iP.T, h, Kn_i);
                    U1(i, j, eneE[c]) += dt * diff(eM.Ptf[c], e0.Ptf[c], eP.Ptf[c], mass * eM.T, mass * e0.T,
                                                   mass * eP.T, h, Kn_e);
                }
                for (int c = 0; c < 3; ++c) {
                    U1(i, j, H_I + c) += dt * diff(iM.qvp[c], i0.qvp[c], iP.qvp[c], iM.T, i0.T, iP.T, h, Kn_i);
                    U1(i, j, H_E + c) += dt * diff(eM.qvp[c], e0.qvp[c], eP.qvp[c], mass * eM.T, mass * e0.T,
                                                   mass * eP.T, h, Kn_e);
                }
            }
        }
}

} // namespace r13
