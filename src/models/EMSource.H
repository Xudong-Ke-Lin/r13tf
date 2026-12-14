// Locally implicit electromagnetic source update.
//
// The update is a midpoint (Crank-Nicolson) step: the midpoint state
// "bar" solves a small linear system, and the new state is the reflection
// new = 2*bar - old. The momentum-electric block couples both species and E.
// Pressure and heat flux use the primitive reflection
//     p_new = 2 p_bar - p_old,   Ecal_new = p_new + rho u_new u_new,
//     q_new = 2 q_bar - q_old,   H_new    = q_new + Kq(rho, u_new, p_new),
// for each model.
//
// Symmetric tensors use the order XX, XY, XZ, YY, YZ, ZZ in this file.

#pragma once

#include "../numerics/Dense.H"

namespace r13 {
namespace emsource {

enum { XX = 0, XY = 1, XZ = 2, YY = 3, YZ = 4, ZZ = 5 };

struct Params { Real r_i, r_e, l_r, clight; };

inline Real traceSym(const Real (&a)[6]) { return a[XX] + a[YY] + a[ZZ]; }

inline void symMatVec(const Real (&a)[6], const Real (&v)[3], Real (&av)[3])
{
    av[0] = a[XX] * v[0] + a[XY] * v[1] + a[XZ] * v[2];
    av[1] = a[XY] * v[0] + a[YY] * v[1] + a[YZ] * v[2];
    av[2] = a[XZ] * v[0] + a[YZ] * v[1] + a[ZZ] * v[2];
}

inline void kineticSecondMoment(Real rho, const Real (&u)[3], Real (&Kp)[6])
{
    Kp[XX] = rho * u[0] * u[0];
    Kp[XY] = rho * u[0] * u[1];
    Kp[XZ] = rho * u[0] * u[2];
    Kp[YY] = rho * u[1] * u[1];
    Kp[YZ] = rho * u[1] * u[2];
    Kp[ZZ] = rho * u[2] * u[2];
}

// 0.5 rho |u|^2 u + 0.5 tr(p) u + p.u
inline void kineticThirdMoment(Real rho, const Real (&u)[3], const Real (&p)[6], Real (&Kq)[3])
{
    const Real u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    const Real trp = traceSym(p);
    Real pu[3];
    symMatVec(p, u, pu);
    for (int c = 0; c < 3; ++c) Kq[c] = 0.5 * rho * u2 * u[c] + 0.5 * trp * u[c] + pu[c];
}

inline void pressureRotationBase(const Real (&B)[3], Real (&M)[6][6])
{
    const Real Bx = B[0], By = B[1], Bz = B[2];
    for (auto& r : M) for (auto& x : r) x = 0.0;
    M[0][1] =  2.0 * Bz;  M[0][2] = -2.0 * By;
    M[1][0] = -Bz;  M[1][2] =  Bx;  M[1][3] =  Bz;  M[1][4] = -By;
    M[2][0] =  By;  M[2][1] = -Bx;  M[2][4] =  Bz;  M[2][5] = -By;
    M[3][1] = -2.0 * Bz;  M[3][4] =  2.0 * Bx;
    M[4][1] =  By;  M[4][2] = -Bz;  M[4][3] = -Bx;  M[4][5] =  Bx;
    M[5][2] =  2.0 * By;  M[5][4] = -2.0 * Bx;
}

inline void heatFluxRotationBase(const Real (&B)[3], Real (&M)[3][3])
{
    const Real Bx = B[0], By = B[1], Bz = B[2];
    for (auto& r : M) for (auto& x : r) x = 0.0;
    M[0][1] =  Bz;  M[0][2] = -By;
    M[1][0] = -Bz;  M[1][2] =  Bx;
    M[2][0] =  By;  M[2][1] = -Bx;
}

inline void momentumElectricMatrix(Real rho_i, Real rho_e, const Real (&B)[3], const Params& p, Real (&A)[9][9])
{
    const Real Bx = B[0], By = B[1], Bz = B[2];
    const Real c2 = p.clight * p.clight;
    for (auto& r : A) for (auto& x : r) x = 0.0;
    A[0][1] =  p.r_i * Bz / p.l_r;  A[0][2] = -p.r_i * By / p.l_r;  A[0][6] = p.r_i * rho_i / p.l_r;
    A[1][0] = -p.r_i * Bz / p.l_r;  A[1][2] =  p.r_i * Bx / p.l_r;  A[1][7] = p.r_i * rho_i / p.l_r;
    A[2][0] =  p.r_i * By / p.l_r;  A[2][1] = -p.r_i * Bx / p.l_r;  A[2][8] = p.r_i * rho_i / p.l_r;
    A[3][4] =  p.r_e * Bz / p.l_r;  A[3][5] = -p.r_e * By / p.l_r;  A[3][6] = p.r_e * rho_e / p.l_r;
    A[4][3] = -p.r_e * Bz / p.l_r;  A[4][5] =  p.r_e * Bx / p.l_r;  A[4][7] = p.r_e * rho_e / p.l_r;
    A[5][3] =  p.r_e * By / p.l_r;  A[5][4] = -p.r_e * Bx / p.l_r;  A[5][8] = p.r_e * rho_e / p.l_r;
    A[6][0] = -p.r_i * c2 / p.l_r;  A[6][3] = -p.r_e * c2 / p.l_r;
    A[7][1] = -p.r_i * c2 / p.l_r;  A[7][4] = -p.r_e * c2 / p.l_r;
    A[8][2] = -p.r_i * c2 / p.l_r;  A[8][5] = -p.r_e * c2 / p.l_r;
}

inline void bSource(Real rho, const Real (&u)[3], const Real (&E)[3], const Real (&B)[3], Real (&b)[6])
{
    const Real ux = u[0], uy = u[1], uz = u[2];
    const Real Ex = E[0], Ey = E[1], Ez = E[2];
    const Real Bx = B[0], By = B[1], Bz = B[2];
    b[XX] = rho * 2.0 * (ux * Ex + Bz * ux * uy - By * ux * uz);
    b[XY] = rho * (ux * Ey + uy * Ex + Bz * uy * uy - By * uy * uz - Bz * ux * ux + Bx * ux * uz);
    b[XZ] = rho * (ux * Ez + uz * Ex + Bz * uy * uz + By * ux * ux - By * uz * uz - Bx * ux * uy);
    b[YY] = rho * 2.0 * (uy * Ey + Bx * uy * uz - Bz * ux * uy);
    b[YZ] = rho * (uy * Ez + uz * Ey + By * ux * uy - Bz * ux * uz + Bx * uz * uz - Bx * uy * uy);
    b[ZZ] = rho * 2.0 * (uz * Ez + By * ux * uz - Bx * uy * uz);
}

inline void cSource(const Real (&Ecal)[6], const Real (&Kq)[3], const Real (&E)[3], const Real (&B)[3], Real (&c)[3])
{
    const Real Escalar = 0.5 * traceSym(Ecal);
    Real EE[3];
    symMatVec(Ecal, E, EE);
    c[0] = Escalar * E[0] + EE[0] + B[2] * Kq[1] - B[1] * Kq[2];
    c[1] = Escalar * E[1] + EE[1] + B[0] * Kq[2] - B[2] * Kq[0];
    c[2] = Escalar * E[2] + EE[2] + B[1] * Kq[0] - B[0] * Kq[1];
}

struct MomentumElectricResult {
    Real u_i_bar[3], u_e_bar[3], E_bar[3];
    Real u_i_new[3], u_e_new[3];
    Real Ub_new[9];   // mom_i, mom_e, E
};

// (I - dt/2 A) Ub_bar = Ub_old, Ub_new = 2 Ub_bar - Ub_old.
inline MomentumElectricResult solveMomentumElectricMidpoint(Real rho_i, Real rho_e, const Real (&B)[3],
                                                            const Real (&Ub)[9], Real dt, const Params& p)
{
    Real A[9][9];
    momentumElectricMatrix(rho_i, rho_e, B, p, A);
    Real M[9][9], x[9];
    for (int r = 0; r < 9; ++r) {
        for (int c = 0; c < 9; ++c) M[r][c] = ((r == c) ? 1.0 : 0.0) - 0.5 * dt * A[r][c];
        x[r] = Ub[r];
    }
    luSolve<9>(M, x);
    MomentumElectricResult out;
    for (int r = 0; r < 9; ++r) out.Ub_new[r] = 2.0 * x[r] - Ub[r];
    for (int c = 0; c < 3; ++c) {
        out.u_i_bar[c] = x[c] / rho_i;
        out.u_e_bar[c] = x[3 + c] / rho_e;
        out.E_bar[c] = x[6 + c];
        out.u_i_new[c] = out.Ub_new[c] / rho_i;
        out.u_e_new[c] = out.Ub_new[3 + c] / rho_e;
    }
    return out;
}

struct PressureResult { Real p_bar[6], Ecal_bar[6], p_new[6], Ecal_new[6]; };

inline PressureResult solvePressureMidpoint(const Real (&EcalOld)[6], const Real (&pOld)[6], Real rho,
                                            const Real (&uBar)[3], const Real (&uNew)[3],
                                            const Real (&EBar)[3], const Real (&B)[3],
                                            Real r, Real dt, Real l_r)
{
    const Real halfDt = 0.5 * dt;
    const Real fac = r / l_r;
    Real KpBar[6], Mb[6][6], b[6];
    kineticSecondMoment(rho, uBar, KpBar);
    pressureRotationBase(B, Mb);
    bSource(rho, uBar, EBar, B, b);
    Real M[6][6], x[6];
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) M[i][j] = ((i == j) ? 1.0 : 0.0) - halfDt * (fac * Mb[i][j]);
        x[i] = EcalOld[i] + halfDt * fac * b[i] - KpBar[i];
    }
    luSolve<6>(M, x);
    PressureResult out;
    Real KpNew[6];
    kineticSecondMoment(rho, uNew, KpNew);
    for (int i = 0; i < 6; ++i) {
        out.p_bar[i] = x[i];
        out.Ecal_bar[i] = x[i] + KpBar[i];
        out.p_new[i] = 2.0 * x[i] - pOld[i];
        out.Ecal_new[i] = out.p_new[i] + KpNew[i];
    }
    return out;
}

inline void solveHeatFluxMidpoint(const Real (&HOld)[3], const Real (&qOld)[3], Real rho,
                                  const Real (&uBar)[3], const Real (&uNew)[3],
                                  const Real (&EBar)[3], const Real (&B)[3],
                                  const Real (&pBar)[6], const Real (&pNew)[6], const Real (&EcalBar)[6],
                                  Real r, Real dt, Real l_r, Real (&HNew)[3])
{
    const Real halfDt = 0.5 * dt;
    const Real fac = r / l_r;
    Real KqBar[3], Mc[3][3], c[3];
    kineticThirdMoment(rho, uBar, pBar, KqBar);
    heatFluxRotationBase(B, Mc);
    cSource(EcalBar, KqBar, EBar, B, c);
    Real M[3][3], x[3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) M[i][j] = ((i == j) ? 1.0 : 0.0) - halfDt * (fac * Mc[i][j]);
        x[i] = HOld[i] + halfDt * fac * c[i] - KqBar[i];
    }
    luSolve<3>(M, x);
    Real KqNew[3];
    kineticThirdMoment(rho, uNew, pNew, KqNew);
    for (int i = 0; i < 3; ++i) HNew[i] = (2.0 * x[i] - qOld[i]) + KqNew[i];
}

} // namespace emsource
} // namespace r13
