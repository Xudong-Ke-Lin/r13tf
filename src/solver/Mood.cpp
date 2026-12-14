#include "Mood.H"
#include "../numerics/Dense.H"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace r13 {

namespace {
[[noreturn]] void fail(const std::string& m) { std::cerr << m << std::endl; std::exit(1); }
}

MoodFallback::MoodFallback(const Inputs& in, const Model& model) : m_model(model)
{
    in.query("sim.moodLambdaMin", m_lambdaMin);
    in.query("sim.moodQhatMax", m_qhatMax);
    in.query("sim.moodMaxPasses", m_maxPasses);
    in.query("sim.moodVerbose", m_verbose);
    in.query("sim.moodFlux", m_flux);
    in.query("sim.moodSpeedQ", m_speedQ);
    in.query("sim.moodSpeedFactor", m_speedFactor);
    if (m_flux != "rusanov" && m_flux != "force") fail("sim.moodFlux must be rusanov or force");

    const std::vector<std::string>& names = model.names();
    const std::string sp[2] = {"e", "i"};
    const std::string pc[6] = {"xx", "yy", "zz", "xy", "yz", "xz"};
    const std::string qc[3] = {"x", "y", "z"};
    for (int n = 0; n < static_cast<int>(names.size()); ++n) {
        const std::string& v = names[n];
        for (int s = 0; s < 2; ++s) {
            if (v == "rho_" + sp[s]) m_rho[s] = n;
            for (int c = 0; c < 6; ++c)
                if (v == "p_" + sp[s] + "_" + pc[c]) m_P[s][c] = n;
            for (int c = 0; c < 3; ++c) {
                if (v == "q_" + sp[s] + "_" + qc[c]) m_Q[s][c] = n;
                if (v == "u_" + sp[s] + "_" + qc[c]) m_U[s][c] = n;
            }
        }
        if (v == "B_x") m_mag = n;
    }
    if (m_flux == "rusanov") {
        if (m_mag < 0) fail("sim.moodFlux = rusanov: variable B_x not found");
        for (int s = 0; s < 2; ++s)
            for (int c = 0; c < 3; ++c)
                if (m_U[s][c] < 0) fail("sim.moodFlux = rusanov: variable u_" + sp[s] + "_" + qc[c] + " not found");
    }
    for (int s = 0; s < 2; ++s) {
        if (m_rho[s] < 0) fail("sim.moodFallback: variable rho_" + sp[s] + " not found");
        for (int c = 0; c < 6; ++c)
            if (m_P[s][c] < 0)
                fail("sim.moodFallback: variable p_" + sp[s] + "_" + pc[c] + " not found (needs a pressure-tensor model)");
        if (m_qhatMax > 0.0 || (m_flux == "rusanov" && m_speedQ))
            for (int c = 0; c < 3; ++c)
                if (m_Q[s][c] < 0)
                    fail("sim.moodFallback: variable q_" + sp[s] + "_" + qc[c] +
                         " not found (needed by moodQhatMax or moodSpeedQ)");
    }
    std::cout << "MOOD fallback: moodLambdaMin = " << m_lambdaMin << ", moodQhatMax = " << m_qhatMax
              << ", moodMaxPasses = " << m_maxPasses << ", moodFlux = " << m_flux << ", moodSpeedQ = " << m_speedQ
              << ", moodSpeedFactor = " << m_speedFactor << "\n";
}

bool MoodFallback::admissible(const State& cons, Real lambdaMin, bool checkQhat) const
{
    State prim = cons;
    m_model.consToPrim(prim);
    for (int s = 0; s < 2; ++s) {
        const Real rho = prim(m_rho[s]);
        if (!std::isfinite(rho) || rho <= 0.0) return false;
        Real P[3][3];
        P[0][0] = prim(m_P[s][0]);
        P[1][1] = prim(m_P[s][1]);
        P[2][2] = prim(m_P[s][2]);
        P[0][1] = P[1][0] = prim(m_P[s][3]);
        P[1][2] = P[2][1] = prim(m_P[s][4]);
        P[0][2] = P[2][0] = prim(m_P[s][5]);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                if (!std::isfinite(P[a][b])) return false;
        const Real tr3 = (P[0][0] + P[1][1] + P[2][2]) / 3.0;
        if (!(tr3 > 0.0)) return false;
        Real lam[3], V[3][3];
        symEig3(P, lam, V);
        if (!(lam[0] > lambdaMin * tr3)) return false;
        if (checkQhat && m_qhatMax > 0.0) {
            const Real qx = prim(m_Q[s][0]), qy = prim(m_Q[s][1]), qz = prim(m_Q[s][2]);
            const Real q = std::sqrt(qx * qx + qy * qy + qz * qz);
            const Real qhat = q / (tr3 * std::sqrt(tr3 / rho));
            if (!(qhat <= m_qhatMax)) return false;
        }
    }
    return true;
}

// Local Lax-Friedrichs speed of species s in direction d that keeps the
// half states U -+ F_d(U)/s realisable for the Grad 13-moment flux
// (WENOHLLCIMEX::speciesSpeed): |u_d| + max(h + sqrt(h^2 + P_dd/rho),
// sqrt(3 lambda_max/rho)) with h = kappa/(2 lambda_min) and
// kappa = 2/5 (2|q_d| + |q|), kappa = 0 if sim.moodSpeedQ = 0.
Real MoodFallback::speciesSpeed(const State& prim, int s, int d) const
{
    const Real rho = prim(m_rho[s]);
    Real P[3][3];
    P[0][0] = prim(m_P[s][0]);
    P[1][1] = prim(m_P[s][1]);
    P[2][2] = prim(m_P[s][2]);
    P[0][1] = P[1][0] = prim(m_P[s][3]);
    P[1][2] = P[2][1] = prim(m_P[s][4]);
    P[0][2] = P[2][0] = prim(m_P[s][5]);
    bool finite = true;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) finite = finite && std::isfinite(P[a][b]);
    if (!(rho > 0.0) || !finite) return std::numeric_limits<Real>::infinity();
    Real lam[3], V[3][3];
    symEig3(P, lam, V);
    const Real lambdaMin = lam[0], lambdaMax = lam[2];
    if (!(lambdaMin > 0.0)) return std::numeric_limits<Real>::infinity();
    const Real ud = std::abs(prim(m_U[s][d]));
    const Real Pdd = P[d][d];
    Real kappa = 0.0;
    if (m_speedQ) {
        const Real qx = prim(m_Q[s][0]), qy = prim(m_Q[s][1]), qz = prim(m_Q[s][2]);
        const Real qd = prim(m_Q[s][d]);
        const Real q = std::sqrt(qx * qx + qy * qy + qz * qz);
        kappa = 0.4 * (2.0 * std::abs(qd) + q);
    }
    const Real h = 0.5 * kappa / lambdaMin;
    const Real cRealisable = h + std::sqrt(h * h + Pdd / rho);
    const Real cWave = std::sqrt(3.0 * lambdaMax / rho);
    return ud + std::max(cRealisable, cWave);
}

Real MoodFallback::rusanovFlux(const State& UL, const State& UR, int d, Real cap, State& F) const
{
    State primL = UL, primR = UR;
    m_model.consToPrim(primL);
    m_model.consToPrim(primR);
    State FL, FR;
    m_model.physicalFlux(primL, d, FL);
    m_model.physicalFlux(primR, d, FR);
    Real speed = 0.0;
    for (int s = 0; s < 2; ++s) {
        speed = std::max(speed, speciesSpeed(primL, s, d));
        speed = std::max(speed, speciesSpeed(primR, s, d));
    }
    speed *= m_speedFactor;
    const Real used = (cap > 0.0) ? std::min(speed, cap) : speed;
    for (int n = 0; n < m_model.nCons(); ++n) {
        if (n >= m_mag) continue;
        F(n) = 0.5 * (FL(n) + FR(n)) - 0.5 * used * (UR(n) - UL(n));
    }
    return speed;
}

void MoodFallback::apply(const Field& U, Field& U1, std::vector<Real> (&flux)[2], const Geometry& g, Real dt,
                         Real time) const
{
    const int nx = g.n[0], ny = g.n[1];
    const int nc = m_model.nCons();
    const std::vector<int>& upd = m_model.updatedVars();
    // Flags of the valid cells with one ghost layer (filled periodically).
    const int gy = (DIM == 2) ? 1 : 0;
    const int FX = nx + 2;
    std::vector<char> flag(static_cast<std::size_t>(FX) * (ny + 2 * gy), 0);
    auto fl = [&](int i, int j) -> char& { return flag[static_cast<std::size_t>(j + gy) * FX + (i + 1)]; };
    auto cellState = [&](const Field& f, int i, int j) {
        State S;
        const Real* c = f.cell(i, j);
        for (int n = 0; n < nc; ++n) S(n) = c[n];
        return S;
    };

    long nFlagged = 0;
    int nPasses = 0;
    Real maxCourant = 0.0;
    long nCapped = 0;

    for (int pass = 0; pass < m_maxPasses; ++pass) {
        // Detection on the current candidate.
        long nNew = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (fl(i, j) != 0) continue;
                if (!admissible(cellState(U1, i, j), m_lambdaMin, true)) { fl(i, j) = 1; ++nNew; }
            }
        if (nNew == 0) break;
        nFlagged += nNew;
        nPasses = pass + 1;
        // Ghost flags: periodic copies, zero at physical boundaries.
        for (int j = 0; j < ny; ++j) {
            fl(-1, j) = g.periodic[0] ? fl(nx - 1, j) : 0;
            fl(nx, j) = g.periodic[0] ? fl(0, j) : 0;
        }
        if (DIM == 2)
            for (int i = 0; i < nx; ++i) {
                fl(i, -1) = g.periodic[1] ? fl(i, ny - 1) : 0;
                fl(i, ny) = g.periodic[1] ? fl(i, 0) : 0;
            }

        // First-order fluxes on every face of a flagged cell.
        for (int d = 0; d < DIM; ++d) {
            const int ex = (d == 0) ? 1 : 0, ey = (d == 1) ? 1 : 0;
            const int fx = nx + ex, fy = ny + ey;
            for (int j = 0; j < fy; ++j)
                for (int i = 0; i < fx; ++i) {
                    // Face (i, j) lies between cell (i, j) - e_d and cell (i, j). Either
                    // may be a ghost cell, whose flag is in the ghost layer.
                    if (fl(i, j) == 0 && fl(i - ex, j - ey) == 0) continue;
                    const State UL = cellState(U, i - ex, j - ey);
                    const State UR = cellState(U, i, j);
                    State F;
                    Real* face = &flux[d][(static_cast<std::size_t>(j) * fx + i) * nc];
                    for (int n = 0; n < nc; ++n) F(n) = face[n];
                    if (m_flux == "rusanov") {
                        const Real cap = g.dx[d] / (DIM * dt);
                        const Real speed = rusanovFlux(UL, UR, d, cap, F);
                        maxCourant = std::max(maxCourant, speed * dt / g.dx[d]);
                        if (speed > cap) ++nCapped;
                    } else {
                        m_model.numericalFlux(UL, UR, d, dt, g.dx, F);
                    }
                    for (int n = 0; n < nc; ++n) face[n] = F(n);
                }
        }

        // Recompute every cell that touches such a face: U1 = U + sum of face contributions.
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                bool touched = fl(i, j) || fl(i - 1, j) || fl(i + 1, j);
                if (DIM == 2) touched = touched || fl(i, j - 1) || fl(i, j + 1);
                if (!touched) continue;
                Real* u1 = U1.cell(i, j);
                const Real* u = U.cell(i, j);
                for (int n = 0; n < nc; ++n) u1[n] = u[n];
                for (int d = 0; d < DIM; ++d) {
                    const int ex = (d == 0) ? 1 : 0, ey = (d == 1) ? 1 : 0;
                    const int fx = nx + ex;
                    const Real* FL = &flux[d][(static_cast<std::size_t>(j) * fx + i) * nc];
                    const Real* FR = &flux[d][(static_cast<std::size_t>(j + ey) * fx + i + ex) * nc];
                    const Real dtdx = dt / g.dx[d];
                    for (int n : upd) u1[n] += dtdx * (FL[n] - FR[n]);
                }
            }
    }

    if (nFlagged == 0 || !m_verbose) return;

    // Counts after the fallback: candidate below the trigger, candidate not
    // realisable, stage input already not realisable.
    long belowTrigger = 0, nonRealisable = 0, inputNonReal = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const State c1 = cellState(U1, i, j), c0 = cellState(U, i, j);
            if (!admissible(c1, m_lambdaMin, true)) ++belowTrigger;
            if (!admissible(c1, 0.0, false)) ++nonRealisable;
            if (!admissible(c0, 0.0, false)) ++inputNonReal;
        }
    std::cout << "MOOD t = " << time << " fallback cells = " << nFlagged << " of " << g.ncells()
              << " passes = " << nPasses << " below trigger = " << belowTrigger
              << " non-realisable = " << nonRealisable << " input non-realisable = " << inputNonReal;
    if (m_flux == "rusanov") std::cout << " max Courant = " << maxCourant << " capped face evaluations = " << nCapped;
    std::cout << "\n";
}

} // namespace r13
