#include "Solver.H"

#include "../io/Plotfile.H"
#include "../models/ModelFactory.H"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace r13 {

namespace {

[[noreturn]] void fail(const std::string& msg)
{
    std::cerr << msg << std::endl;
    std::exit(1);
}

// WENO3 value at the right face of the middle cell of (a, b, c), as
// RiccardoWENO::Weno1 for degree 1 (the "Ul" branch with stencil a=U_{i-2}).
inline Real wenoLeftState(Real a, Real b, Real c, Real eps, int q)
{
    const Real b0 = (-a + b) * (-a + b), b1 = (-b + c) * (-b + c);
    Real w0 = (1.0 / 3.0) / std::pow(eps + b0, q);
    Real w1 = (2.0 / 3.0) / std::pow(eps + b1, q);
    const Real sum = w0 + w1;
    w0 /= sum;
    w1 /= sum;
    const Real up0 = (-1.0 * a + 3.0 * b) / 2.0;
    const Real up1 = (1.0 * b + 1.0 * c) / 2.0;
    return w0 * up0 + w1 * up1;
}

// WENO3 value at the left face of the middle cell of (a, b, c) ("Ur" branch).
inline Real wenoRightState(Real a, Real b, Real c, Real eps, int q)
{
    const Real b0 = (-a + b) * (-a + b), b1 = (-b + c) * (-b + c);
    Real w0 = (2.0 / 3.0) / std::pow(eps + b0, q);
    Real w1 = (1.0 / 3.0) / std::pow(eps + b1, q);
    const Real sum = w0 + w1;
    w0 /= sum;
    w1 /= sum;
    const Real up0 = (1.0 * a + 1.0 * b) / 2.0;
    const Real up1 = (3.0 * b - 1.0 * c) / 2.0;
    return w0 * up0 + w1 * up1;
}

// PiecewiseLinear slope of the middle cell of (uL, uC, uR): xi(r) times the
// centred difference, with r = dl/dr and xi(r) = min(2r/(1+r), 2/(1+r)) for r > 0.
// This reduces to minmod when both differences have magnitude at least Tol.
// Smaller differences are guarded only in the ratio. The centred difference uses the original values.
inline Real muscGrad(Real uL, Real uC, Real uR)
{
    auto sgn = [](Real x) { return (x >= 0) ? 1.0 : -1.0; };
    const Real Tol = 1.e-10;
    Real dl = uC - uL, dr = uR - uC;
    dl = (std::abs(dl) < Tol) ? Tol * sgn(dl) : dl;
    dr = (std::abs(dr) < Tol) ? Tol * sgn(dr) : dr;
    const Real r = dl / dr;
    Real lim = 0.0;
    if (r > 0.0) lim = std::min(2.0 * r / (1.0 + r), 2.0 * 1.0 / (1.0 + r));
    return lim * 0.5 * (uR - uL);
}

std::string stepName(const std::string& root, int step)
{
    std::ostringstream os;
    os << root << std::setw(5) << std::setfill('0') << step;
    return os.str();
}

} // namespace

Solver::Solver(const Inputs& in) : m_in(in)
{
    // Geometry
    std::vector<double> lo, hi;
    std::vector<int> ncell, per;
    in.getArr("geometry.prob_lo", lo);
    in.getArr("geometry.prob_hi", hi);
    in.getArr("amr.n_cell", ncell);
    in.getArr("geometry.is_periodic", per);
    for (int d = 0; d < DIM; ++d) {
        if (static_cast<int>(lo.size()) <= d || static_cast<int>(hi.size()) <= d ||
            static_cast<int>(ncell.size()) <= d || static_cast<int>(per.size()) <= d)
            fail("geometry and amr.n_cell need one entry per dimension");
        m_geom.lo[d] = lo[d];
        m_geom.hi[d] = hi[d];
        m_geom.n[d] = ncell[d];
        m_geom.periodic[d] = (per[d] != 0);
        m_geom.dx[d] = (m_geom.hi[d] - m_geom.lo[d]) / static_cast<Real>(m_geom.n[d]);
    }
    if (DIM == 1) { m_geom.n[1] = 1; m_geom.lo[1] = 0.0; m_geom.hi[1] = 1.0; m_geom.dx[1] = 1.0; }

    int maxLevel = 0;
    in.query("amr.max_level", maxLevel);
    if (maxLevel != 0) fail("amr.max_level > 0: mesh refinement is not part of this code");
    int nMat = 1;
    in.query("mat.totalNumberOfMaterials", nMat);
    if (nMat != 1) fail("only one material is supported");

    m_model = makeModel(in);
    readParameters();
    setBoundaryConditions();

    m_U.define(m_geom, m_model->nCons(), m_nGhost);
    m_init = std::make_unique<InitialData>(in, m_geom);
    std::string restart;
    if (in.query("amr.restart_from_plotfile", restart) && !restart.empty()) {
        std::vector<std::string> consNames(m_model->names().begin(), m_model->names().begin() + m_model->nCons());
        readPlotfile(restart, m_geom, consNames, m_U, m_time, m_step);
        std::cout << "Restart from " << restart << " at step " << m_step << ", t = "
                  << std::setprecision(17) << m_time << std::setprecision(6) << "\n";
    } else {
        m_init->fill(*m_model, m_U);
    }

    std::cout << "Model " << m_model->name() << ", " << DIM << "D, " << m_geom.n[0];
    if (DIM == 2) std::cout << " x " << m_geom.n[1];
    std::cout << " cells, flux method " << m_fluxMethod << " (" << m_reconstruction << "), RK" << m_RK
              << ", effective CFL " << m_cflEff << ", divClean " << m_model->divClean()
              << ", implicit Maxwell " << (m_model->implicitMaxwell() ? "yes" : "no") << "\n";
}

void Solver::readParameters()
{
    const Inputs& in = m_in;
    int nSharp = 0;
    in.query("mat.numberOfSharpMaterials", nSharp);
    const std::string pre = (nSharp > 0) ? "mat.sharp" : "mat.diffuse";
    in.get(pre + "fluxMethod", m_fluxMethod);
    in.get(pre + "fluxMethodReconstruction", m_reconstruction);

    if (m_fluxMethod == "WENOHLLCIMEX" || m_fluxMethod == "HLLCUnsplitIMEX") m_isIMEX = true;
    else if (m_fluxMethod == "HLLCUnsplit") m_isIMEX = false;
    else fail("flux method " + m_fluxMethod + " is not supported");
    if (m_fluxMethod == "WENOHLLCIMEX") {
        int moodFallback = 0;
        in.query("sim.moodFallback", moodFallback);
        if (moodFallback) m_mood = std::make_unique<MoodFallback>(in, *m_model);
    }

    if (m_reconstruction == "RiccardoWENO") {
        int r = 2, useChar = 0, muscl = 0;
        in.query("WENO.degreePolyn", r);
        in.query("WENO.weightExponent", m_wenoQ);
        in.query("WENO.weightEpsilon", m_wenoEps);
        in.query("WENO.useCharacteristics", useChar);
        in.query("WENO.useMUSCLinstead", muscl);
        if (r != 1) fail("only WENO.degreePolyn = 1 (third-order WENO) is implemented");
        if (useChar || muscl) fail("WENO.useCharacteristics and WENO.useMUSCLinstead are not supported");
    } else if (m_reconstruction != "PiecewiseLinear") {
        fail("reconstruction " + m_reconstruction + " is not supported");
    }

    in.get("adv.cfl", m_cfl);
    in.get("adv.stop_time", m_stopTime);
    in.get("adv.max_step", m_maxStep);
    int reflux = 0;
    in.query("adv.do_reflux", reflux);
    in.get("swi.RK", m_RK);
    int rkimex = 0;
    in.query("swi.useRKIMEX", rkimex);
    if (rkimex) fail("swi.useRKIMEX = 1 is not part of this release");
    if (m_RK < 1 || m_RK > 3) fail("swi.RK must be 1, 2 or 3");
    int b = 0;
    if (in.query("swi.noSourceTerm", b)) m_noSourceTerm = (b != 0);
    b = 0;
    if (in.query("swi.useSourceSubCycling", b)) m_useSourceSubCycling = (b != 0);
    in.query("sim.FIXEDTIMESTEP", m_fixedTimeStep);
    in.query("sim.projStep", m_projStep);
    in.query("sim.projWallConsistent", m_projWallConsistent);
    in.query("amr.v_advance", m_verbose);
    m_verbose = std::max(m_verbose, 1);

    // CFL factor for the two-fluid classes.
    std::string sharpProblem, diffuseProblem, numericalFlux = "None";
    in.query("mat.sharpProblem", sharpProblem);
    in.query("mat.diffuseProblem", diffuseProblem);
    in.query("mat.numericalFlux", numericalFlux);
    m_cflEff = m_cfl;
    if (sharpProblem.find("TwoFluid") != std::string::npos || diffuseProblem.find("TwoFluid") != std::string::npos) {
        if (numericalFlux == "FORCEalpha") m_cflEff *= (DIM == 1) ? 0.6 : 0.399;
        else if (DIM == 2) m_cflEff *= 0.5;
    }

    in.query("amr.plot_file", m_plotFile);
    in.query("amr.plot_int", m_plotInt);
    in.query("amr.plot_per", m_plotPer);
    b = 1;
    if (in.query("amr.plot_files_output", b)) m_plotFilesOutput = (b != 0);
}

void Solver::setBoundaryConditions()
{
    std::vector<int> lowB, highB;
    m_in.getArr("bnd.lowBoundary", lowB);
    m_in.getArr("bnd.highBoundary", highB);
    const int nc = m_model->nCons();
    m_bc.bc.assign(nc, {});
    for (int n = 0; n < nc; ++n)
        for (int d = 0; d < 2; ++d)
            for (int side = 0; side < 2; ++side) m_bc.bc[n][d][side] = BCType::FOExtrap;
    for (int d = 0; d < DIM; ++d) {
        for (int side = 0; side < 2; ++side) {
            const int t = (side == 0) ? lowB[d] : highB[d];
            for (int n = 0; n < nc; ++n) {
                BCType bt;
                if (m_geom.periodic[d]) bt = BCType::IntDir;
                else if (t == 1) bt = m_model->isOddReflection(n, d) ? BCType::ReflectOdd : BCType::ReflectEven;
                else if (t == 0) bt = BCType::FOExtrap;
                else fail("bnd value " + std::to_string(t) + " in a non-periodic direction is not supported");
                m_bc.bc[n][d][side] = bt;
            }
        }
    }
}

LinBC Solver::linBC(BCType t, bool periodic) const
{
    if (periodic) return LinBC::Periodic;
    // setDomainBCsVectors: foextrap/hoextrap/reflect_even -> Neumann, reflect_odd -> reflect_odd.
    return (t == BCType::ReflectOdd) ? LinBC::Odd : LinBC::Neumann;
}

// ---------------------------------------------------------------------------

void Solver::estimateTimeStep()
{
    const Real* dx = m_geom.dx;
    const int nc = m_model->nCons();
    Real dtEst = 1e20, dtSource = 1e20;
#ifdef _OPENMP
#pragma omp parallel for reduction(min : dtEst, dtSource) schedule(static)
#endif
    for (int j = 0; j < m_geom.n[1]; ++j)
        for (int i = 0; i < m_geom.n[0]; ++i) {
            State S;
            const Real* c = m_U.cell(i, j);
            for (int n = 0; n < nc; ++n) S(n) = c[n];
            dtEst = std::min(dtEst, m_model->timeStep(S, dx));
            if (m_useSourceSubCycling) dtSource = std::min(dtSource, std::abs(m_model->sourceTimeStep(S, dx)));
        }
    if (dtEst < 1e-12) fail("Time step too small: " + std::to_string(dtEst));
    dtEst *= m_cflEff;
    long nSub = static_cast<long>(dtEst / dtSource) + 1;
    nSub = std::min<long>(nSub, 5000);
    if (nSub < 1) nSub = 1;
    m_nSub = static_cast<int>(nSub);
    if (m_fixedTimeStep > 0.0) dtEst = std::min(dtEst, m_fixedTimeStep);
    const Real eps = 0.001 * dtEst;
    if (m_stopTime >= 0.0 && (m_time + dtEst) > (m_stopTime - eps)) dtEst = m_stopTime - m_time;
    m_dt = dtEst;
}

void Solver::advance(Real dt)
{
    const std::string& divClean = m_model->divClean();
    const bool projectNow = (m_step != 0) && (m_step % m_projStep == 0);
    if (!m_noSourceTerm) {
        emSourceUpdate(0.5 * dt);
        for (int s = 0; s < m_nSub; ++s) {
            if (m_model->hasRegularisation()) regularisationSubStep(0.5 * dt / static_cast<Real>(m_nSub));
            if (m_model->hasResistive()) resistiveSubStep(0.5 * dt / static_cast<Real>(m_nSub));
        }
    }
    rkAdvance(dt);
    if (m_isIMEX && divClean == "projectionPoisson" && projectNow) projectPoisson1D();
    if (!m_noSourceTerm) {
        emSourceUpdate(0.5 * dt);
        for (int s = 0; s < m_nSub; ++s) {
            if (m_model->hasRegularisation()) regularisationSubStep(0.5 * dt / static_cast<Real>(m_nSub));
            if (m_model->hasResistive()) resistiveSubStep(0.5 * dt / static_cast<Real>(m_nSub));
        }
    }
    if (m_isIMEX && (divClean == "projection" || divClean == "projectionNotGOL") && projectNow) projectNotGOL();
}

void Solver::rkAdvance(Real dt)
{
    Field U0 = m_U;
    fillGhosts(U0);
    Field Unew = U0;
    hyperbolicUpdate(U0, Unew, dt);                  // U^(1) = U^n + dt L(U^n)
    if (m_RK >= 2) {
        Field S1 = Unew;
        fillGhosts(S1);
        Field U2 = S1;
        hyperbolicUpdate(S1, U2, dt);
        if (m_RK == 2) {
            Unew.linearCombination(1.0 / 2.0, U0, 1.0 / 2.0, U2);
        } else {
            Unew.linearCombination(3.0 / 4.0, U0, 1.0 / 4.0, U2);
            S1 = Unew;
            fillGhosts(S1);
            U2 = S1;
            hyperbolicUpdate(S1, U2, dt);
            Unew.linearCombination(1.0 / 3.0, U0, 2.0 / 3.0, U2);
        }
    }
    if (m_isIMEX) implicitMaxwell(U0, Unew, dt);
    m_U.copyValid(Unew, 0, m_model->nCons());
}

void Solver::reconstructFace(const Field& U, int i, int j, int d, State& UL, State& UR) const
{
    const int di = (d == 0) ? 1 : 0, dj = (d == 1) ? 1 : 0;
    const Real* cm2 = U.cell(i - 2 * di, j - 2 * dj);
    const Real* cm1 = U.cell(i - di, j - dj);
    const Real* c0 = U.cell(i, j);
    const Real* cp1 = U.cell(i + di, j + dj);
    const bool weno = (m_reconstruction == "RiccardoWENO");
    for (int n : m_model->reconVars()) {
        if (weno) {
            UL(n) = wenoLeftState(cm2[n], cm1[n], c0[n], m_wenoEps, m_wenoQ);
            UR(n) = wenoRightState(cm1[n], c0[n], cp1[n], m_wenoEps, m_wenoQ);
        } else {
            UL(n) = cm1[n] + 0.5 * muscGrad(cm2[n], cm1[n], c0[n]);
            UR(n) = c0[n] - 0.5 * muscGrad(cm1[n], c0[n], cp1[n]);
        }
    }
}

void Solver::hyperbolicUpdate(const Field& U0, Field& U1, Real dt)
{
    const int nc = m_model->nCons();
    const int nx = m_geom.n[0], ny = m_geom.n[1];
    const std::vector<int>& upd = m_model->updatedVars();
    // Face fluxes per direction. They are kept for the first-order fallback,
    // which replaces some of them after the high-order update.
    std::vector<Real> fluxes[2];
    for (int d = 0; d < DIM; ++d) {
        const int fx = nx + (d == 0 ? 1 : 0), fy = ny + (d == 1 ? 1 : 0);
        std::vector<Real>& flux = fluxes[d];
        flux.assign(static_cast<std::size_t>(fx) * fy * nc, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int j = 0; j < fy; ++j)
            for (int i = 0; i < fx; ++i) {
                State UL, UR, F;
                reconstructFace(U0, i, j, d, UL, UR);
                m_model->numericalFlux(UL, UR, d, dt, m_geom.dx, F);
                std::copy(F.v.begin(), F.v.begin() + nc, &flux[(static_cast<std::size_t>(j) * fx + i) * nc]);
            }
        const Real dtdx = dt / m_geom.dx[d];
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const Real* FL = &flux[(static_cast<std::size_t>(j) * fx + i) * nc];
                const Real* FR = &flux[(static_cast<std::size_t>(j + (d == 1)) * fx + i + (d == 0)) * nc];
                Real* u1 = U1.cell(i, j);
                for (int n : upd) u1[n] += dtdx * (FL[n] - FR[n]);
            }
        if (!m_mood) std::vector<Real>().swap(flux);
    }
    if (m_mood) m_mood->apply(U0, U1, fluxes, m_geom, dt, m_time);
}

void Solver::emSourceUpdate(Real dt)
{
    const int nc = m_model->nCons();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < m_geom.n[1]; ++j)
        for (int i = 0; i < m_geom.n[0]; ++i) {
            State S;
            Real* c = m_U.cell(i, j);
            for (int n = 0; n < nc; ++n) S(n) = c[n];
            m_model->addSourceTerms(S, dt);
            for (int n = 0; n < nc; ++n) c[n] = S(n);
        }
}

void Solver::regularisationSubStep(Real dt)
{
    Field U0 = m_U;
    fillGhosts(U0);
    Field U1 = U0;
    m_model->regularisationUpdate(U0, dt, m_geom.dx, U1);
    m_U.copyValid(U1, 0, m_model->nCons());
}

void Solver::resistiveSubStep(Real dt)
{
    Field U0 = m_U;
    fillGhosts(U0);
    m_model->resistiveUpdate(U0, dt, m_geom.dx, m_U);
}

// ---------------------------------------------------------------------------
// Implicit Maxwell step (MaxwellIMFluidEX::implicitSystemUpdate)

void Solver::implicitMaxwell(const Field& Un, Field& Unew, Real dt)
{
    if (!m_model->implicitMaxwell()) fail("set solveMaxwellImplicit to 1 for implicit Maxwell solver");
    const int MAG = m_model->MAG, ELEC = m_model->ELEC;
    const Real c = m_model->clight();
    const Real* dx = m_geom.dx;
    const int nx = m_geom.n[0], ny = m_geom.n[1];
    Field U0 = Un;
    fillGhosts(U0);
    const Field UStar = U0;

    // Right-hand sides (computeRhsBSys).
    std::vector<std::vector<Real>> rhs(3, std::vector<Real>(static_cast<std::size_t>(nx) * ny));
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            Real r[3] = {UStar(i, j, MAG), UStar(i, j, MAG + 1), UStar(i, j, MAG + 2)};
            for (int d = 0; d < DIM; ++d) {
                const int xd = d, yd = (1 + d) % 3, zd = (2 + d) % 3;
                const int di = (d == 0), dj = (d == 1);
                auto cd = [&](int n) { return (UStar(i + di, j + dj, n) - UStar(i - di, j - dj, n)) / (2.0 * dx[d]); };
                auto c2 = [&](int n) {
                    return 1.0 / (dx[d] * dx[d]) * (UStar(i + di, j + dj, n) - 2.0 * UStar(i, j, n) + UStar(i - di, j - dj, n));
                };
                const Real dxEy = cd(ELEC + yd), dxEz = cd(ELEC + zd);
                const Real dxdxBx = c2(MAG + xd), dxdxBy = c2(MAG + yd), dxdxBz = c2(MAG + zd);
                r[xd] += 0.25 * c * c * dt * dt * dxdxBx;
                r[yd] += 0.25 * c * c * dt * dt * dxdxBy + dt * dxEz;
                r[zd] += 0.25 * c * c * dt * dt * dxdxBz - dt * dxEy;
            }
            for (int k = 0; k < 3; ++k) rhs[k][i + static_cast<std::size_t>(nx) * j] = r[k];
        }

    // (I - beta Lap) B = rhs for each component.
    const Real beta = 0.5 * 0.5 * c * c * dt * dt;
    std::vector<Real> sol;
    for (int k = 0; k < 3; ++k) {
        EllipticBC ebc;
        for (int d = 0; d < 2; ++d) {
            const bool per = (d < DIM) ? m_geom.periodic[d] : true;
            ebc.lo[d] = linBC(m_bc.get(MAG + k, d, 0), per);
            ebc.hi[d] = linBC(m_bc.get(MAG + k, d, 1), per);
        }
        solveElliptic(m_geom, ebc, 1.0, beta, rhs[k], sol);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) U0(i, j, MAG + k) = sol[i + static_cast<std::size_t>(nx) * j];
    }
    fillGhosts(U0);

    // E^{n+1} = E^n + dt/2 c^2 (curl B^{n+1} + curl B^n) (computeImexESys).
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            for (int d = 0; d < DIM; ++d) {
                const int yd = (1 + d) % 3, zd = (2 + d) % 3;
                const int di = (d == 0), dj = (d == 1);
                auto cdN = [&](int n) { return (U0(i + di, j + dj, n) - U0(i - di, j - dj, n)) / (2.0 * dx[d]); };
                auto cdO = [&](int n) { return (UStar(i + di, j + dj, n) - UStar(i - di, j - dj, n)) / (2.0 * dx[d]); };
                const Real dxBy = cdN(MAG + yd), dxBz = cdN(MAG + zd);
                const Real dxByOld = cdO(MAG + yd), dxBzOld = cdO(MAG + zd);
                U0(i, j, ELEC + yd) += -0.5 * dt * c * c * dxBz - 0.5 * dt * c * c * dxBzOld;
                U0(i, j, ELEC + zd) += +0.5 * dt * c * c * dxBy + 0.5 * dt * c * c * dxByOld;
            }
    Unew.copyValid(U0, MAG, 6);
}

// ---------------------------------------------------------------------------
// Divergence projection (MaxwellIMFluidEX::cleanDivEError)

void Solver::projectNotGOL()
{
    const int ELEC = m_model->ELEC;
    const int nx = m_geom.n[0], ny = m_geom.n[1];
    const Real* dx = m_geom.dx;
    Field U0 = m_U;
    fillGhosts(U0);

    // Boundary type of the Poisson problem in each direction, decided by the
    // E components on the low face (lo and hi are set together).
    EllipticBC ebc;
    bool dirichlet[2] = {false, false};
    for (int d = 0; d < 2; ++d) {
        if (d >= DIM || m_geom.periodic[d]) { ebc.lo[d] = ebc.hi[d] = LinBC::Periodic; continue; }
        bool allEven = true;
        for (int k = 0; k < 3; ++k) {
            const BCType t = m_bc.get(ELEC + k, d, 0);
            allEven = allEven && (t == BCType::FOExtrap || t == BCType::ReflectEven);
        }
        dirichlet[d] = !allEven;
        ebc.lo[d] = ebc.hi[d] = allEven ? LinBC::Neumann : LinBC::Odd;   // Dirichlet phi = 0 at max order 2
    }
    const bool centralAtWall[2] = {m_projWallConsistent != 0 && dirichlet[0], m_projWallConsistent != 0 && dirichlet[1]};

    std::vector<Real> rhs(static_cast<std::size_t>(nx) * ny), phi;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            Real divx = (U0(i + 1, j, ELEC) - U0(i - 1, j, ELEC)) / (2.0 * dx[0]);
            Real divy = 0.0;
            if (DIM == 2) divy = (U0(i, j + 1, ELEC + 1) - U0(i, j - 1, ELEC + 1)) / (2.0 * dx[1]);
            if (!m_geom.periodic[0] && !centralAtWall[0]) {
                if (i == 0) divx = (U0(i + 1, j, ELEC) - U0(i, j, ELEC)) / dx[0];
                if (i == nx - 1) divx = (U0(i, j, ELEC) - U0(i - 1, j, ELEC)) / dx[0];
            }
            if (DIM == 2 && !m_geom.periodic[1] && !centralAtWall[1]) {
                if (j == 0) divy = (U0(i, j + 1, ELEC + 1) - U0(i, j, ELEC + 1)) / dx[1];
                if (j == ny - 1) divy = (U0(i, j, ELEC + 1) - U0(i, j - 1, ELEC + 1)) / dx[1];
            }
            Real r = divx + divy;
            if (m_model->divClean() == "projectionNotGOL") {
                State S;
                for (int n = 0; n < m_model->nCons(); ++n) S(n) = U0(i, j, n);
                r -= m_model->chargeDensity(S);
            }
            // MLPoisson solves Lap phi = r, i.e. A phi = -r with A = -Lap.
            rhs[i + static_cast<std::size_t>(nx) * j] = -r;
        }
    solveElliptic(m_geom, ebc, 0.0, 1.0, rhs, phi);

    // phi ghost cells: the problem BC of component 0, or the consistent
    // reflection when sim.projWallConsistent = 1.
    Field P(m_geom, 1, m_nGhost);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) P(i, j, 0) = phi[i + static_cast<std::size_t>(nx) * j];
    BCSpec pbc;
    pbc.bc.assign(1, {});
    for (int d = 0; d < 2; ++d)
        for (int s = 0; s < 2; ++s) {
            BCType t = m_bc.get(0, d, s);
            if (m_projWallConsistent && d < DIM && !m_geom.periodic[d])
                t = dirichlet[d] ? BCType::ReflectOdd : BCType::ReflectEven;
            pbc.bc[0][d][s] = t;
        }
    fillBoundary(P, m_geom, pbc);

    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            m_U(i, j, ELEC) = U0(i, j, ELEC) - (P(i + 1, j, 0) - P(i - 1, j, 0)) / (2.0 * dx[0]);
            if (DIM == 2) m_U(i, j, ELEC + 1) = U0(i, j, ELEC + 1) - (P(i, j + 1, 0) - P(i, j - 1, 0)) / (2.0 * dx[1]);
        }
}

// One-dimensional Gauss law (MaxwellIMFluidEX::cleanDivEErrorPoisson1D):
// E_x = -d(phi)/dx with Lap phi = -rho_c.
void Solver::projectPoisson1D()
{
    const int ELEC = m_model->ELEC;
    const int nx = m_geom.n[0], ny = m_geom.n[1];
    const Real* dx = m_geom.dx;
    Field U0 = m_U;
    fillGhosts(U0);
    EllipticBC ebc;
    for (int d = 0; d < 2; ++d) {
        if (d >= DIM || m_geom.periodic[d]) { ebc.lo[d] = ebc.hi[d] = LinBC::Periodic; continue; }
        const BCType t = m_bc.get(ELEC, d, 0);
        const bool neumann = (t == BCType::FOExtrap || t == BCType::ReflectEven);
        ebc.lo[d] = ebc.hi[d] = neumann ? LinBC::Neumann : LinBC::Odd;
    }
    std::vector<Real> rhs(static_cast<std::size_t>(nx) * ny), phi;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            State S;
            for (int n = 0; n < m_model->nCons(); ++n) S(n) = U0(i, j, n);
            // Lap phi = -rho_c  ->  A phi = rho_c
            rhs[i + static_cast<std::size_t>(nx) * j] = m_model->chargeDensity(S);
        }
    solveElliptic(m_geom, ebc, 0.0, 1.0, rhs, phi);
    Field P(m_geom, 1, m_nGhost);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) P(i, j, 0) = phi[i + static_cast<std::size_t>(nx) * j];
    BCSpec pbc;
    pbc.bc.assign(1, {});
    for (int d = 0; d < 2; ++d)
        for (int s = 0; s < 2; ++s) pbc.bc[0][d][s] = m_bc.get(0, d, s);
    fillBoundary(P, m_geom, pbc);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            m_U(i, j, ELEC) = -(P(i + 1, j, 0) - P(i - 1, j, 0)) / (2.0 * dx[0]);
}

// ---------------------------------------------------------------------------

void Solver::writePlot()
{
    if (!m_plotFilesOutput) return;
    const int nAll = m_model->nAll(), nc = m_model->nCons();
    Field out(m_geom, nAll, 0);
    for (int j = 0; j < m_geom.n[1]; ++j)
        for (int i = 0; i < m_geom.n[0]; ++i) {
            State S;
            for (int n = 0; n < nc; ++n) S(n) = m_U(i, j, n);
            m_model->consToPrim(S);
            for (int n = 0; n < nAll; ++n) out(i, j, n) = S(n);
        }
    const std::string dir = stepName(m_plotFile, m_step);
    writePlotfile(dir, m_geom, m_time, m_step, m_model->names(), out);
    m_lastPlotStep = m_step;
    std::cout << "  wrote " << dir << "\n";
}

// Stop at the first step that leaves a non-finite conservative value, so that
// a breakdown is reported with its time and place instead of being carried on
// to the stop time and written as a result.
void Solver::checkFinite() const
{
    const int nc = m_model->nCons();
    const int nx = m_geom.n[0], ny = m_geom.n[1];
    long first = std::numeric_limits<long>::max();
    long nBad = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(min : first) reduction(+ : nBad) schedule(static)
#endif
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const Real* c = m_U.cell(i, j);
            for (int n = 0; n < nc; ++n)
                if (!std::isfinite(c[n])) {
                    first = std::min(first, (static_cast<long>(j) * nx + i) * nc + n);
                    ++nBad;
                    break;
                }
        }
    if (nBad == 0) return;
    const int n = static_cast<int>(first % nc);
    const long cellIndex = first / nc;
    const int i = static_cast<int>(cellIndex % nx), j = static_cast<int>(cellIndex / nx);
    std::ostringstream os;
    os << "Non-finite " << m_model->names()[static_cast<std::size_t>(n)] << " in cell (" << i;
    if (DIM == 2) os << ", " << j;
    os << ") after step " << m_step << ", t = " << std::setprecision(10) << m_time << ". "
       << nBad << " of " << static_cast<long>(nx) * ny << " cells hold a non-finite value. ";
    if (m_lastPlotStep >= 0) os << "The last plotfile was written at step " << m_lastPlotStep << ".";
    fail(os.str());
}

void Solver::run()
{
    const auto t0 = std::chrono::steady_clock::now();
    if (m_plotInt > 0 || m_plotPer > 0.0) writePlot();
    while (m_step < m_maxStep && m_time < m_stopTime) {
        estimateTimeStep();
        const Real dt = m_dt;
        advance(dt);
        m_time += dt;
        ++m_step;
        checkFinite();
        if (m_verbose) {
            std::cout << "step " << m_step << "  t = " << std::setprecision(10) << m_time << "  dt = " << dt
                      << "  regularisation sub-steps per half step = " << m_nSub << "\n";
        }
        bool plot = false;
        if (m_plotInt > 0 && m_step % m_plotInt == 0) plot = true;
        if (m_plotPer > 0.0) {
            const Real eps = std::numeric_limits<Real>::epsilon() * 10.0 * std::abs(m_time);
            int numOld = static_cast<int>(std::floor((m_time - eps - dt) / m_plotPer));
            int numNew = static_cast<int>(std::floor((m_time - eps) / m_plotPer));
            const Real nextPlotTime = (numOld + 1) * m_plotPer;
            if (numNew == numOld && std::abs(m_time - nextPlotTime) <= eps) numNew += 1;
            if (numNew != numOld && std::abs((m_time - dt) - nextPlotTime) <= eps) numOld += 1;
            if (numOld != numNew) plot = true;
        }
        if (plot) writePlot();
    }
    if (m_lastPlotStep < m_step) writePlot();
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Finished at t = " << m_time << " after " << m_step << " steps, " << secs << " s\n";
}

} // namespace r13
