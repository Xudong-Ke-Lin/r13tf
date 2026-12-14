// Time integration on one uniform grid:
//
//   1. half step of the locally implicit EM source, then the regularisation
//      (and diffusive) sub-steps over dt/2;
//   2. SSP Runge-Kutta for the fluid fluxes; with an IMEX flux method the
//      fields are then advanced by one Crank-Nicolson Maxwell step;
//   3. (1D Poisson projection, if selected);
//   4. second half step of the EM source and regularisation;
//   5. (divergence projection of E, if selected).

#pragma once

#include "../io/Inputs.H"
#include "../mesh/Field.H"
#include "../models/Model.H"
#include "../numerics/Elliptic.H"
#include "../problems/InitialData.H"
#include "Mood.H"

#include <memory>
#include <string>

namespace r13 {

class Solver {
public:
    explicit Solver(const Inputs& in);
    void run();

private:
    // set-up
    void readParameters();
    void setBoundaryConditions();

    // one step
    void estimateTimeStep();
    void advance(Real dt);
    void rkAdvance(Real dt);
    void hyperbolicUpdate(const Field& U0, Field& U1, Real dt);
    void reconstructFace(const Field& U, int i, int j, int d, State& UL, State& UR) const;
    void emSourceUpdate(Real dt);
    void regularisationSubStep(Real dt);
    void resistiveSubStep(Real dt);
    void implicitMaxwell(const Field& Un, Field& Unew, Real dt);
    void projectNotGOL();
    void projectPoisson1D();

    // helpers
    void fillGhosts(Field& f) const { fillBoundary(f, m_geom, m_bc); }
    LinBC linBC(BCType t, bool periodic) const;
    void writePlot();
    void checkFinite() const;

    const Inputs& m_in;
    Geometry m_geom;
    std::unique_ptr<Model> m_model;
    std::unique_ptr<InitialData> m_init;
    std::unique_ptr<MoodFallback> m_mood;   // sim.moodFallback = 1 (WENOHLLCIMEX only)
    BCSpec m_bc;
    Field m_U;             // conservative state
    int m_nGhost = 3;

    // numerical method
    std::string m_fluxMethod;        // WENOHLLCIMEX, HLLCUnsplit, HLLCUnsplitIMEX
    std::string m_reconstruction;    // RiccardoWENO, PiecewiseLinear
    bool m_isIMEX = false;
    int m_RK = 3;
    Real m_cfl = 0.8, m_cflEff = 0.8;
    int m_wenoQ = 2;
    Real m_wenoEps = 1e-6;
    bool m_noSourceTerm = false;
    bool m_useSourceSubCycling = false;
    Real m_fixedTimeStep = 0.0;
    int m_projStep = 1;
    int m_projWallConsistent = 0;

    // run control and output
    Real m_stopTime = 1.0;
    int m_maxStep = 1000000;
    std::string m_plotFile = "plt";
    int m_plotInt = -1;
    Real m_plotPer = -1.0;
    bool m_plotFilesOutput = true;
    int m_verbose = 1;

    // state of the run
    Real m_time = 0.0;
    int m_step = 0;
    Real m_dt = 0.0;
    int m_nSub = 1;
    int m_lastPlotStep = -1;
};

} // namespace r13
