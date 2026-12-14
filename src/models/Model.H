// Interface between the solver and a moment model.
//
// A State holds the conservative variables in [0, nCons()) followed by the
// primitive-only variables in [nCons(), nAll()), with the same order and
// names as the plotfile variables.

#pragma once

#include "../core/Config.H"
#include "../mesh/Field.H"
#include "../io/Inputs.H"

#include <string>
#include <vector>

namespace r13 {

// Values that the initial-condition functions set at one point
// (density, velocity, pressure, ... of each species and the fields).
struct PointData {
    Real rho = 0, u = 0, v = 0, w = 0, p = 0, pe = 0, eta = 0;
    Real Bx = 0, By = 0, Bz = 0, Ex = 0, Ey = 0, Ez = 0;
    Real jx = 0, jy = 0, jz = 0;
};

class Model {
public:
    virtual ~Model() = default;

    // Model name; the regularisation step runs when it contains "Reg".
    virtual std::string name() const = 0;

    int nCons() const { return m_nCons; }
    int nAll() const { return static_cast<int>(m_names.size()); }
    const std::vector<std::string>& names() const { return m_names; }

    // Fill the primitive entries of U from its conservative entries.
    virtual void consToPrim(State& U) const = 0;
    // Fill the conservative entries of U from its primitive entries.
    virtual void primToCons(State& U) const = 0;

    // Conservative state at a point from the initial-condition values.
    virtual void initialState(const PointData& pd, State& U) const = 0;

    // ---- hyperbolic part ----------------------------------------------------
    // Conservative variables that are reconstructed and updated by fluxes.
    const std::vector<int>& reconVars() const { return m_reconVars; }
    const std::vector<int>& updatedVars() const { return m_updatedVars; }
    // Numerical flux at a face from the left and right reconstructed states
    // (conservative entries only). dt and dx are those of the current step.
    virtual void numericalFlux(const State& UL, const State& UR, int d, Real dt,
                               const Real* dx, State& F) const = 0;
    // Physical flux in direction d of a state W that holds conservative and
    // primitive entries. The first-order fallback uses it.
    virtual void physicalFlux(const State& W, int d, State& F) const = 0;

    // ---- time step ------------------------------------------------------------
    // TwoFluidPlasmaBase::getTimeStep: dx/(largest speed), before the CFL factor.
    virtual Real timeStep(const State& U, const Real* dx) const = 0;
    // Problem::getSourceTimeStep (regularisation / diffusion sub-cycling).
    virtual Real sourceTimeStep(const State& U, const Real* dx) const { (void)U; (void)dx; return 1e20; }

    // ---- sources ---------------------------------------------------------------
    // Locally implicit electromagnetic (and collision) source over dt.
    virtual void addSourceTerms(State& U, Real dt) const = 0;

    // One explicit regularisation sub-step:
    // U holds the conservative state with ghost cells filled, U1 enters as a
    // copy of U and leaves updated, U1 += dt/dx (F_L - F_R) in each direction.
    virtual bool hasRegularisation() const { return name().find("Reg") != std::string::npos; }
    virtual void regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
    { (void)U; (void)dt; (void)dx; (void)U1; }

    // One explicit step of the diffusive source
    // (switched on by sim.solveResistiveTerms). Same conventions as above.
    bool hasResistive() const { return m_resistivity; }
    virtual void resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
    { (void)U; (void)dt; (void)dx; (void)U1; }

    // ---- electromagnetics -------------------------------------------------
    int MAG = -1, ELEC = -1;               // first B and E components
    bool implicitMaxwell() const { return m_implicitMaxwell; }
    Real clight() const { return m_clight; }
    virtual Real chargeDensity(const State& U) const = 0;
    const std::string& divClean() const { return m_divClean; }

    // ---- boundaries ---------------------------------------------------------
    // isOddBoundaryReflectionVariable for a REFLECTIVE wall normal to d.
    virtual bool isOddReflection(int n, int d) const = 0;

protected:
    int m_nCons = 0;
    std::vector<std::string> m_names;
    std::vector<int> m_reconVars, m_updatedVars;
    bool m_implicitMaxwell = false;
    bool m_resistivity = false;
    Real m_clight = 1.0;
    std::string m_divClean = "none";
};

} // namespace r13
