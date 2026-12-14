// Initial conditions for the paper's benchmarks.
//
// The deck lists one or more initial states ("state.rho", "state.p", ...
// repeated once per state). A test (init.initialCondition) picks the state at
// each point and may overwrite its values. Cell averages are computed with
// 3-point Gauss-Legendre quadrature in each direction of the domain, as
// InitialData::integrateInitialConditions.

#pragma once

#include "../models/Model.H"

#include <vector>

namespace r13 {

class InitialData {
public:
    InitialData(const Inputs& in, const Geometry& g);

    // Point values at (x,y,z) for the configured test.
    PointData pointData(Real x, Real y, Real z) const;

    // Fill the valid cells of U (conservative variables) with Gauss-averaged states.
    void fill(const Model& model, Field& U) const;

    const std::string& test() const { return m_test; }

private:
    std::vector<PointData> m_states;
    std::string m_test;
    std::string m_normal = "x";
    Real m_interface = 0.5;
    Real m_q = 1.0;      // sim.chargeToMassRatio (used by some tests)
    Real m_alpha = 0.01, m_k = 0.5;   // Landau damping
    Real m_zOutOfBounds = 0.0;        // z coordinate of the LHDI seed in 2D
    Geometry m_geom;
};

} // namespace r13
