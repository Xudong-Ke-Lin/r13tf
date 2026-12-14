// A posteriori first-order fallback of MOOD type (WENOHLLCIMEX with
// sim.moodFallback = 1). Off by default. After the high-order update of an
// RK stage every cell of the candidate is checked: positive densities and,
// for both species, lambda_min(P) > sim.moodLambdaMin * tr(P)/3 (optionally
// also |q|/(p sqrt(p/rho)) <= sim.moodQhatMax). Every face of a failing cell
// gets a first-order flux of the stage-input cell averages (local
// Lax-Friedrichs with a realisability speed, or the scheme's own FORCE-alpha
// flux), and every cell touching such a face is recomputed, so the update
// stays conservative. Detection is repeated up to sim.moodMaxPasses times.

#pragma once

#include "../io/Inputs.H"
#include "../mesh/Field.H"
#include "../models/Model.H"

#include <string>
#include <vector>

namespace r13 {

class MoodFallback {
public:
    MoodFallback(const Inputs& in, const Model& model);

    // U: stage input (ghost cells filled), U1: high-order candidate, flux[d]:
    // the face fluxes of direction d used for U1, stored face-major with
    // (n[0]+1) x n[1] faces for d = 0 and n[0] x (n[1]+1) for d = 1. Fluxes on
    // faces of failing cells are replaced and U1 is recomputed where needed.
    void apply(const Field& U, Field& U1, std::vector<Real> (&flux)[2], const Geometry& g, Real dt,
               Real time) const;

private:
    bool admissible(const State& cons, Real lambdaMin, bool checkQhat) const;
    Real speciesSpeed(const State& prim, int s, int d) const;
    Real rusanovFlux(const State& UL, const State& UR, int d, Real cap, State& F) const;

    const Model& m_model;
    Real m_lambdaMin = 0.0;
    Real m_qhatMax = -1.0;      // <= 0 disables the q-hat trigger
    int m_maxPasses = 4;
    int m_verbose = 1;
    std::string m_flux = "rusanov";
    int m_speedQ = 1;
    Real m_speedFactor = 1.0;

    // Variable indices, found by name (species 0 = e, 1 = i).
    int m_rho[2] = {-1, -1};
    int m_P[2][6] = {{-1, -1, -1, -1, -1, -1}, {-1, -1, -1, -1, -1, -1}};   // xx yy zz xy yz xz
    int m_Q[2][3] = {{-1, -1, -1}, {-1, -1, -1}};
    int m_U[2][3] = {{-1, -1, -1}, {-1, -1, -1}};
    int m_mag = -1;
};

} // namespace r13
