// Compile-time configuration.
//
// The spatial dimension is fixed at compile time, as in AMReX: the build
// produces one executable per dimension (r13tf1d and r13tf2d). Several
// choices depend on it, for example the CFL factor
// for FORCE-alpha and the set of directions swept by the flux update.

#pragma once

#ifndef SPACEDIM
#define SPACEDIM 1
#endif

#if (SPACEDIM != 1) && (SPACEDIM != 2)
#error "SPACEDIM must be 1 or 2"
#endif

#include <array>
#include <cstddef>

namespace r13 {

using Real = double;

constexpr int DIM = SPACEDIM;

// Largest number of components (conservative + primitive) of any model.
constexpr int MAXCOMP = 64;

// A small fixed-size state used for per-cell work. Unused entries are zero.
struct State {
    std::array<Real, MAXCOMP> v{};
    Real& operator()(int n) { return v[n]; }
    Real operator()(int n) const { return v[n]; }
};

} // namespace r13
