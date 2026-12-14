// Direct solvers for the two elliptic problems of the method:
//
//   implicit Maxwell step:  (I - beta Lap) B = rhs,   beta = c^2 dt^2 / 4
//   divergence projection:  Lap phi = rhs
//
// Both are written as (alpha I + beta A) phi = f, where A = -Lap is the
// standard 3-point (1D) or 5-point (2D) negative Laplacian on cell centres.
// The boundary of each face is periodic, homogeneous Neumann (ghost value =
// interior value) or odd (ghost value = -interior value).
//
// The operator is separable on a uniform grid, so it is diagonalised exactly
// along one direction with the matching discrete cosine/sine/Fourier basis,
// and the remaining one-dimensional systems are tridiagonal (cyclic when
// periodic). The result is exact to round-off.

#pragma once

#include "../mesh/Field.H"

#include <vector>

namespace r13 {

enum class LinBC { Periodic, Neumann, Odd };

struct EllipticBC {
    LinBC lo[2] = {LinBC::Neumann, LinBC::Neumann};
    LinBC hi[2] = {LinBC::Neumann, LinBC::Neumann};
};

// Solve (alpha I + beta A) phi = f on the valid cells of g. f and phi are
// stored with i fastest (f[i + n0*j]). If the operator is singular
// (alpha = 0 and no odd boundary), the mean of f is removed first, and
// phi is fixed by setting its first value to zero.
void solveElliptic(const Geometry& g, const EllipticBC& bc, Real alpha, Real beta,
                   const std::vector<Real>& f, std::vector<Real>& phi);

// Apply (alpha I + beta A) to phi, for tests.
void applyElliptic(const Geometry& g, const EllipticBC& bc, Real alpha, Real beta,
                   const std::vector<Real>& phi, std::vector<Real>& out);

} // namespace r13
