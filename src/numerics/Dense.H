// Small dense linear algebra used by the per-cell source updates and the
// Pearson closure. The systems are at most 9x9.

#pragma once

#include "../core/Config.H"

#include <cmath>
#include <utility>

namespace r13 {

// Solve A x = b in place (b <- x) by Gaussian elimination with partial
// pivoting. A is destroyed.
template <int N>
inline void luSolve(Real (&A)[N][N], Real (&b)[N])
{
    for (int k = 0; k < N; ++k) {
        int p = k;
        Real amax = std::abs(A[k][k]);
        for (int r = k + 1; r < N; ++r)
            if (std::abs(A[r][k]) > amax) { amax = std::abs(A[r][k]); p = r; }
        if (p != k) {
            for (int c = 0; c < N; ++c) std::swap(A[k][c], A[p][c]);
            std::swap(b[k], b[p]);
        }
        const Real inv = 1.0 / A[k][k];
        for (int r = k + 1; r < N; ++r) {
            const Real f = A[r][k] * inv;
            if (f == 0.0) continue;
            for (int c = k; c < N; ++c) A[r][c] -= f * A[k][c];
            b[r] -= f * b[k];
        }
    }
    for (int r = N - 1; r >= 0; --r) {
        Real s = b[r];
        for (int c = r + 1; c < N; ++c) s -= A[r][c] * b[c];
        b[r] = s / A[r][r];
    }
}

// Eigen-decomposition of a symmetric 3x3 matrix by cyclic Jacobi rotations.
// Eigenvalues are returned in ascending order, eigenvectors as the columns
// of V.
inline void symEig3(const Real (&Ain)[3][3], Real (&lam)[3], Real (&V)[3][3])
{
    Real A[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) { A[i][j] = 0.5 * (Ain[i][j] + Ain[j][i]); V[i][j] = (i == j) ? 1.0 : 0.0; }
    for (int sweep = 0; sweep < 50; ++sweep) {
        const Real off = A[0][1] * A[0][1] + A[0][2] * A[0][2] + A[1][2] * A[1][2];
        const Real diag = A[0][0] * A[0][0] + A[1][1] * A[1][1] + A[2][2] * A[2][2];
        if (off <= 1e-36 * diag || off == 0.0) break;
        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                if (A[p][q] == 0.0) continue;
                const Real theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
                const Real t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const Real c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < 3; ++k) {          // A <- A J
                    const Real akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 3; ++k) {          // A <- J^T A
                    const Real apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 3; ++k) {          // V <- V J
                    const Real vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    for (int i = 0; i < 3; ++i) lam[i] = A[i][i];
    // Sort ascending.
    for (int i = 0; i < 2; ++i)
        for (int j = i + 1; j < 3; ++j)
            if (lam[j] < lam[i]) {
                std::swap(lam[i], lam[j]);
                for (int k = 0; k < 3; ++k) std::swap(V[k][i], V[k][j]);
            }
}

} // namespace r13
