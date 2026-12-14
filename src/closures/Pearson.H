// Pearson-IV-type closure for the third moment.
//
// Given the pressure tensor P, heat flux q and mass density rho, return the
// skewness magnitude Y and direction N (in the frame of P) used to build
// m_ijk and the contracted fourth moment. The tolerances, the fixed-point
// iteration and the error handling follow the original function.

#pragma once

#include "../numerics/Dense.H"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace r13 {

inline void computeClosurePearson(const Real (&Pin)[3][3], const Real (&q)[3], Real rho,
                                  Real& Y, Real (&N)[3])
{
    auto abortMsg = [](const char* msg) { std::cerr << msg << std::endl; std::exit(1); };
    if (rho <= 0.0 || !std::isfinite(rho)) abortMsg("Invalid density in computeClosurePearson");

    Real P[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            P[i][j] = 0.5 * (Pin[i][j] + Pin[j][i]);
            if (!std::isfinite(P[i][j])) abortMsg("Non-finite input in computeClosurePearson.");
        }
    for (int i = 0; i < 3; ++i)
        if (!std::isfinite(q[i])) abortMsg("Non-finite input in computeClosurePearson.");

    Real lam[3], V[3][3];
    symEig3(P, lam, V);
    const Real traceP = lam[0] + lam[1] + lam[2];
    const Real P_iso = traceP / 3.0;
    if (!(P_iso > 0.0) || !std::isfinite(P_iso)) abortMsg("Non-positive isotropic pressure in Pearson closure.");

    const Real eigTol = 1.0e-14 + 1.0e-12 * P_iso;
    const Real lambdaMin = std::min(lam[0], std::min(lam[1], lam[2]));
    if (lambdaMin <= eigTol) {
        std::cerr << "Pressure tensor is not sufficiently positive definite for Pearson closure." << std::endl;
        for (int i = 0; i < 3; ++i) lam[i] = std::max(lam[i], eigTol);
    }
    Real sl[3];
    for (int i = 0; i < 3; ++i) sl[i] = std::sqrt(lam[i]);

    const Real thermalSpeed = std::sqrt(P_iso / rho);
    const Real qScale = P_iso * thermalSpeed;
    const Real qTol = 1.0e-14 + 1.0e-12 * qScale;
    const Real qNorm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    if (qNorm <= qTol) { Y = 0.0; N[0] = N[1] = N[2] = 0.0; return; }

    auto A_i = [&](Real g, int i) { return (2.0 * lam[i] + 3.0 * P_iso - g) * sl[i]; };

    // b = 4 V^T q
    Real b[3], n[3], A[3];
    for (int i = 0; i < 3; ++i) b[i] = 4.0 * (V[0][i] * q[0] + V[1][i] * q[1] + V[2][i] * q[2]);
    for (int i = 0; i < 3; ++i) {
        A[i] = A_i(P_iso, i);
        if (std::abs(A[i]) <= eigTol * std::sqrt(P_iso)) abortMsg("Small denominator in Pearson closure initial step.");
        n[i] = b[i] / A[i];
    }
    auto norm3 = [](const Real (&v)[3]) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); };
    const Real nAbsTol = 1.0e-14;
    if (norm3(n) <= nAbsTol) { Y = 0.0; N[0] = N[1] = N[2] = 0.0; return; }

    const Real tol = 1.0e-10;
    const int maxIter = 20;
    for (int iter = 0; iter < maxIter; ++iter) {
        const Real nold[3] = {n[0], n[1], n[2]};
        const Real n2 = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
        if (n2 <= nAbsTol * nAbsTol) { Y = 0.0; N[0] = N[1] = N[2] = 0.0; return; }
        const Real g = (lam[0] * n[0] * n[0] + lam[1] * n[1] * n[1] + lam[2] * n[2] * n[2]) / n2;
        for (int i = 0; i < 3; ++i) {
            A[i] = A_i(g, i);
            const Real pAbsTol = 1.0e-14, pRelTol = 1.0e-12;
            const Real pScale = std::max(P_iso, pAbsTol);
            const Real denomTol = std::pow(pAbsTol, 1.5) + pRelTol * pScale * std::sqrt(pScale);
            if (std::abs(A[i]) <= denomTol) abortMsg("Small denominator in Pearson closure.");
            n[i] = b[i] / A[i];
        }
        if (iter < 2) continue;
        const Real diff[3] = {n[0] - nold[0], n[1] - nold[1], n[2] - nold[2]};
        const Real nn = norm3(n);
        if (nn > nAbsTol && norm3(diff) / nn < tol) break;
    }
    {
        const Real n2 = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
        if (n2 > nAbsTol * nAbsTol) {
            const Real g = (lam[0] * n[0] * n[0] + lam[1] * n[1] * n[1] + lam[2] * n[2] * n[2]) / n2;
            Real nc[3] = {n[0], n[1], n[2]};
            for (int i = 0; i < 3; ++i) {
                const Real Ai = A_i(g, i);
                if (std::abs(Ai) > 1.0e-30) nc[i] = b[i] / Ai;
            }
            const Real diff[3] = {nc[0] - n[0], nc[1] - n[1], nc[2] - n[2]};
            const Real nn = norm3(n);
            if (nn > nAbsTol && norm3(diff) / nn >= tol)
                std::cerr << "WARNING: Pearson closure iteration did not converge after " << maxIter
                          << " iterations." << std::endl;
        }
    }
    Y = norm3(n);
    if (Y * std::sqrt(rho) <= 1.0e-12) { Y = 0.0; N[0] = N[1] = N[2] = 0.0; return; }
    // N = V * diag(sqrt(lam)) * n / Y
    for (int i = 0; i < 3; ++i) N[i] = (V[i][0] * sl[0] * n[0] + V[i][1] * sl[1] * n[1] + V[i][2] * sl[2] * n[2]) / Y;
    if (!std::isfinite(Y) || !std::isfinite(N[0]) || !std::isfinite(N[1]) || !std::isfinite(N[2]))
        abortMsg("Non-finite Pearson closure output.");
}

} // namespace r13
