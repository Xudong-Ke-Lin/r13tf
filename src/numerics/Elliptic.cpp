#include "Elliptic.H"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <tuple>

namespace r13 {

namespace {

const Real PI = 3.14159265358979323846;

// Diagonal of A = -Lap along one direction (times h^2) for cell i.
Real diagA(int i, int N, LinBC lo, LinBC hi)
{
    Real d = 2.0;
    if (i == 0) {
        if (lo == LinBC::Neumann) d -= 1.0;
        else if (lo == LinBC::Odd) d += 1.0;
    }
    if (i == N - 1) {
        if (hi == LinBC::Neumann) d -= 1.0;
        else if (hi == LinBC::Odd) d += 1.0;
    }
    return d;
}

// Eigenbasis of the one-dimensional operator: column k of V (V[i*N+k]) is an
// orthonormal eigenvector with eigenvalue mu[k] (including the 1/h^2 factor).
struct Basis {
    int N = 0;
    std::vector<Real> V, mu;
};

Basis makeBasis(int N, Real h, LinBC lo, LinBC hi)
{
    Basis B;
    B.N = N;
    B.V.assign(static_cast<std::size_t>(N) * N, 0.0);
    B.mu.assign(N, 0.0);
    const Real ih2 = 1.0 / (h * h);
    auto set = [&](int k, Real mu, auto fn) {
        B.mu[k] = mu;
        Real norm = 0.0;
        for (int i = 0; i < N; ++i) { const Real v = fn(i); B.V[i * N + k] = v; norm += v * v; }
        norm = 1.0 / std::sqrt(norm);
        for (int i = 0; i < N; ++i) B.V[i * N + k] *= norm;
    };
    if (lo == LinBC::Periodic) {
        int k = 0;
        set(k++, 0.0, [](int) { return 1.0; });
        for (int m = 1; 2 * m < N; ++m) {
            const Real mu = 4.0 * ih2 * std::pow(std::sin(PI * m / N), 2);
            set(k++, mu, [&](int i) { return std::cos(2.0 * PI * m * i / N); });
            set(k++, mu, [&](int i) { return std::sin(2.0 * PI * m * i / N); });
        }
        if (N % 2 == 0) set(k++, 4.0 * ih2, [](int i) { return (i % 2 == 0) ? 1.0 : -1.0; });
    } else if (lo == LinBC::Neumann && hi == LinBC::Neumann) {
        for (int k = 0; k < N; ++k)
            set(k, 4.0 * ih2 * std::pow(std::sin(PI * k / (2.0 * N)), 2),
                [&](int i) { return std::cos(PI * k * (i + 0.5) / N); });
    } else if (lo == LinBC::Odd && hi == LinBC::Odd) {
        for (int k = 0; k < N; ++k)
            set(k, 4.0 * ih2 * std::pow(std::sin(PI * (k + 1) / (2.0 * N)), 2),
                [&](int i) { return std::sin(PI * (k + 1) * (i + 0.5) / N); });
    } else if (lo == LinBC::Neumann && hi == LinBC::Odd) {
        for (int k = 0; k < N; ++k)
            set(k, 4.0 * ih2 * std::pow(std::sin(PI * (2 * k + 1) / (4.0 * N)), 2),
                [&](int i) { return std::cos(PI * (k + 0.5) * (i + 0.5) / N); });
    } else {   // Odd low, Neumann high
        for (int k = 0; k < N; ++k)
            set(k, 4.0 * ih2 * std::pow(std::sin(PI * (2 * k + 1) / (4.0 * N)), 2),
                [&](int i) { return std::sin(PI * (k + 0.5) * (i + 0.5) / N); });
    }
    return B;
}

const Basis& cachedBasis(int N, Real h, LinBC lo, LinBC hi)
{
    static std::map<std::tuple<int, Real, int, int>, Basis> cache;
    static std::mutex mtx;
    std::lock_guard<std::mutex> lock(mtx);
    auto key = std::make_tuple(N, h, static_cast<int>(lo), static_cast<int>(hi));
    auto it = cache.find(key);
    if (it == cache.end()) it = cache.emplace(key, makeBasis(N, h, lo, hi)).first;
    return it->second;
}

// Solve the (possibly cyclic) tridiagonal system
//   off*x[i-1] + diag[i]*x[i] + off*x[i+1] = r[i]
// with the periodic corners when cyclic. x overwrites r.
// If pin, x[0] is fixed to zero and row 0 is dropped (singular systems).
void triSolve(int N, const std::vector<Real>& diag, Real off, bool cyclic, bool pin,
              std::vector<Real>& r)
{
    if (pin) {
        // Unknowns x[1..N-1]; x[0] = 0 removes the corner and the coupling to row 0.
        const int M = N - 1;
        if (M <= 0) { r[0] = 0.0; return; }
        std::vector<Real> c(M), d(M);
        for (int k = 0; k < M; ++k) d[k] = r[k + 1];
        Real b0 = diag[1];
        c[0] = off / b0;
        d[0] = d[0] / b0;
        for (int k = 1; k < M; ++k) {
            const Real m = diag[k + 1] - off * c[k - 1];
            c[k] = off / m;
            d[k] = (d[k] - off * d[k - 1]) / m;
        }
        for (int k = M - 2; k >= 0; --k) d[k] -= c[k] * d[k + 1];
        r[0] = 0.0;
        for (int k = 0; k < M; ++k) r[k + 1] = d[k];
        return;
    }
    auto thomas = [&](const std::vector<Real>& b, std::vector<Real>& rhs) {
        std::vector<Real> c(N);
        c[0] = off / b[0];
        rhs[0] /= b[0];
        for (int i = 1; i < N; ++i) {
            const Real m = b[i] - off * c[i - 1];
            c[i] = off / m;
            rhs[i] = (rhs[i] - off * rhs[i - 1]) / m;
        }
        for (int i = N - 2; i >= 0; --i) rhs[i] -= c[i] * rhs[i + 1];
    };
    if (!cyclic || N < 3) {
        std::vector<Real> b(diag.begin(), diag.begin() + N);
        thomas(b, r);
        return;
    }
    // Sherman-Morrison for the corners off at (0,N-1) and (N-1,0).
    const Real gamma = -diag[0];
    std::vector<Real> b(diag.begin(), diag.begin() + N);
    b[0] -= gamma;
    b[N - 1] -= off * off / gamma;
    std::vector<Real> u(N, 0.0);
    u[0] = gamma;
    u[N - 1] = off;
    thomas(b, r);
    thomas(b, u);
    const Real fact = (r[0] + off * r[N - 1] / gamma) / (1.0 + u[0] + off * u[N - 1] / gamma);
    for (int i = 0; i < N; ++i) r[i] -= fact * u[i];
}

bool hasNullSpace1D(LinBC lo, LinBC hi)
{
    return (lo == LinBC::Periodic) || (lo == LinBC::Neumann && hi == LinBC::Neumann);
}

} // namespace

void applyElliptic(const Geometry& g, const EllipticBC& bc, Real alpha, Real beta,
                   const std::vector<Real>& phi, std::vector<Real>& out)
{
    const int nx = g.n[0], ny = (DIM == 2) ? g.n[1] : 1;
    out.assign(static_cast<std::size_t>(nx) * ny, 0.0);
    auto at = [&](int i, int j) -> Real {
        Real s = 1.0;
        if (i < 0 || i >= nx) {
            const LinBC t = (i < 0) ? bc.lo[0] : bc.hi[0];
            if (t == LinBC::Periodic) i = (i + nx) % nx;
            else { if (t == LinBC::Odd) s = -1.0; i = (i < 0) ? 0 : nx - 1; }
        }
        if (j < 0 || j >= ny) {
            const LinBC t = (j < 0) ? bc.lo[1] : bc.hi[1];
            if (t == LinBC::Periodic) j = (j + ny) % ny;
            else { if (t == LinBC::Odd) s = -s; j = (j < 0) ? 0 : ny - 1; }
        }
        return s * phi[i + static_cast<std::size_t>(nx) * j];
    };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            Real a = (2.0 * at(i, j) - at(i - 1, j) - at(i + 1, j)) / (g.dx[0] * g.dx[0]);
            if (DIM == 2) a += (2.0 * at(i, j) - at(i, j - 1) - at(i, j + 1)) / (g.dx[1] * g.dx[1]);
            out[i + static_cast<std::size_t>(nx) * j] = alpha * at(i, j) + beta * a;
        }
}

void solveElliptic(const Geometry& g, const EllipticBC& bc, Real alpha, Real beta,
                   const std::vector<Real>& fIn, std::vector<Real>& phi)
{
    const int nx = g.n[0], ny = (DIM == 2) ? g.n[1] : 1;
    const std::size_t ntot = static_cast<std::size_t>(nx) * ny;
    std::vector<Real> f(fIn.begin(), fIn.begin() + ntot);

    bool singular = (alpha == 0.0);
    for (int d = 0; d < DIM; ++d) singular = singular && hasNullSpace1D(bc.lo[d], bc.hi[d]);
    if (singular) {
        Real mean = 0.0;
        for (Real v : f) mean += v;
        mean /= static_cast<Real>(ntot);
        for (Real& v : f) v -= mean;
    }

    if (DIM == 1) {
        std::vector<Real> diag(nx);
        const Real ih2 = 1.0 / (g.dx[0] * g.dx[0]);
        for (int i = 0; i < nx; ++i) diag[i] = alpha + beta * ih2 * diagA(i, nx, bc.lo[0], bc.hi[0]);
        triSolve(nx, diag, -beta * ih2, bc.lo[0] == LinBC::Periodic, singular, f);
        phi = f;
        return;
    }

    // 2D: diagonalise along the direction t with fewer cells, solve
    // tridiagonal systems along the other direction s.
    const int t = (ny < nx) ? 1 : 0, s = 1 - t;
    const int Nt = g.n[t], Ns = g.n[s];
    const Basis& B = cachedBasis(Nt, g.dx[t], bc.lo[t], bc.hi[t]);
    auto idx = [&](int it, int is) -> std::size_t {
        return (t == 0) ? it + static_cast<std::size_t>(nx) * is : is + static_cast<std::size_t>(nx) * it;
    };

    // Forward transform: ft[k*Ns + is] = sum_i V(i,k) f(i,is).
    std::vector<Real> ft(static_cast<std::size_t>(Nt) * Ns, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int is = 0; is < Ns; ++is)
        for (int k = 0; k < Nt; ++k) {
            Real sum = 0.0;
            for (int it = 0; it < Nt; ++it) sum += B.V[it * Nt + k] * f[idx(it, is)];
            ft[static_cast<std::size_t>(k) * Ns + is] = sum;
        }

    const Real ih2s = 1.0 / (g.dx[s] * g.dx[s]);
    const bool cyclic = (bc.lo[s] == LinBC::Periodic);
    const bool nullS = hasNullSpace1D(bc.lo[s], bc.hi[s]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < Nt; ++k) {
        std::vector<Real> diag(Ns), r(Ns);
        const Real shift = alpha + beta * B.mu[k];
        for (int is = 0; is < Ns; ++is) {
            diag[is] = shift + beta * ih2s * diagA(is, Ns, bc.lo[s], bc.hi[s]);
            r[is] = ft[static_cast<std::size_t>(k) * Ns + is];
        }
        const bool pin = singular && nullS && (B.mu[k] == 0.0);
        triSolve(Ns, diag, -beta * ih2s, cyclic, pin, r);
        for (int is = 0; is < Ns; ++is) ft[static_cast<std::size_t>(k) * Ns + is] = r[is];
    }

    phi.assign(ntot, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int is = 0; is < Ns; ++is)
        for (int it = 0; it < Nt; ++it) {
            Real sum = 0.0;
            for (int k = 0; k < Nt; ++k) sum += B.V[it * Nt + k] * ft[static_cast<std::size_t>(k) * Ns + is];
            phi[idx(it, is)] = sum;
        }
}

} // namespace r13
