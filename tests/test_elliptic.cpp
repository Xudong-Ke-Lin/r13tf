// Residual test of the direct elliptic solver for every boundary combination.
#include "../src/numerics/Elliptic.H"

#include <cmath>
#include <cstdio>
#include <random>

using namespace r13;

int main()
{
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const LinBC types[3] = {LinBC::Periodic, LinBC::Neumann, LinBC::Odd};
    int failures = 0;
    for (int nx : {16, 33}) for (int ny : {8, 20}) {
        Geometry g;
        g.n[0] = nx; g.n[1] = (DIM == 2) ? ny : 1;
        g.dx[0] = 0.37; g.dx[1] = 0.21;
        const int nyy = g.n[1];
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
        for (int c = 0; c < 3; ++c) for (int e = 0; e < 3; ++e) {
            if ((a == 0) != (b == 0)) continue;           // periodic on both sides or neither
            if ((c == 0) != (e == 0)) continue;
            if (DIM == 1 && (c != 0 || e != 0)) continue;
            EllipticBC bc;
            bc.lo[0] = types[a]; bc.hi[0] = types[b];
            bc.lo[1] = types[c]; bc.hi[1] = types[e];
            for (double alpha : {1.0, 0.0}) {
                std::vector<double> f(static_cast<std::size_t>(nx) * nyy), phi, Aphi;
                for (auto& v : f) v = U(gen);
                const bool singular = (alpha == 0.0) &&
                    (types[a] == LinBC::Periodic || (types[a] == LinBC::Neumann && types[b] == LinBC::Neumann)) &&
                    (DIM == 1 || types[c] == LinBC::Periodic || (types[c] == LinBC::Neumann && types[e] == LinBC::Neumann));
                if (singular) { double m = 0; for (double v : f) m += v; m /= f.size(); for (auto& v : f) v -= m; }
                solveElliptic(g, bc, alpha, 2.5, f, phi);
                applyElliptic(g, bc, alpha, 2.5, phi, Aphi);
                double err = 0, nrm = 0;
                for (std::size_t k = 0; k < f.size(); ++k) { err = std::max(err, std::abs(Aphi[k] - f[k])); nrm = std::max(nrm, std::abs(f[k])); }
                if (err / nrm > 1e-10) { ++failures; std::printf("FAIL nx=%d ny=%d bc=%d%d%d%d alpha=%g rel.res=%g\n", nx, nyy, a, b, c, e, alpha, err / nrm); }
            }
        }
    }
    std::printf("%s (%dD)\n", failures ? "elliptic test FAILED" : "elliptic test passed", DIM);
    return failures ? 1 : 0;
}
