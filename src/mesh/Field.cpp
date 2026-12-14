#include "Field.H"

namespace r13 {

namespace {

inline int wrap(int i, int n)
{
    int r = i % n;
    return (r < 0) ? r + n : r;
}

// Source index and sign for ghost index g (outside [0, n)) on one side.
inline void ghostSource(BCType t, int g, int n, bool periodic, int& src, Real& sign)
{
    sign = 1.0;
    if (periodic) { src = wrap(g, n); return; }
    const bool low = (g < 0);
    switch (t) {
    case BCType::FOExtrap:
        src = low ? 0 : n - 1;
        break;
    case BCType::ReflectEven:
        src = low ? -1 - g : 2 * n - 1 - g;
        break;
    case BCType::ReflectOdd:
        src = low ? -1 - g : 2 * n - 1 - g;
        sign = -1.0;
        break;
    case BCType::IntDir:
    default:
        src = wrap(g, n);
        break;
    }
}

} // namespace

void fillBoundary(Field& f, const Geometry& g, const BCSpec& bc, int n0, int ncomp)
{
    if (ncomp < 0) ncomp = f.nComp() - n0;
    const int nx = f.nx(), ny = f.ny(), gx = f.gx(), gy = f.gy();

    // x direction on the interior rows.
    for (int j = 0; j < ny; ++j) {
        for (int i = -gx; i < nx + gx; ++i) {
            if (i >= 0 && i < nx) continue;
            const int side = (i < 0) ? 0 : 1;
            for (int n = n0; n < n0 + ncomp; ++n) {
                int src; Real sign;
                ghostSource(bc.get(n, 0, side), i, nx, g.periodic[0], src, sign);
                f(i, j, n) = sign * f(src, j, n);
            }
        }
    }
    if (DIM < 2) return;
    // y direction on every column, x ghosts included.
    for (int j = -gy; j < ny + gy; ++j) {
        if (j >= 0 && j < ny) continue;
        const int side = (j < 0) ? 0 : 1;
        for (int i = -gx; i < nx + gx; ++i) {
            for (int n = n0; n < n0 + ncomp; ++n) {
                int src; Real sign;
                ghostSource(bc.get(n, 1, side), j, ny, g.periodic[1], src, sign);
                f(i, j, n) = sign * f(i, src, n);
            }
        }
    }
}

} // namespace r13
