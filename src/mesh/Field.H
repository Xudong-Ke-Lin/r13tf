// Uniform Cartesian grid, cell-centred fields with ghost cells, and the
// ghost-cell fill that reproduces AMReX's FillBoundary + FillDomainBoundary
// for the boundary types used here.

#pragma once

#include "../core/Config.H"

#include <algorithm>
#include <string>
#include <vector>

namespace r13 {

struct Geometry {
    int  n[2]        = {1, 1};     // cells per direction (n[1] = 1 in 1D)
    Real lo[2]       = {0.0, 0.0};
    Real hi[2]       = {1.0, 1.0};
    Real dx[2]       = {1.0, 1.0};
    bool periodic[2] = {false, false};

    // Cell centre.
    Real centre(int d, int i) const { return lo[d] + (i + 0.5) * dx[d]; }
    long ncells() const { return static_cast<long>(n[0]) * n[1]; }
};

// AMReX BCType values that occur in this code.
enum class BCType { IntDir, FOExtrap, ReflectEven, ReflectOdd };

// Boundary condition of every component on every face: bc[n][d][side].
struct BCSpec {
    std::vector<std::array<std::array<BCType, 2>, 2>> bc;
    BCType get(int n, int d, int side) const { return bc[n][d][side]; }
};

class Field {
public:
    Field() = default;
    Field(const Geometry& g, int ncomp, int nghost) { define(g, ncomp, nghost); }

    void define(const Geometry& g, int ncomp, int nghost)
    {
        m_nc = ncomp;
        m_ng = nghost;
        m_nx = g.n[0];
        m_ny = g.n[1];
        m_gx = nghost;
        m_gy = (DIM == 2) ? nghost : 0;
        m_NX = m_nx + 2 * m_gx;
        m_NY = m_ny + 2 * m_gy;
        m_data.assign(static_cast<std::size_t>(m_NX) * m_NY * m_nc, 0.0);
    }

    int nComp() const { return m_nc; }
    int nGrow() const { return m_ng; }
    int nx() const { return m_nx; }
    int ny() const { return m_ny; }
    int gx() const { return m_gx; }
    int gy() const { return m_gy; }

    // Cell-major storage: all components of a cell are contiguous.
    std::size_t offset(int i, int j) const
    {
        return (static_cast<std::size_t>(j + m_gy) * m_NX + (i + m_gx)) * m_nc;
    }
    Real* cell(int i, int j) { return &m_data[offset(i, j)]; }
    const Real* cell(int i, int j) const { return &m_data[offset(i, j)]; }
    Real& operator()(int i, int j, int n) { return m_data[offset(i, j) + n]; }
    Real operator()(int i, int j, int n) const { return m_data[offset(i, j) + n]; }

    std::vector<Real>& data() { return m_data; }
    const std::vector<Real>& data() const { return m_data; }

    void setVal(Real v) { std::fill(m_data.begin(), m_data.end(), v); }

    // this = a*X + b*Y over all cells, ghosts included (CellArray::linearCombination).
    void linearCombination(Real a, const Field& X, Real b, const Field& Y)
    {
        for (std::size_t k = 0; k < m_data.size(); ++k)
            m_data[k] = a * X.m_data[k] + b * Y.m_data[k];
    }

    // Copy components [n0, n0+ncomp) of the valid region from src.
    void copyValid(const Field& src, int n0, int ncomp)
    {
        for (int j = 0; j < m_ny; ++j)
            for (int i = 0; i < m_nx; ++i)
                for (int n = n0; n < n0 + ncomp; ++n)
                    (*this)(i, j, n) = src(i, j, n);
    }

private:
    int m_nc = 0, m_ng = 0, m_nx = 0, m_ny = 0, m_gx = 0, m_gy = 0, m_NX = 0, m_NY = 0;
    std::vector<Real> m_data;
};

// Fill the ghost cells of components [n0, n0+ncomp) of f. Periodic directions
// wrap, the others apply the BCType of each component. The x direction is
// filled on the interior rows first and the y direction then on every column,
// so corner cells get the y-rule applied to x-ghost values. This is what
// AMReX produces for a domain that is periodic in x and walled in y.
void fillBoundary(Field& f, const Geometry& g, const BCSpec& bc, int n0 = 0, int ncomp = -1);

} // namespace r13
