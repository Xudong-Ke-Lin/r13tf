#include "InitialData.H"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>

namespace r13 {

namespace {

// std::uniform_real_distribution<double>(a, b) as implemented in libstdc++
// (generate_canonical with two 32-bit draws), written out so that the LHDI
// noise is the same with any standard library.
Real uniformLibstdcxx(std::mt19937& gen, Real a, Real b)
{
    const Real r = 4294967296.0;   // 2^32
    Real sum = 0.0, tmp = 1.0;
    for (int k = 0; k < 2; ++k) {
        sum += static_cast<Real>(gen() - std::mt19937::min()) * tmp;
        tmp *= r;
    }
    Real u = sum / tmp;
    if (u >= 1.0) u = std::nextafter(1.0, 0.0);
    return (u * (b - a)) + a;
}

// int seed = 12345 + xi + 1000*yi + 100000*zi with 32-bit wrap-around, as the
// original int arithmetic behaves, then reduced modulo 2^32 by mt19937.
std::uint32_t lhdiSeed(Real x, Real y, Real z)
{
    const auto xi = static_cast<std::int32_t>(std::round(x * 1e6));
    const auto yi = static_cast<std::int32_t>(std::round(y * 1e6));
    const auto zi = static_cast<std::int32_t>(std::round(z * 1e6));
    const std::uint32_t s = 12345u + static_cast<std::uint32_t>(xi)
                          + 1000u * static_cast<std::uint32_t>(yi)
                          + 100000u * static_cast<std::uint32_t>(zi);
    return s;
}

} // namespace

InitialData::InitialData(const Inputs& in, const Geometry& g) : m_geom(g)
{
    in.get("init.initialCondition", m_test);
    in.query("init.interfaceNormal", m_normal);
    in.query("sim.interface", m_interface);
    in.query("sim.chargeToMassRatio", m_q);
    in.query("sim.alpha", m_alpha);
    in.query("sim.k", m_k);

    int nStates = 0;
    in.get("state.initialStates", nStates);
    m_states.resize(nStates);
    for (int s = 0; s < nStates; ++s) {
        PointData& p = m_states[s];
        in.queryKth("state.rho", s, p.rho);
        in.queryKth("state.u", s, p.u);
        in.queryKth("state.v", s, p.v);
        in.queryKth("state.w", s, p.w);
        in.queryKth("state.Bx", s, p.Bx);
        in.queryKth("state.By", s, p.By);
        in.queryKth("state.Bz", s, p.Bz);
        in.queryKth("state.Ex", s, p.Ex);
        in.queryKth("state.Ey", s, p.Ey);
        in.queryKth("state.Ez", s, p.Ez);
        in.queryKth("state.jx", s, p.jx);
        in.queryKth("state.jy", s, p.jy);
        in.queryKth("state.jz", s, p.jz);
        in.queryKth("state.p", s, p.p);
        in.queryKth("state.pe", s, p.pe);
        in.queryKth("state.eta", s, p.eta);
    }

    // In 2D the z coordinate used in the seed is prob_hi_x + 1/(2 dx) for every
    // cell. This reproduces the initial noise of the runs in the paper.
    if (DIM == 2) {
        const Real invdx0 = 1.0 / ((g.hi[0] - g.lo[0]) / static_cast<Real>(g.n[0]));
        m_zOutOfBounds = g.hi[0] + (0 + 0.5) * invdx0;
    }

    const std::vector<std::string> known = {"RP", "Barton1", "VRP", "ReflectedWall", "LandauDamping",
                                            "HarrisReconnection2F", "HarrisReconnection2Fpaper", "LHDIes"};
    bool ok = false;
    for (const auto& k : known) ok = ok || (k == m_test);
    if (!ok) {
        std::cerr << "init.initialCondition = " << m_test << " is not part of this release\n";
        std::exit(1);
    }
}

PointData InitialData::pointData(Real x, Real y, Real z) const
{
    int s = 0;
    const Real pi = 4.0 * std::atan(1.0);
    if (m_test == "RP" || m_test == "Barton1" || m_test == "VRP" || m_test == "ReflectedWall") {
        if ((m_normal == "x" && x < m_interface) || (m_normal == "y" && y < m_interface) ||
            (m_normal == "z" && z < m_interface))
            s = 0;
        else
            s = 1;
        if (m_states.size() < 2) s = 0;
        return m_states[s];
    }
    if (m_test == "LandauDamping") {
        PointData p = m_states[0];
        const Real f_int = 1. + m_alpha * std::cos(m_k * x);
        p.rho = f_int;
        p.p = f_int;
        p.pe = f_int;
        p.u = p.v = p.w = 0.0;
        p.jx = p.jy = p.jz = 0.0;
        p.Ex = -m_alpha / m_k * std::sin(m_k * x);
        p.Ey = 0.0;
        p.Ez = 0.0;
        return p;
    }
    if (m_test == "HarrisReconnection2F" || m_test == "HarrisReconnection2Fpaper") {
        s = (-6.4 <= y && y <= 6.4) ? 1 : 0;
        if (m_states.size() < 2) s = 0;
        PointData p = m_states[s];
        const Real kx = 2.0 * pi / 25.6;
        const Real ky = pi / 12.8;
        const Real e = 0.1;
        p.rho = 1.0 / (std::cosh(2 * y) * std::cosh(2 * y)) + 0.2;
        p.p = 0.5 * (1.0 / (std::cosh(2 * y) * std::cosh(2 * y)) + 0.2);
        p.pe = (1. / 6.) * p.p;
        p.u = 0.0;
        p.v = 0.0;
        p.w = 0.0;
        p.Bx = std::tanh(2 * y);
        p.By = 0.0;
        p.Bz = 0.0;
        const Real J_z = -2.0 * (1.0 / (std::cosh(2 * y) * std::cosh(2 * y)));
        const Real n_e = p.rho;
        const Real q = m_q;
        if (m_test == "HarrisReconnection2Fpaper") {
            p.jz = -J_z / (n_e * q);
        } else {
            p.w = J_z / (n_e * q) * 5. / 6.;
            p.jz = -J_z / (n_e * q) * 1. / 6.;
        }
        p.Bx += -ky * e * std::sin(ky * y) * std::cos(kx * x);
        p.By += e * kx * std::sin(kx * x) * std::cos(ky * y);
        return p;
    }
    if (m_test == "LHDIes") {
        PointData p = m_states[0];
        const Real Ti = 10. / 22., Te = 1. / 22.;
        const Real e = 0.0001;
        const Real lambda = std::sqrt(Ti);
        const Real sech = 1.0 / (std::cosh(y / lambda) * std::cosh(y / lambda));
        const Real q = m_q;
        p.rho = sech + 0.001;
        p.p = 0.5 * p.rho;
        p.pe = (1. / 11.) * p.p;
        p.u = 0.0;
        p.v = 0.0;
        p.w = 0.0;
        p.Bx = 0.0;
        p.By = 0.0;
        p.Bz = std::tanh(y / lambda);
        const Real v_i_x = 2. * Ti * sech / (q * p.rho * lambda);
        const Real v_e_x = 2. * Te * sech / (-q * p.rho * lambda);
        p.u = v_i_x;
        p.jx = v_e_x;
        std::mt19937 gen(lhdiSeed(x, y, z));
        p.Bz += uniformLibstdcxx(gen, -1.5, 1.5) * e;
        return p;
    }
    return m_states[0];
}

void InitialData::fill(const Model& model, Field& U) const
{
    const Real loc3[3] = {-0.5 * std::sqrt(3.0 / 5.0), 0.0, 0.5 * std::sqrt(3.0 / 5.0)};
    const Real wt3[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    const Real loc1[1] = {0.0};
    const Real wt1[1] = {1.0};
    const Geometry& g = m_geom;
    const int nc = model.nCons();
    const int ngy = (DIM == 2) ? 3 : 1;
    const Real* locY = (DIM == 2) ? loc3 : loc1;
    const Real* wtY = (DIM == 2) ? wt3 : wt1;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < g.n[1]; ++j)
        for (int i = 0; i < g.n[0]; ++i) {
            const Real x = g.centre(0, i);
            const Real y = (DIM == 2) ? g.centre(1, j) : 0.0;
            const Real z = m_zOutOfBounds;
            std::vector<Real> integral(nc, 0.0);
            for (int a = 0; a < 3; ++a) {
                const Real xG = x + g.dx[0] * loc3[a];
                for (int b = 0; b < ngy; ++b) {
                    const Real yG = (DIM == 2) ? y + g.dx[1] * locY[b] : y;
                    const Real w = wt3[a] * wtY[b] * wt1[0];
                    State S;
                    model.initialState(pointData(xG, yG, z), S);
                    for (int n = 0; n < nc; ++n) integral[n] += w * S(n);
                }
            }
            for (int n = 0; n < nc; ++n) U(i, j, n) = integral[n];
        }
}

} // namespace r13
