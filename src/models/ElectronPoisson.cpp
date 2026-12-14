#include "ElectronPoisson.H"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace r13 {

namespace {
[[noreturn]] void fail(const std::string& m) { std::cerr << m << std::endl; std::exit(1); }
}

// ===========================================================================
// Electron13MePoisson

Electron13MPoisson::Electron13MPoisson(const Inputs& in) : TwoFluidBase(in)
{
    int b = 0;
    if (in.query("swi.useHeatFlux", b)) m_heatFlux = (b != 0);
    in.query("swi.closure", m_closure);
    in.query("sim.Kn", m_Kn);
    if (m_heatFlux && !m_resistivity) fail("Resistivity needs to be positive because heat flux is defined there");
    in.query("sim.regPrandtl", m_regPr);
    in.query("sim.regNuFactor", m_regNuFactor);
    in.query("sim.regNuFloor", m_regNuFloor);
    if (in.query("sim.neutralGas", b)) m_neutralGas = (b != 0);
    if (in.query("sim.collisions", b)) m_collisions = (b != 0);
    std::string law = "coulomb";
    in.query("sim.collisionLaw", law);
    if (law == "maxwell") m_nuMaxwell = true;
    else if (law != "coulomb") fail("sim.collisionLaw must be \"coulomb\" or \"maxwell\"");
    if (!(m_closure == "None" || m_closure == "GradReg" || m_closure == "GradRegFull" || m_closure == "Pearson"))
        fail("Invalid closure " + m_closure);
    if (!m_implicitMaxwell) fail("m_solveMaxwellImplicit should be true");
    std::cout << "Electron13MePoisson: closure = " << m_closure << ", Pr = " << m_regPr << ", a = " << m_regNuFactor
              << ", floor = " << m_regNuFloor << ", law = " << law << ", neutralGas = " << m_neutralGas
              << ", collisions = " << m_collisions << "\n";

    m_nCons = NCONS;
    m_names = {"rho_i", "rho_e", "mom_e_x", "E_e", "E_e_x", "H_e_x",
               "B_x", "B_y", "B_z", "E_x", "E_y", "E_z",
               "u_e_x", "p_e", "p_e_x", "q_e_x", "p_gas"};
    MAG = MAG_X;
    ELEC = ELEC_X;
    finishSetup();
}

std::string Electron13MPoisson::name() const
{
    if (m_closure == "GradReg") return "Electron13MePoissonGradReg";
    if (m_closure == "GradRegFull") return "Electron13MePoissonGradRegFull";
    if (m_closure == "Pearson") return "Electron13MePoissonPearson";
    return "Electron13MePoissonGrad";
}

Real Electron13MPoisson::chargeDensity(const State& U) const
{
    return m_clight * m_clight / l_r * (r_i * U(RHO_I) + r_e * U(RHO_E));
}

void Electron13MPoisson::consToPrim(State& U) const
{
    const Real rho_e = U(RHO_E);
    const Real vel = U(MOM_E) / rho_e;
    U(VEL_E) = vel;
    Real ke = vel * vel;
    ke *= 0.5 * rho_e;
    U(PRE_E) = (U(ENE_E) - ke) / 1.5;
    U(PRE_E_X) = U(ENE_E_X) - 2.0 * ke;
    U(Q_E) = U(H_E) - U(ENE_E) * U(VEL_E) - U(PRE_E_X) * U(VEL_E);
    U(PRE_GAS) = U(PRE_E);
}

void Electron13MPoisson::primToCons(State& U) const
{
    const Real rho_e = U(RHO_E);
    const Real vel = U(VEL_E);
    U(MOM_E) = rho_e * vel;
    Real ke = vel * vel;
    ke *= 0.5 * rho_e;
    U(ENE_E) = 1.5 * U(PRE_E) + ke;
    U(ENE_E_X) = U(PRE_E_X) + 2.0 * ke;
    U(H_E) = U(Q_E) + U(ENE_E) * U(VEL_E) + U(PRE_E_X) * U(VEL_E);
}

void Electron13MPoisson::initialState(const PointData& pd, State& U) const
{
    State W;
    W(RHO_I) = 1.0;
    W(RHO_E) = pd.rho;
    W(VEL_E) = pd.jx;
    W(ELEC_X) = pd.Ex; W(ELEC_X + 1) = pd.Ey; W(ELEC_X + 2) = pd.Ez;
    W(PRE_GAS) = pd.p;
    W(PRE_E) = pd.p;
    W(PRE_E_X) = pd.p;
    primToCons(W);
    U = W;
}

Real Electron13MPoisson::maxWaveIon(const State& W) const
{
    const Real soundSpeed = std::sqrt(gamma * W(PRE_E) / W(RHO_E));
    Real waveSpeed = soundSpeed;
    for (int d = 0; d < DIM; ++d)
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_E + d) / W(RHO_E)) + 1.65 * soundSpeed);
    return waveSpeed;
}

Real Electron13MPoisson::sourceTimeStep(const State& U, const Real* dx) const
{
    State W = U;
    consToPrim(W);
    const Real n_e = W(RHO_E) * mass;
    const Real T_e = W(PRE_E) / n_e;
    const Real Kn = (mass * T_e) / getRegNuEff(n_e, T_e);
    Real dt = 1e20;
    for (int d = 0; d < DIM; ++d)
        if (m_closure == "GradReg") dt = std::min(dt, 0.5 * dx[d] * dx[d] / (16. / 5. * Kn));
    return dt;
}

void Electron13MPoisson::physicalFlux(const State& W, int d, State& F) const
{
    const Real rho_e = W(RHO_E), vel_e = W(VEL_E), p_e = W(PRE_E), p_e_x = W(PRE_E_X), q_e = W(Q_E);
    const Real sigma = p_e_x - p_e;
    Real q_xxx = 6. / 5. * q_e;
    Real r_xx = 5. / 2. * p_e * p_e / rho_e + 7. / 2. * p_e * sigma / rho_e;
    if (m_closure == "Pearson") {
        const Real D = p_e_x + 3.0 * p_e;
        q_xxx = 4.0 * p_e_x / D * q_e;
        r_xx = 0.5 * (2.0 * p_e_x + 3.0 * p_e) * (p_e_x / rho_e + 8.0 * q_e * q_e / (D * D));
    }
    F(RHO_E) = W(MOM_E + d);
    F(MOM_E) = W(MOM_E) * vel_e;
    F(MOM_E) += p_e_x;
    F(ENE_E) = vel_e * (W(ENE_E) + p_e_x) + q_e;
    F(ENE_E_X) = rho_e * std::pow(vel_e, 3) + 3 * vel_e * p_e_x + q_xxx;
    F(H_E) = 2. * W(H_E) * vel_e - W(ENE_E) * vel_e * vel_e + q_xxx * vel_e + 0.5 * p_e_x * vel_e * vel_e + r_xx;
}

void Electron13MPoisson::twoFluidSource(State& U, const State& /*W*/, Real dt) const
{
    if (!m_neutralGas) {
        const Real rho_e = U(RHO_E), E_x = U(ELEC_X);
        const Real ke = 0.5 * U(MOM_E) * U(MOM_E) / rho_e;
        U(MOM_E) += dt * r_e * rho_e * E_x;
        const Real keNew = 0.5 * U(MOM_E) * U(MOM_E) / rho_e;
        U(ENE_E) += keNew - ke;
        U(ENE_E_X) += 2.0 * (keNew - ke);
        U(H_E) += dt * (E_x * U(ENE_E) + E_x * U(ENE_E_X)) * r_e / l_r;
    }
    if (m_collisions) {
        // BGK relaxation of sigma_xx and q_x at nu_eff, integrated exactly.
        State P = U;
        consToPrim(P);
        const Real n_e = mass * P(RHO_E);
        const Real T_e = P(PRE_E) / n_e;
        const Real decay = std::exp(-getRegNuEff(n_e, T_e) * dt);
        P(PRE_E_X) = P(PRE_E) + (P(PRE_E_X) - P(PRE_E)) * decay;
        P(Q_E) *= decay;
        primToCons(P);
        for (int n = 0; n < NCONS; ++n) U(n) = P(n);
    }
}

void Electron13MPoisson::regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    if (DIM != 1) fail("Electron13MePoisson regularisation is one-dimensional only");
    const int nx = U.nx();
    struct W1 { Real rho, n, u, p, pxx, sigma, q, theta, T; };
    std::vector<W1> w(nx + 2);
    for (int i = -1; i <= nx; ++i) {
        State S;
        for (int n = 0; n < NCONS; ++n) S(n) = U(i, 0, n);
        consToPrim(S);
        W1& a = w[i + 1];
        a.rho = std::max(S(RHO_E), 1.0e-14);
        a.n = std::max(mass * a.rho, 1.0e-14);
        a.u = S(VEL_E);
        a.p = std::max(S(PRE_E), 1.0e-14);
        a.pxx = std::max(S(PRE_E_X), 1.0e-14);
        a.sigma = a.pxx - a.p;
        a.q = S(Q_E);
        a.theta = a.p / a.rho;
        a.T = a.p / a.n;
    }
    std::vector<Real> fE(nx + 1), fH(nx + 1);
    for (int i = 0; i <= nx; ++i) {
        const W1& L = w[i];
        const W1& R = w[i + 1];
        const Real rhoF = std::max(0.5 * (L.rho + R.rho), 1.0e-14);
        const Real nF = std::max(0.5 * (L.n + R.n), 1.0e-14);
        const Real uF = 0.5 * (L.u + R.u);
        const Real pF = std::max(0.5 * (L.p + R.p), 1.0e-14);
        const Real thetaF = std::max(0.5 * (L.theta + R.theta), 1.0e-14);
        const Real TF = std::max(0.5 * (L.T + R.T), 1.0e-14);
        const Real sigmaF = 0.5 * (L.sigma + R.sigma);
        const Real qF = 0.5 * (L.q + R.q);
        const Real invDx = 1.0 / dx[0];
        const Real dpdx = (R.p - L.p) * invDx;
        const Real dsigmadx = (R.sigma - L.sigma) * invDx;
        const Real dqdx = (R.q - L.q) * invDx;
        const Real dthetadx = (R.theta - L.theta) * invDx;
        const Real dudx = (R.u - L.u) * invDx;
        const Real invPrNu = 1.0 / getRegNuEff(nF, TF);
        const Real mxxx = -9.0 / 5.0 * invPrNu *
            (thetaF * dsigmadx - thetaF * sigmaF / pF * dpdx + sigmaF * dthetadx + 8.0 / 15.0 * qF * dudx);
        const Real RxxHalf_DeltaSixth = -16.0 / 5.0 * invPrNu *
            (thetaF * dqdx - thetaF * qF / pF * dpdx + 21.0 / 8.0 * qF * dthetadx + 5.0 / 6.0 * thetaF * sigmaF * dudx)
            + 0.25 * sigmaF * sigmaF / rhoF;
        fE[i] = mxxx;
        fH[i] = RxxHalf_DeltaSixth + uF * mxxx;
    }
    const Real dtdx = dt / dx[0];
    for (int i = 0; i < nx; ++i) {
        U1(i, 0, ENE_E_X) += dtdx * (fE[i] - fE[i + 1]);
        U1(i, 0, H_E) += dtdx * (fH[i] - fH[i + 1]);
    }
}

void Electron13MPoisson::resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    if (!m_heatFlux) fail("Should be true");
    const int nx = U.nx();
    auto prim = [&](int i) { State S; for (int n = 0; n < NCONS; ++n) S(n) = U(i, 0, n); consToPrim(S); return S; };
    for (int i = 0; i < nx; ++i) {
        const State p = prim(i), pP = prim(i + 1), pM = prim(i - 1);
        const int d = 0;
        const Real n_e = p(RHO_E) * mass;
        const Real v = p(VEL_E);
        const Real p_e = p(PRE_E);
        const Real s = p(PRE_E_X) - p_e;
        const Real q = p(Q_E);
        const Real theta = mass * p(PRE_E) / n_e;
        const Real n_eP = pP(RHO_E) * mass, n_eM = pM(RHO_E) * mass;
        const Real sP = pP(PRE_E_X) - pP(PRE_E), sM = pM(PRE_E_X) - pM(PRE_E);
        const Real qP = pP(Q_E), qM = pM(Q_E);
        const Real thetaP = mass * pP(PRE_E) / n_eP, thetaM = mass * pM(PRE_E) / n_eM;
        const Real vP = pP(VEL_E), vM = pM(VEL_E);
        const Real T_e = p_e / n_e;
        const Real Kn_e = std::pow(T_e, 1.5) / n_e;
        const Real R_p = 9. / 5. * Kn_e, R_q = 16. / 5. * Kn_e;
        const Real dX_s = (sP - sM) / (2.0 * dx[d]);
        const Real dXX_s = (sP - 2. * s + sM) / (dx[d] * dx[d]);
        const Real dX_q = (qP - qM) / (2.0 * dx[d]);
        const Real dXX_q = (qP - 2. * q + qM) / (dx[d] * dx[d]);
        const Real dX_v = (vP - vM) / (2.0 * dx[d]);
        const Real dX_theta = (thetaP - thetaM) / (2.0 * dx[d]);
        Real& E = U1(i, 0, ENE_E_X);
        Real& H = U1(i, 0, H_E);
        E += dt * R_p * theta * dXX_s;
        H += dt * R_q * theta * dXX_q;
        H += dt * R_p * theta * dXX_s * v;
        E += dt * R_p * dX_theta / (2.0 * theta) * dX_s;
        H += dt * R_q * dX_theta / (2.0 * theta) * dX_q;
        H += dt * R_p * dX_theta / (2.0 * theta) * dX_s * v;
        H += dt * R_p * theta * dX_s * dX_v;
    }
}

bool Electron13MPoisson::isOddReflection(int n, int d) const
{
    if (n == MOM_E + d) return true;
    if ((n == ELEC_X || n == ELEC_X + 1 || n == ELEC_X + 2) && n != ELEC + d) return true;
    return false;
}

// ===========================================================================
// Electron10MePoisson

Electron10MPoisson::Electron10MPoisson(const Inputs& in) : TwoFluidBase(in)
{
    int b = 0;
    if (in.query("swi.useHeatFlux", b)) m_heatFlux = (b != 0);
    in.query("swi.closure", m_closure);
    if (m_closure == "GaussianReg") in.query("sim.Kn", m_Kn);
    if (m_heatFlux || m_closure == "LandauReg") {
        in.query("sim.kappa", m_kappa);
        in.query("swi.landauVariant", m_landauVariant);
        if (m_landauVariant != "trace_free" && m_landauVariant != "energy_cons")
            fail("swi.landauVariant must be trace_free or energy_cons");
        std::cout << "kappa is " << m_kappa << ", Landau closure variant is " << m_landauVariant << "\n";
        if (m_heatFlux && !m_resistivity) fail("Resistivity needs to be positive because heat flux is defined there");
    }
    if (!(m_closure == "None" || m_closure == "GaussianReg" || m_closure == "LandauReg")) fail("Invalid closure " + m_closure);
    if (!m_implicitMaxwell) fail("m_solveMaxwellImplicit should be true");

    m_nCons = NCONS;
    m_names = {"rho_i", "rho_e", "mom_e_x", "E_e", "E_e_x",
               "B_x", "B_y", "B_z", "E_x", "E_y", "E_z",
               "u_e_x", "p_e", "p_e_x", "p_gas"};
    MAG = MAG_X;
    ELEC = ELEC_X;
    finishSetup();
}

std::string Electron10MPoisson::name() const
{
    if (m_closure == "GaussianReg") return "Electron10MePoissonGaussianReg";
    if (m_closure == "LandauReg") return "Electron10MePoissonLandauReg";
    return "Electron10MePoisson";
}

Real Electron10MPoisson::chargeDensity(const State& U) const
{
    return m_clight * m_clight / l_r * (r_i * U(RHO_I) + r_e * U(RHO_E));
}

void Electron10MPoisson::consToPrim(State& U) const
{
    const Real rho_e = U(RHO_E);
    const Real vel = U(MOM_E) / rho_e;
    U(VEL_E) = vel;
    Real ke = vel * vel;
    ke *= 0.5 * rho_e;
    U(PRE_E) = (U(ENE_E) - ke) / 1.5;
    U(PRE_E_X) = U(ENE_E_X) - 2.0 * ke;
    U(PRE_GAS) = U(PRE_E);
}

void Electron10MPoisson::primToCons(State& U) const
{
    const Real rho_e = U(RHO_E);
    const Real vel = U(VEL_E);
    U(MOM_E) = rho_e * vel;
    Real ke = vel * vel;
    ke *= 0.5 * rho_e;
    U(ENE_E) = 1.5 * U(PRE_E) + ke;
    U(ENE_E_X) = U(PRE_E_X) + 2.0 * ke;
}

void Electron10MPoisson::initialState(const PointData& pd, State& U) const
{
    State W;
    W(RHO_I) = 1.0;
    W(RHO_E) = pd.rho;
    W(VEL_E) = pd.jx;
    W(ELEC_X) = pd.Ex; W(ELEC_X + 1) = pd.Ey; W(ELEC_X + 2) = pd.Ez;
    W(PRE_GAS) = pd.p;
    W(PRE_E) = pd.p;
    W(PRE_E_X) = pd.p;
    primToCons(W);
    U = W;
}

Real Electron10MPoisson::maxWaveIon(const State& W) const
{
    const Real soundSpeed = std::sqrt(gamma * W(PRE_E) / W(RHO_E));
    Real waveSpeed = soundSpeed;
    for (int d = 0; d < DIM; ++d)
        waveSpeed = std::max(waveSpeed, std::abs(W(MOM_E + d) / W(RHO_E)) + 1.65 * soundSpeed);
    return waveSpeed;
}

Real Electron10MPoisson::sourceTimeStep(const State& U, const Real* dx) const
{
    const Real pi = std::acos(-1.0);
    const Real chi = 2. * std::sqrt(2. / pi);
    State W = U;
    consToPrim(W);
    const Real n_e = W(RHO_E) * mass;
    const Real T_e = W(PRE_E) / n_e;
    const Real vth_e = std::sqrt(T_e * mass);
    const Real diffusivity = chi / m_kappa * vth_e;
    const Real Kn = (std::pow(T_e, 1.5) / n_e) * (mass * T_e);
    Real dt = 1e20;
    for (int d = 0; d < DIM; ++d) {
        if (m_closure == "GaussianReg") dt = std::min(dt, 0.5 * dx[d] * dx[d] / (3. * Kn));
        if (m_heatFlux || m_closure == "LandauReg") dt = std::min(dt, 0.5 * dx[d] * dx[d] / diffusivity);
    }
    return dt;
}

void Electron10MPoisson::physicalFlux(const State& W, int d, State& F) const
{
    const Real rho_e = W(RHO_E), vel_e = W(VEL_E), p_e_x = W(PRE_E_X);
    F(RHO_E) = W(MOM_E + d);
    F(MOM_E) = W(MOM_E) * vel_e;
    F(MOM_E) += p_e_x;
    F(ENE_E) = vel_e * (W(ENE_E) + p_e_x);
    F(ENE_E_X) = rho_e * std::pow(vel_e, 3) + 3 * vel_e * p_e_x;
}

void Electron10MPoisson::twoFluidSource(State& U, const State& /*W*/, Real dt) const
{
    const Real rho_e = U(RHO_E), E_x = U(ELEC_X);
    const Real ke = 0.5 * U(MOM_E) * U(MOM_E) / rho_e;
    U(MOM_E) += dt * r_e * rho_e * E_x;
    const Real keNew = 0.5 * U(MOM_E) * U(MOM_E) / rho_e;
    U(ENE_E) += keNew - ke;
    U(ENE_E_X) += 2.0 * (keNew - ke);
}

void Electron10MPoisson::regularisationUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    if (DIM != 1) fail("Electron10MePoisson regularisation is one-dimensional only");
    const int nx = U.nx();
    struct W1 { Real rho, p, pxx, theta, theta_xx, T; };
    std::vector<W1> w(nx + 2);
    const Real me = 1.0 / mass;
    for (int i = -1; i <= nx; ++i) {
        State S;
        for (int n = 0; n < NCONS; ++n) S(n) = U(i, 0, n);
        consToPrim(S);
        W1& a = w[i + 1];
        a.rho = std::max(S(RHO_E), 1.0e-14);
        a.p = std::max(S(PRE_E), 1.0e-14);
        a.pxx = std::max(S(PRE_E_X), 1.0e-14);
        a.theta = a.p / a.rho;
        a.theta_xx = a.pxx / a.rho;
        a.T = me * a.theta;
    }
    std::vector<Real> fE(nx + 1), fEx(nx + 1);
    for (int i = 0; i <= nx; ++i) {
        const W1& L = w[i];
        const W1& R = w[i + 1];
        const Real rhoF = std::max(0.5 * (L.rho + R.rho), 1.0e-14);
        const Real pF = 0.5 * (L.p + R.p);
        const Real pxxF = 0.5 * (L.pxx + R.pxx);
        const Real thetaF = pF / rhoF;
        const Real invDx = 1.0 / dx[0];
        const Real dTheta_dx = (R.theta - L.theta) * invDx;
        const Real dTheta_xx_dx = (R.theta_xx - L.theta_xx) * invDx;
        const Real n_e = std::max(mass * rhoF, 1.0e-14);
        const Real T_e = std::max(me * thetaF, 1.0e-14);
        const Real invNu = std::min(std::sqrt(me) * std::pow(T_e, 1.5) / n_e, m_Kn);
        const Real Pr = 2. / 3.;
        fEx[i] = -3.0 * pxxF * invNu / Pr * dTheta_xx_dx;
        fE[i] = -pxxF * invNu * dTheta_xx_dx - 1.5 * pxxF * invNu / Pr * dTheta_dx;
    }
    const Real dtdx = dt / dx[0];
    for (int i = 0; i < nx; ++i) {
        U1(i, 0, ENE_E) += dtdx * (fE[i] - fE[i + 1]);
        U1(i, 0, ENE_E_X) += dtdx * (fEx[i] - fEx[i + 1]);
    }
}

void Electron10MPoisson::resistiveUpdate(const Field& U, Real dt, const Real* dx, Field& U1) const
{
    if (!m_heatFlux) fail("Should be true");
    const int nx = U.nx();
    const Real pi = 4.0 * std::atan(1.0);
    const Real k_e = m_kappa;
    auto prim = [&](int i) { State S; for (int n = 0; n < NCONS; ++n) S(n) = U(i, 0, n); consToPrim(S); return S; };
    for (int i = 0; i < nx; ++i) {
        const State p = prim(i), pP = prim(i + 1), pM = prim(i - 1);
        const int d = 0;
        if (m_landauVariant == "trace_free") {
            const Real n_e = p(RHO_E) * mass;
            const Real T_e = p(PRE_E) / n_e;
            const Real s = p(PRE_E_X) - p(PRE_E);
            const Real sP = pP(PRE_E_X) - pP(PRE_E);
            const Real sM = pM(PRE_E_X) - pM(PRE_E);
            const Real vth_e = std::sqrt(T_e * mass);
            const Real chi = 2. * std::sqrt(2. / pi);
            const Real dXX = (sP - 2. * s + sM) / (dx[d] * dx[d]);
            U1(i, 0, ENE_E_X) += dt * chi / k_e * vth_e * dXX;
        } else {
            const Real n_e = p(RHO_E) * mass;
            const Real T_e = p(PRE_E) / n_e, T_e_x = p(PRE_E_X) / n_e;
            const Real n_eP = pP(RHO_E) * mass, n_eM = pM(RHO_E) * mass;
            const Real T_eP = pP(PRE_E) / n_eP, T_e_xP = pP(PRE_E_X) / n_eP;
            const Real T_eM = pM(PRE_E) / n_eM, T_e_xM = pM(PRE_E_X) / n_eM;
            const Real vth_e = std::sqrt(T_e * mass);
            const Real chi = 2. * std::sqrt(2. / pi) / 3.;
            const Real dXX_T = (T_eP - 2. * T_e + T_eM) / (dx[d] * dx[d]);
            const Real dXX_Tx = (T_e_xP - 2. * T_e_x + T_e_xM) / (dx[d] * dx[d]);
            U1(i, 0, ENE_E) += dt * chi / k_e * n_e * vth_e * (1.5 * dXX_T + dXX_Tx);
            U1(i, 0, ENE_E_X) += 3.0 * dt * chi / k_e * n_e * vth_e * dXX_Tx;
        }
    }
}

bool Electron10MPoisson::isOddReflection(int n, int d) const
{
    if (n == MOM_E + d) return true;
    if ((n == ELEC_X || n == ELEC_X + 1 || n == ELEC_X + 2) && n != ELEC + d) return true;
    return false;
}

} // namespace r13
