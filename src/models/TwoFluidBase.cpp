#include "TwoFluidBase.H"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

namespace r13 {

Real readAdiabaticIndex(const Inputs& in)
{
    int nSharp = 0;
    in.query("mat.numberOfSharpMaterials", nSharp);
    std::string file;
    in.query(nSharp > 0 ? "mat.sharpMaterialSettingsFiles" : "mat.diffuseMaterialSettingsFiles", file);
    std::string deckDir;
    in.query("r13.deckDir", deckDir);

    namespace fs = std::filesystem;
    std::vector<fs::path> candidates;
    if (!file.empty()) {
        candidates.push_back(file);
        if (!deckDir.empty()) candidates.push_back(fs::path(deckDir) / file);
        candidates.push_back(fs::path("inputs") / "MaterialData" / fs::path(file).filename());
        if (!deckDir.empty()) candidates.push_back(fs::path(deckDir) / "MaterialData" / fs::path(file).filename());
    }
    for (const auto& p : candidates) {
        std::ifstream f(p);
        if (!f) continue;
        std::string line;
        while (std::getline(f, line)) {
            const auto c = line.find('#');
            if (c != std::string::npos) line = line.substr(0, c);
            const auto eq = line.find('=');
            if (eq == std::string::npos) continue;
            std::string key = line.substr(0, eq);
            key.erase(0, key.find_first_not_of(" \t"));
            key.erase(key.find_last_not_of(" \t") + 1);
            if (key != "adiabaticIndex") continue;
            std::string val = line.substr(eq + 1);
            const auto sc = val.find(';');
            if (sc != std::string::npos) val = val.substr(0, sc);
            return std::strtod(val.c_str(), nullptr);
        }
    }
    std::cout << "Material file '" << file << "' not found: using adiabaticIndex = 1.666666666667\n";
    return 1.666666666667;
}

TwoFluidBase::TwoFluidBase(const Inputs& in)
{
    in.query("mat.numericalFlux", m_fluxMethod);
    if (m_fluxMethod == "FORCEalpha") {
        alpha = 5.0;
        in.query("mat.forceAlpha", alpha);
        if (alpha <= 0.0) { std::cerr << "mat.forceAlpha must be positive\n"; std::exit(1); }
    }
    in.query("sim.divClean", m_divClean);
    int recPrim = 0;
    in.query("sim.reconstructOnPrimitive", recPrim);
    if (recPrim) { std::cerr << "sim.reconstructOnPrimitive = 1 is not supported\n"; std::exit(1); }
    int resist = 0;
    in.query("sim.solveResistiveTerms", resist);
    m_resistivity = (resist != 0);

    in.query("sim.massRatio", mass);
    in.query("sim.speedLight", m_clight);
    in.query("sim.chargeToMassRatio", r_i);
    in.query("sim.larmorRadius", l_r);
    in.query("sim.debyeLength", lambda_d);
    r_e = -r_i * mass;

    int impl = 0;
    in.query("swi.solveMaxwellImplicit", impl);
    m_implicitMaxwell = (impl != 0);

    if (m_divClean == "hyperbolic" || m_divClean == "mixed") {
        std::cerr << "sim.divClean = " << m_divClean << " is not supported by this code\n";
        std::exit(1);
    }
    if (m_divClean == "projection" || m_divClean == "projectionNotGOL" || m_divClean == "projectionPoisson") {
        if (!m_implicitMaxwell) {
            std::cerr << "solveMaxwellImplicit needs to be true for projection methods\n";
            std::exit(1);
        }
    } else if (m_divClean != "none") {
        std::cerr << "Invalid divergence cleaning method " << m_divClean << "\n";
        std::exit(1);
    }
    gamma = readAdiabaticIndex(in);
    in.query("sim.emSourceSubSteps", m_emSubSteps);
    if (m_emSubSteps < 1) m_emSubSteps = 1;
}

void TwoFluidBase::addSourceTerms(State& U, Real dt) const
{
    const Real dtEM = dt / static_cast<Real>(m_emSubSteps);
    for (int s = 0; s < m_emSubSteps; ++s) {
        State W = U;
        consToPrim(W);
        twoFluidSource(U, W, dtEM);
    }
}

void TwoFluidBase::finishSetup()
{
    // Conservative fluid variables are those below MAG (the last six
    // conservative variables are B and E), as m_conservativeVariablesFluid.
    m_reconVars.clear();
    m_updatedVars.clear();
    const int nRec = m_implicitMaxwell ? MAG : m_nCons;
    for (int n = 0; n < nRec; ++n) m_reconVars.push_back(n);
    for (int n = 0; n < m_nCons; ++n)
        if (!(m_implicitMaxwell && n >= MAG)) m_updatedVars.push_back(n);
}

void TwoFluidBase::forceFluxFluid(const State& WL, const State& WR, int d, Real dt,
                                  const Real* dx, State& F) const
{
    State FL, FR;
    physicalFlux(WL, d, FL);
    physicalFlux(WR, d, FR);
    State Uh;
    for (int n = 0; n < MAG; ++n)
        Uh(n) = 0.5 * (WL(n) + WR(n)) - 0.5 * (alpha * dt / dx[d]) * (FR(n) - FL(n));
    consToPrim(Uh);
    State FRI;
    physicalFlux(Uh, d, FRI);
    for (int n = 0; n < MAG; ++n) {
        const Real fluxLF = 0.5 * (dx[d] / (alpha * dt)) * (WL(n) - WR(n)) + 0.5 * (FR(n) + FL(n));
        F(n) = 0.5 * (fluxLF + FRI(n));
    }
}

void TwoFluidBase::rankineHugoniotMaxwell(const State& WL, const State& WR, int d, State& F) const
{
    const Real c = m_clight;
    const int by = MAG + (1 + d) % 3, bz = MAG + (2 + d) % 3;
    const int ey = ELEC + (1 + d) % 3, ez = ELEC + (2 + d) % 3;
    const Real B_y_star = 0.5 * (WR(by) + WL(by)) + 0.5 / c * (WR(ez) - WL(ez));
    const Real B_z_star = 0.5 * (WR(bz) + WL(bz)) - 0.5 / c * (WR(ey) - WL(ey));
    const Real E_y_star = 0.5 * (WR(ey) + WL(ey)) - 0.5 * c * (WR(bz) - WL(bz));
    const Real E_z_star = 0.5 * (WR(ez) + WL(ez)) + 0.5 * c * (WR(by) - WL(by));
    F(by) = -E_z_star;
    F(bz) = E_y_star;
    F(ey) = c * c * B_z_star;
    F(ez) = -c * c * B_y_star;
    F(MAG + d) = 0.0;
    F(ELEC + d) = 0.0;
}

void TwoFluidBase::numericalFlux(const State& UL, const State& UR, int d, Real dt,
                                 const Real* dx, State& F) const
{
    // Copy the conservative entries and compute primitives (TwoFluid13MPlasma::getNumericalFlux).
    State WL, WR;
    for (int n = 0; n < m_nCons; ++n) { WL(n) = UL(n); WR(n) = UR(n); }
    consToPrim(WL);
    consToPrim(WR);
    if (m_fluxMethod == "FORCE" || m_fluxMethod == "FORCEalpha") {
        forceFluxFluid(WL, WR, d, dt, dx, F);
    } else {
        std::cerr << "mat.numericalFlux = " << m_fluxMethod << " is not supported (use FORCEalpha)\n";
        std::exit(1);
    }
    if (!m_implicitMaxwell) rankineHugoniotMaxwell(WL, WR, d, F);
}

Real TwoFluidBase::timeStep(const State& U, const Real* dx) const
{
    State W = U;
    consToPrim(W);
    const Real ion = maxWaveIon(W), ele = maxWaveElectron(W);
    if (!std::isfinite(ion) || !std::isfinite(ele)) {
        std::cerr << "Bad wave speed: ion " << ion << " electron " << ele << "\n";
        std::exit(1);
    }
    const Real waveSpeedFluid = std::max(ion, ele);
    Real waveSpeed = waveSpeedFluid;
    if (!m_implicitMaxwell) waveSpeed = m_clight;
    if (waveSpeedFluid > m_clight && m_divClean != "projectionPoisson") waveSpeed = m_clight;
    Real dt = 1e20;
    for (int d = 0; d < DIM; ++d) dt = std::min(dt, dx[d] / waveSpeed);
    return dt;
}

} // namespace r13
