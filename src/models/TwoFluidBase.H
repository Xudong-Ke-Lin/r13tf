// Parts shared by the two-fluid models:
// normalisation parameters, the FORCE-alpha fluid flux, the
// Rankine-Hugoniot (upwind) Maxwell flux and the hyperbolic time step.

#pragma once

#include "Model.H"

namespace r13 {

class TwoFluidBase : public Model {
public:
    explicit TwoFluidBase(const Inputs& in);

    void numericalFlux(const State& UL, const State& UR, int d, Real dt,
                       const Real* dx, State& F) const override;
    Real timeStep(const State& U, const Real* dx) const override;
    // TwoFluidPlasmaBase::addSourceTerms: sim.emSourceSubSteps calls of the
    // locally implicit source, each with fresh primitives.
    void addSourceTerms(State& U, Real dt) const override;

    Real massRatio() const { return mass; }

protected:
    // Largest characteristic-speed estimates used for the time step.
    virtual Real maxWaveIon(const State& W) const = 0;
    virtual Real maxWaveElectron(const State& W) const = 0;
    // EM source update: U conservative (updated), W the primitives of U.
    virtual void twoFluidSource(State& U, const State& W, Real dt) const = 0;

    // Call at the end of the derived constructor once MAG and ELEC are set:
    // fills the reconstructed and updated variable lists.
    void finishSetup();

    void forceFluxFluid(const State& WL, const State& WR, int d, Real dt, const Real* dx, State& F) const;
    void rankineHugoniotMaxwell(const State& WL, const State& WR, int d, State& F) const;

    // Normalisation (sim.* in the deck), as TwoFluidPlasmaBase::define.
    Real mass = 1836.0;      // sim.massRatio, m_i/m_e
    Real r_i = 1.0;          // sim.chargeToMassRatio
    Real r_e = -1836.0;      // -r_i*mass
    Real l_r = 1.0;          // sim.larmorRadius
    Real lambda_d = 1.0;     // sim.debyeLength (not used by the solver)
    Real alpha = 1.0;        // FORCE-alpha parameter (5 for "FORCEalpha")
    Real gamma = 1.666666666667;   // adiabaticIndex from the material file
    std::string m_fluxMethod = "HLLC";
    int m_emSubSteps = 1;    // sim.emSourceSubSteps
};

// Adiabatic index from a material file ("adiabaticIndex = 1.67;").
Real readAdiabaticIndex(const Inputs& in);

} // namespace r13
