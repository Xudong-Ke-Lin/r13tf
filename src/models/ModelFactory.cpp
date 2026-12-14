#include "ModelFactory.H"
#include "ElectronPoisson.H"
#include "TwoFluid10M.H"
#include "TwoFluid13M.H"
#include "TwoFluid5M.H"

#include <cstdlib>
#include <iostream>

namespace r13 {

std::unique_ptr<Model> makeModel(const Inputs& in)
{
    int nSharp = 0;
    in.query("mat.numberOfSharpMaterials", nSharp);
    std::string name;
    in.get(nSharp > 0 ? "mat.sharpProblem" : "mat.diffuseProblem", name);
    if (name == "TwoFluid13MPlasma") return std::make_unique<TwoFluid13M>(in);
    if (name == "TwoFluid10MPlasma") return std::make_unique<TwoFluid10M>(in);
    if (name == "TwoFluidPlasma") return std::make_unique<TwoFluid5M>(in);
    if (name == "Electron13MePoisson") return std::make_unique<Electron13MPoisson>(in);
    if (name == "Electron10MePoisson") return std::make_unique<Electron10MPoisson>(in);
    std::cerr << "Problem class " << name << " is not part of this release\n";
    std::exit(1);
}

} // namespace r13
