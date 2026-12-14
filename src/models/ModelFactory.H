// Construct the model named in the deck (mat.sharpProblem, or
// mat.diffuseProblem when there are no sharp materials).

#pragma once

#include "Model.H"

#include <memory>

namespace r13 {

std::unique_ptr<Model> makeModel(const Inputs& in);

} // namespace r13
