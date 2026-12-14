// r13tf: two-fluid 5/10/13-moment plasma models with the R13 regularisation.
//
// Usage:  r13tf<1d|2d> <input deck> [name=value ...]
//
// The deck uses the AMReX ParmParse format; values given on the
// command line after the deck override those in the deck.

#include "io/Inputs.H"
#include "solver/Solver.H"

#include <filesystem>
#include <iostream>
#include <string>

int main(int argc, char* argv[])
{
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <input deck> [name=value ...]\n";
        return 1;
    }
    r13::Inputs in;
    in.readFile(argv[1]);
    for (int a = 2; a < argc; ++a) in.addLine(argv[a]);
    const std::filesystem::path deck(argv[1]);
    in.addLine("r13.deckDir = \"" + deck.parent_path().string() + "\"");

    r13::Solver solver(in);
    solver.run();
    return 0;
}
