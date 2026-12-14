#include "Plotfile.H"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace r13 {

namespace {

std::string boxString(const Geometry& g)
{
    std::ostringstream os;
    if (DIM == 1) os << "((0) (" << g.n[0] - 1 << ") (0))";
    else          os << "((0,0) (" << g.n[0] - 1 << "," << g.n[1] - 1 << ") (0,0))";
    return os.str();
}

[[noreturn]] void readFail(const std::string& dir, const std::string& msg)
{
    std::cerr << "Cannot restart from plotfile " << dir << ": " << msg << "\n";
    std::exit(1);
}

bool nextLine(std::istream& is, std::string& line)
{
    if (!std::getline(is, line)) return false;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return true;
}

} // namespace

void writePlotfile(const std::string& dir, const Geometry& g, Real time, int step,
                   const std::vector<std::string>& names, const Field& data)
{
    namespace fs = std::filesystem;
    const int nvar = static_cast<int>(names.size());
    fs::create_directories(fs::path(dir) / "Level_0");

    // Header
    {
        std::ofstream os(fs::path(dir) / "Header");
        os.precision(17);
        os << "HyperCLaw-V1.1\n" << nvar << '\n';
        for (const auto& s : names) os << s << '\n';
        os << DIM << '\n' << time << '\n' << 0 << '\n';
        for (int d = 0; d < DIM; ++d) os << g.lo[d] << ' ';
        os << '\n';
        for (int d = 0; d < DIM; ++d) os << g.hi[d] << ' ';
        os << '\n';
        os << '\n';                              // no refinement ratios
        os << boxString(g) << " \n";
        os << step << " \n";
        for (int d = 0; d < DIM; ++d) os << g.dx[d] << ' ';
        os << '\n';
        os << 0 << '\n' << 0 << '\n';            // coordinate system, boundary flag
        os << 0 << ' ' << 1 << ' ' << time << '\n';
        os << step << '\n';
        for (int d = 0; d < DIM; ++d) os << g.lo[d] << ' ' << g.hi[d] << '\n';
        os << "Level_0/Cell\n";
    }

    // Data file: FAB header line then the components, each in Fortran order.
    std::vector<double> vmin(nvar, std::numeric_limits<double>::max());
    std::vector<double> vmax(nvar, std::numeric_limits<double>::lowest());
    {
        std::ofstream os(fs::path(dir) / "Level_0" / "Cell_D_00000", std::ios::binary);
        os << "FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))"
           << boxString(g) << ' ' << nvar << '\n';
        std::vector<double> buf(static_cast<std::size_t>(g.n[0]) * g.n[1]);
        for (int n = 0; n < nvar; ++n) {
            std::size_t k = 0;
            for (int j = 0; j < g.n[1]; ++j)
                for (int i = 0; i < g.n[0]; ++i) {
                    const double v = data(i, j, n);
                    buf[k++] = v;
                    vmin[n] = std::min(vmin[n], v);
                    vmax[n] = std::max(vmax[n], v);
                }
            os.write(reinterpret_cast<const char*>(buf.data()),
                     static_cast<std::streamsize>(buf.size() * sizeof(double)));
        }
    }

    // FabArray header (VisMF version 1).
    {
        std::ofstream os(fs::path(dir) / "Level_0" / "Cell_H");
        os << 1 << '\n' << 1 << '\n' << nvar << '\n' << 0 << '\n';
        os << "(1 0\n" << boxString(g) << "\n)\n";
        os << 1 << '\n' << "FabOnDisk: Cell_D_00000 0\n\n";
        os.setf(std::ios::scientific, std::ios::floatfield);
        os.precision(15);
        os << 1 << ',' << nvar << '\n';
        for (int n = 0; n < nvar; ++n) os << vmin[n] << ',';
        os << "\n\n";
        os << 1 << ',' << nvar << '\n';
        for (int n = 0; n < nvar; ++n) os << vmax[n] << ',';
        os << '\n';
    }
}

void readPlotfile(const std::string& dir, const Geometry& g, const std::vector<std::string>& names,
                  Field& data, Real& time, int& step)
{
    namespace fs = std::filesystem;
    const std::size_t ncell = static_cast<std::size_t>(g.n[0]) * g.n[1];

    // Header: version, variable names, dimension, time, level, domain, box, step.
    std::ifstream hs(fs::path(dir) / "Header");
    if (!hs) readFail(dir, "no Header file");
    std::string line;
    int nvar = 0, dim = 0, finest = -1;
    if (!nextLine(hs, line) || line.rfind("HyperCLaw", 0) != 0) readFail(dir, "not an AMReX plotfile");
    if (!nextLine(hs, line)) readFail(dir, "truncated Header");
    nvar = std::atoi(line.c_str());
    std::vector<std::string> fileNames(static_cast<std::size_t>(std::max(nvar, 0)));
    for (auto& s : fileNames)
        if (!nextLine(hs, s)) readFail(dir, "truncated Header");
    if (!nextLine(hs, line)) readFail(dir, "truncated Header");
    dim = std::atoi(line.c_str());
    if (dim != DIM) readFail(dir, "it is " + std::to_string(dim) + "D, this executable is " + std::to_string(DIM) + "D");
    if (!nextLine(hs, line)) readFail(dir, "truncated Header");
    time = std::strtod(line.c_str(), nullptr);
    if (!nextLine(hs, line)) readFail(dir, "truncated Header");
    finest = std::atoi(line.c_str());
    if (finest != 0) readFail(dir, "it has more than one level");
    for (int k = 0; k < 2; ++k) {           // prob_lo, prob_hi
        if (!nextLine(hs, line)) readFail(dir, "truncated Header");
        std::istringstream ls(line);
        for (int d = 0; d < DIM; ++d) {
            double v = 0.0;
            ls >> v;
            const double ref = (k == 0) ? g.lo[d] : g.hi[d];
            if (std::abs(v - ref) > 1e-12 * std::max(1.0, std::abs(ref))) readFail(dir, "its domain differs from the deck");
        }
    }
    if (!nextLine(hs, line)) readFail(dir, "truncated Header");   // refinement ratios (none)
    if (!nextLine(hs, line) || line.rfind("((", 0) != 0) readFail(dir, "unexpected domain box line");
    while (!line.empty() && line.back() == ' ') line.pop_back();
    if (line.find(boxString(g)) == std::string::npos) readFail(dir, "its grid " + line + " differs from the deck " + boxString(g));
    if (!nextLine(hs, line)) readFail(dir, "truncated Header");
    step = std::atoi(line.c_str());

    // One FAB holding the whole domain.
    std::ifstream ch(fs::path(dir) / "Level_0" / "Cell_H");
    if (!ch) readFail(dir, "no Level_0/Cell_H file");
    int nFab = 0;
    std::string fabFile;
    while (nextLine(ch, line)) {
        if (line.rfind("FabOnDisk:", 0) == 0) {
            ++nFab;
            std::istringstream ls(line.substr(10));
            long offset = -1;
            ls >> fabFile >> offset;
            if (offset != 0) readFail(dir, "the data do not start at the beginning of " + fabFile);
        }
    }
    if (nFab != 1) readFail(dir, "it holds " + std::to_string(nFab) + " boxes, only single-box plotfiles written by this code can be read");

    std::ifstream ds(fs::path(dir) / "Level_0" / fabFile, std::ios::binary);
    if (!ds) readFail(dir, "cannot open Level_0/" + fabFile);
    if (!nextLine(ds, line)) readFail(dir, "empty data file");
    if (line.find("(8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1))") == std::string::npos)
        readFail(dir, "the data are not little-endian 64-bit reals");
    {
        const std::uint16_t probe = 1;
        unsigned char first = 0;
        std::memcpy(&first, &probe, 1);
        if (first != 1) readFail(dir, "this machine is not little-endian");
    }
    if (line.find(boxString(g)) == std::string::npos) readFail(dir, "the data box differs from the deck");
    std::vector<double> buf(ncell * static_cast<std::size_t>(nvar));
    ds.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(buf.size() * sizeof(double)));
    if (!ds) readFail(dir, "the data file is shorter than expected");

    for (std::size_t n = 0; n < names.size(); ++n) {
        std::size_t k = 0;
        while (k < fileNames.size() && fileNames[k] != names[n]) ++k;
        if (k == fileNames.size()) readFail(dir, "variable " + names[n] + " is missing");
        const double* src = buf.data() + k * ncell;
        for (int j = 0; j < g.n[1]; ++j)
            for (int i = 0; i < g.n[0]; ++i)
                data(i, j, static_cast<int>(n)) = src[static_cast<std::size_t>(j) * g.n[0] + i];
    }
}

} // namespace r13
