// Writer for single-level AMReX plotfiles, so that existing post-processing
// (yt, VisIt, ParaView, the AMReX tools) can read the output. One box covering the whole domain is written.

#pragma once

#include "../mesh/Field.H"

#include <string>
#include <vector>

namespace r13 {

// data(i,j,n) holds variable n in cell (i,j); only the valid region is written.
void writePlotfile(const std::string& dir, const Geometry& g, Real time, int step,
                   const std::vector<std::string>& names, const Field& data);

// Read the variables `names` of a plotfile written by writePlotfile into the
// first names.size() components of data (valid region only), and return the
// time and step stored in it. The plotfile must have one box covering the
// domain of g with the same number of cells. Stops with a message otherwise.
void readPlotfile(const std::string& dir, const Geometry& g, const std::vector<std::string>& names,
                  Field& data, Real& time, int& step);

} // namespace r13
