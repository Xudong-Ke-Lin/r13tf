// Reader for AMReX ParmParse input decks.
//
// Supported subset:
//   * "name = value1 value2 ..." lines, '#' comments, quoted strings;
//   * repeated definitions of the same name: get/query return the last one,
//     getKth/queryKth return the k-th one (0-based), which is how the decks give
//     the list of initial states ("state.rho" given once per state);
//   * command-line overrides "name=value" given after the deck. As in AMReX
//     they are appended after the deck, so they win for get/query.

#pragma once

#include <string>
#include <vector>

namespace r13 {

class Inputs {
public:
    void readFile(const std::string& fileName);
    void addLine(const std::string& line);   // one "name = values" definition

    bool contains(const std::string& name) const;
    int  count(const std::string& name) const;

    // Last definition wins.
    bool query(const std::string& name, int& v) const;
    bool query(const std::string& name, bool& v) const;
    bool query(const std::string& name, double& v) const;
    bool query(const std::string& name, std::string& v) const;
    bool queryArr(const std::string& name, std::vector<int>& v) const;
    bool queryArr(const std::string& name, std::vector<double>& v) const;
    bool queryArr(const std::string& name, std::vector<std::string>& v) const;

    // k-th definition (0-based).
    bool queryKth(const std::string& name, int k, double& v) const;
    bool queryKth(const std::string& name, int k, int& v) const;
    bool queryKth(const std::string& name, int k, std::string& v) const;

    // As query, but abort if the name is missing.
    template <typename T> void get(const std::string& name, T& v) const {
        if (!query(name, v)) missing(name);
    }
    template <typename T> void getArr(const std::string& name, std::vector<T>& v) const {
        if (!queryArr(name, v)) missing(name);
    }

private:
    struct Entry { std::string name; std::vector<std::string> values; };
    std::vector<Entry> m_entries;

    const Entry* last(const std::string& name) const;
    const Entry* kth(const std::string& name, int k) const;
    [[noreturn]] void missing(const std::string& name) const;
};

} // namespace r13
