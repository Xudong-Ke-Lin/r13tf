#include "Inputs.H"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace r13 {

namespace {

std::string trim(const std::string& s)
{
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b-1]))) --b;
    return s.substr(a, b - a);
}

// Split into whitespace-separated tokens. A double-quoted string is one token
// with the quotes removed. Everything after an unquoted '#' is a comment.
std::vector<std::string> tokenize(const std::string& text)
{
    std::vector<std::string> tokens;
    std::string cur;
    bool inQuotes = false, haveToken = false;
    for (char c : text) {
        if (inQuotes) {
            if (c == '"') { inQuotes = false; }
            else { cur += c; }
            continue;
        }
        if (c == '#') break;
        if (c == '"') { inQuotes = true; haveToken = true; continue; }
        if (std::isspace(static_cast<unsigned char>(c))) {
            if (haveToken) { tokens.push_back(cur); cur.clear(); haveToken = false; }
            continue;
        }
        cur += c;
        haveToken = true;
    }
    if (haveToken) tokens.push_back(cur);
    return tokens;
}

bool toDouble(const std::string& s, double& v)
{
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end != s.c_str() && *end == '\0';
}

bool toInt(const std::string& s, int& v)
{
    char* end = nullptr;
    long l = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str() || *end != '\0') return false;
    v = static_cast<int>(l);
    return true;
}

bool toBool(const std::string& s, bool& v)
{
    std::string t = s;
    std::transform(t.begin(), t.end(), t.begin(), [](unsigned char c) { return std::tolower(c); });
    if (t == "1" || t == "true" || t == "t" || t == "yes") { v = true; return true; }
    if (t == "0" || t == "false" || t == "f" || t == "no") { v = false; return true; }
    return false;
}

[[noreturn]] void badValue(const std::string& name, const std::string& value, const char* type)
{
    std::cerr << "Input error: cannot read '" << value << "' as " << type << " for " << name << "\n";
    std::exit(1);
}

} // namespace

void Inputs::readFile(const std::string& fileName)
{
    std::ifstream in(fileName);
    if (!in) {
        std::cerr << "Cannot open input deck " << fileName << "\n";
        std::exit(1);
    }
    std::string line;
    while (std::getline(in, line)) addLine(line);
}

void Inputs::addLine(const std::string& lineIn)
{
    // Strip a trailing comment that is not inside quotes before looking for '='.
    std::string line;
    bool inQuotes = false;
    for (char c : lineIn) {
        if (c == '"') inQuotes = !inQuotes;
        if (c == '#' && !inQuotes) break;
        line += c;
    }
    const std::size_t eq = line.find('=');
    if (eq == std::string::npos) return;
    const std::string name = trim(line.substr(0, eq));
    if (name.empty()) return;
    Entry e;
    e.name = name;
    e.values = tokenize(line.substr(eq + 1));
    m_entries.push_back(e);
}

const Inputs::Entry* Inputs::last(const std::string& name) const
{
    for (auto it = m_entries.rbegin(); it != m_entries.rend(); ++it)
        if (it->name == name) return &(*it);
    return nullptr;
}

const Inputs::Entry* Inputs::kth(const std::string& name, int k) const
{
    int n = 0;
    for (const auto& e : m_entries)
        if (e.name == name) { if (n == k) return &e; ++n; }
    return nullptr;
}

bool Inputs::contains(const std::string& name) const { return last(name) != nullptr; }

int Inputs::count(const std::string& name) const
{
    int n = 0;
    for (const auto& e : m_entries) if (e.name == name) ++n;
    return n;
}

void Inputs::missing(const std::string& name) const
{
    std::cerr << "Input error: required parameter " << name << " is missing\n";
    std::exit(1);
}

bool Inputs::query(const std::string& name, int& v) const
{
    const Entry* e = last(name);
    if (!e || e->values.empty()) return false;
    if (!toInt(e->values[0], v)) badValue(name, e->values[0], "int");
    return true;
}

bool Inputs::query(const std::string& name, bool& v) const
{
    const Entry* e = last(name);
    if (!e || e->values.empty()) return false;
    if (!toBool(e->values[0], v)) badValue(name, e->values[0], "bool");
    return true;
}

bool Inputs::query(const std::string& name, double& v) const
{
    const Entry* e = last(name);
    if (!e || e->values.empty()) return false;
    if (!toDouble(e->values[0], v)) badValue(name, e->values[0], "real");
    return true;
}

bool Inputs::query(const std::string& name, std::string& v) const
{
    const Entry* e = last(name);
    if (!e || e->values.empty()) return false;
    v = e->values[0];
    return true;
}

bool Inputs::queryArr(const std::string& name, std::vector<int>& v) const
{
    const Entry* e = last(name);
    if (!e) return false;
    v.clear();
    for (const auto& s : e->values) {
        int x;
        if (!toInt(s, x)) badValue(name, s, "int");
        v.push_back(x);
    }
    return true;
}

bool Inputs::queryArr(const std::string& name, std::vector<double>& v) const
{
    const Entry* e = last(name);
    if (!e) return false;
    v.clear();
    for (const auto& s : e->values) {
        double x;
        if (!toDouble(s, x)) badValue(name, s, "real");
        v.push_back(x);
    }
    return true;
}

bool Inputs::queryArr(const std::string& name, std::vector<std::string>& v) const
{
    const Entry* e = last(name);
    if (!e) return false;
    v = e->values;
    return true;
}

bool Inputs::queryKth(const std::string& name, int k, double& v) const
{
    const Entry* e = kth(name, k);
    if (!e || e->values.empty()) return false;
    if (!toDouble(e->values[0], v)) badValue(name, e->values[0], "real");
    return true;
}

bool Inputs::queryKth(const std::string& name, int k, int& v) const
{
    const Entry* e = kth(name, k);
    if (!e || e->values.empty()) return false;
    if (!toInt(e->values[0], v)) badValue(name, e->values[0], "int");
    return true;
}

bool Inputs::queryKth(const std::string& name, int k, std::string& v) const
{
    const Entry* e = kth(name, k);
    if (!e || e->values.empty()) return false;
    v = e->values[0];
    return true;
}

} // namespace r13
