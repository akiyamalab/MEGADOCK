/*
 * Copyright (C) 2014-2026 Institute of Science Tokyo
 */

#include "mmcif.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace mmcif {
namespace {
using std::string;
using Fields = std::vector<string>;
constexpr size_t missing = string::npos;

string lower(string s)
{
    for (char &c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

bool atom_tag(const string &s)
{
    return s.size() > 11 && s.front() == '_' && lower(s.substr(0, 11)) == "_atom_site.";
}

// Tokenize CIF text, not lines: a row may span lines, and quoted strings
// and semicolon text can contain apparent loop headers, tags and comments.
// Keep the original delimiters so decoygen can copy retained fields.
class Tokens {
    std::ifstream input;
    string path, line;
    size_t pos = 0;
    size_t number = 0;

    bool next_line()
    {
        if (!std::getline(input, line)) {
            if (input.bad()) fail("read failed");
            return false;
        }
        ++number;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        pos = 0;
        return true;
    }

public:
    explicit Tokens(const string &file) : input(file), path(file)
    {
        if (!input) throw std::runtime_error("cannot open mmCIF file " + path);
    }

    [[noreturn]] void fail(const string &reason) const
    {
        throw std::runtime_error(path + ":" + std::to_string(number) + ": mmCIF " + reason);
    }

    bool next(string &token)
    {
        while (true) {
            pos = line.find_first_not_of(" \t", pos);
            if (pos != missing && line[pos] != '#') break;
            if (!next_line()) return false;
        }
        const auto start = pos;
        const char mark = line[pos];
        if (start == 0 && mark == ';') {
            token = line;
            while (next_line()) {
                token += '\n';
                if (!line.empty() && line[0] == ';') {
                    pos = 1;
                    token += ';';
                    return true;
                }
                token += line;
            }
            fail("unterminated text field");
        }
        if (mark == '\'' || mark == '"') {
            // An internal apostrophe is part of the value.
            for (++pos; pos < line.size(); ++pos) {
                if (line[pos] != mark) continue;
                if (pos + 1 < line.size() && line[pos+1] != ' ' && line[pos+1] != '\t') continue;
                ++pos;
                token = line.substr(start, pos - start);
                return true;
            }
            fail("unterminated quoted value");
        }
        pos = line.find_first_of(" \t", start);
        token = line.substr(start, pos - start);
        return true;
    }
};

bool control(const string &s)
{
    if (s[0] == '_') return true;
    if (s.size() == 7 && s.back() == '_' && lower(s) == "global_") return true;
    if (s.size() < 5 || s[4] != '_') return false;
    const auto prefix = lower(s.substr(0, 5));
    return prefix == "data_" || prefix == "save_" ||
           (s.size() == 5 && (prefix == "loop_" || prefix == "stop_"));
}

string value(const Fields &row, size_t index)
{
    if (index == missing) return {};
    const string &s = row[index];
    if (s == "." || s == "?") return {};
    if (s.front() != '\'' && s.front() != '"' && s.find('\n') == missing) return s;
    // Strip padding inside quoted PDB-style atom names before type lookup.
    const auto text = s.substr(1, s.size() - 2);
    const auto begin = text.find_first_not_of(" \t\n");
    if (begin == missing) return {};
    return text.substr(begin, text.find_last_not_of(" \t\n") - begin + 1);
}

struct Columns {
    Fields tags;
    size_t group, element, model, auth_atom, auth_comp, label_atom, label_comp;
    std::array<size_t, 3> xyz;

    Columns(Tokens &in, const Fields &names) : tags(names)
    {
        Fields keys;
        for (const auto &tag : tags) {
            auto key = lower(tag);
            if (!atom_tag(tag)) in.fail("mixed categories in _atom_site loop");
            if (std::find(keys.begin(), keys.end(), key) != keys.end()) in.fail("duplicate " + tag);
            keys.push_back(key);
        }
        auto column = [&](const string &name) -> size_t {
            auto it = std::find(keys.begin(), keys.end(), "_atom_site." + name);
            return it == keys.end() ? missing : static_cast<size_t>(it - keys.begin());
        };
        group = column("group_pdb");
        element = column("type_symbol");
        model = column("pdbx_pdb_model_num");
        auth_atom = column("auth_atom_id");
        auth_comp = column("auth_comp_id");
        label_atom = column("label_atom_id");
        label_comp = column("label_comp_id");
        for (size_t i = 0; i < 3; ++i) {
            const string name = string("cartn_") + "xyz"[i];
            xyz[i] = column(name);
            if (xyz[i] == missing) in.fail("missing _atom_site." + name);
        }
    }

    Atom atom(Tokens &in, const Fields &row) const
    {
        Atom a;
        a.name = value(row, auth_atom);
        a.residue = value(row, auth_comp);
        if (a.name.empty()) a.name = value(row, label_atom);
        if (a.residue.empty()) a.residue = value(row, label_comp);
        if (a.name.empty()) in.fail("missing atom name in _atom_site");
        if (a.residue.empty()) in.fail("missing residue name in _atom_site");
        const string symbol = lower(value(row, element));
        a.hydrogen = symbol == "h";
        if (symbol.empty()) {
            const size_t first = a.name.find_first_not_of("0123456789");
            a.hydrogen = first != missing && a.name[first] == 'H';
            // A two-letter HETATM name may be an element such as Hg.
            if (a.hydrogen && a.name.size() == 2 && lower(value(row, group)) == "hetatm") {
                const auto name = lower(a.name);
                if (name == "he" || name == "hf" || name == "hg" || name == "ho" || name == "hs")
                    a.hydrogen = false;
            }
        }

        for (size_t axis = 0; axis < 3; ++axis) {
            const auto field = value(row, xyz[axis]);
            char *end;
            const double x = std::strtod(field.c_str(), &end);
            if (end == field.c_str() || end != field.c_str() + field.size() ||
                !std::isfinite(x) || std::abs(x) > std::numeric_limits<float>::max())
                in.fail("invalid coordinate for " + tags[xyz[axis]]);
            a.xyz[axis] = x;
        }
        return a;
    }
};

// Read just one row at a time, even for large assemblies. Ignore other
// categories and do not concatenate independent structures in later blocks.
template<class Visit>
void visit_sites(const string &path, Visit visit)
{
    Tokens in(path);
    Fields tags, row;
    string token;
    while (in.next(token)) {
        const bool loop = token.size() == 5 && lower(token) == "loop_";
        if (loop && !in.next(token)) break;
        if (!atom_tag(token)) continue;
        // Single-site categories can also be written as tag/value pairs.
        bool have;
        do {
            tags.push_back(token);
            if (!loop) {
                if (!in.next(token) || control(token)) in.fail("missing value for " + tags.back());
                row.push_back(token);
            }
            have = in.next(token);
        } while (have && (loop ? token[0] == '_' : atom_tag(token)));
        const Columns cols(in, tags);
        row.resize(tags.size());
        string first_model;
        bool found = false;
        do {
            if (loop) {
                if (!have || control(token)) break;
                row[0] = token;
                for (size_t i = 1; i < row.size(); ++i) {
                    if (!in.next(row[i]) || control(row[i])) in.fail("incomplete _atom_site row");
                }
            }
            const auto group = lower(value(row, cols.group));
            if (!group.empty() && group != "atom" && group != "hetatm") continue;
            auto model = value(row, cols.model);
            if (model.empty()) model = "1";
            if (!found) first_model = model;
            if (model != first_model) continue;
            visit(cols.atom(in, row), cols, row);
            found = true;
        } while (loop && in.next(token));
        if (!found) in.fail("no ATOM or HETATM records in _atom_site");
        return;
    }
    in.fail("missing _atom_site coordinates");
}
} // namespace

bool has_extension(const string &path)
{
    const auto dot = path.rfind('.');
    if (dot == missing) return false;
    const auto ext = lower(path.substr(dot));
    return ext == ".cif" || ext == ".mmcif";
}

void read_atoms(const string &path, const std::function<void(const Atom &)> &visit)
{
    visit_sites(path, [&](const Atom &a, const Columns &, const Fields &) { visit(a); });
}

std::string transform_atoms(const string &path, const Transform &transform)
{
    std::ostringstream out;
    out << std::setprecision(std::numeric_limits<float>::max_digits10);
    struct OutputField {
        size_t index;
        bool displacement_type;
    };
    std::vector<OutputField> fields;
    visit_sites(path, [&](const Atom &atom, const Columns &cols, const Fields &row) {
        if (fields.empty()) {
            out << "data_megadock\n#\nloop_\n";
            // The separate _atom_site_anisotrop table is already omitted.
            // Drop inline tensors and their uncertainties as well. Keep
            // original column indices for both the header and every row.
            for (size_t i = 0; i < cols.tags.size(); ++i) {
                const auto tag = lower(cols.tags[i]);
                if (tag.rfind("_atom_site.aniso_", 0) == 0) continue;
                fields.push_back({i, tag == "_atom_site.adp_type" ||
                                     tag == "_atom_site.thermal_displace_type"});
                out << cols.tags[i] << '\n';
            }
        }
        const auto point = transform(atom.xyz);
        for (const auto &[i, displacement_type] : fields) {
            const auto axis = std::find(cols.xyz.begin(), cols.xyz.end(), i);
            if (i != fields.front().index) out << ' ';
            if (axis != cols.xyz.end()) {
                const float x = point[axis - cols.xyz.begin()];
                if (!std::isfinite(x)) throw std::runtime_error("non-finite transformed coordinate");
                out << x;
            } else {
                if (displacement_type) {
                    // Do not label a pose as anisotropic after dropping its tensor.
                    const auto type = lower(value(row, i));
                    if (type == "uani" || type == "bani") {
                        out << '?';
                        continue;
                    }
                }
                if (row[i].front() == ';' && i != fields.front().index) out << '\n';
                out << row[i];
            }
        }
        out << '\n';
    });
    out << "#\n";
    return out.str();
}

} // namespace mmcif
