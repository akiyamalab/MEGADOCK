/*
 * Copyright (C) 2014-2026 Institute of Science Tokyo
 */

#ifndef MEGADOCK_MMCIF_H
#define MEGADOCK_MMCIF_H

#include <array>
#include <functional>
#include <string>

namespace mmcif {

struct Atom {
    std::string name, residue;
    std::array<double, 3> xyz;
    bool hydrogen;
};

bool has_extension(const std::string &path);

// Both consumers use the first model of the same _atom_site table.
// Docking ignores hydrogen, whereas decoygen moves every atom in the ligand.
void read_atoms(const std::string &path, const std::function<void(const Atom &)> &visit);
using Transform = std::function<std::array<float, 3>(const std::array<double, 3> &)>;
std::string transform_atoms(const std::string &path, const Transform &transform);

} // namespace mmcif
#endif
