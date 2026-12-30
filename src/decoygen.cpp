/*
 * Copyright (C) 2014-2026 Institute of Science Tokyo
 */


//==================================================================//
//
//  Software Name : MEGADOCK (decoygen tool)
//
//  Contact address : Institute of Science Tokyo, AKIYAMA Lab.
//
//==================================================================//

#include "mmcif.h"
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
struct Pose {
    float r1, r2, r3, l1, l2, l3;
    float a1, a2, a3, rand1, rand2, rand3, spacing;
    int t1, t2, t3;
};

void rotateAtom (float oldX, float oldY, float oldZ,
                 float *newX, float *newY, float *newZ,
                 float psi, float theta, float phi )
{
    using std::cos;
    using std::sin;
    float r11, r21, r31, r12, r22, r32, r13, r23, r33;
    r11 = cos(psi)*cos(phi)  -  sin(psi)*cos(theta)*sin(phi);
    r21 = sin(psi)*cos(phi)  +  cos(psi)*cos(theta)*sin(phi);
    r31 = sin(theta)*sin(phi);

    r12 = -cos(psi)*sin(phi)  -  sin(psi)*cos(theta)*cos(phi);
    r22 = -sin(psi)*sin(phi)  +  cos(psi)*cos(theta)*cos(phi);
    r32 = sin(theta)*cos(phi);

    r13 = sin(psi)*sin(theta);
    r23 = -cos(psi)*sin(theta);
    r33 = cos(theta);

    *newX = r11 * oldX + r12 * oldY + r13 * oldZ;
    *newY = r21 * oldX + r22 * oldY + r23 * oldZ;
    *newZ = r31 * oldX + r32 * oldY + r33 * oldZ;

}

// Read a single record at a time so a missing field cannot consume the next row.
template<class... Fields>
bool numbers(const std::string &line, Fields &...fields)
{
    std::istringstream row(line);
    if (!(row >> ... >> fields)) return false;
    row >> std::ws;
    return row.eof() && (std::isfinite(fields) && ...);
}

bool center(const std::string &line, float &x, float &y, float &z)
{
    // MEGADOCK writes a tab after each path. Preserve spaces in filenames.
    auto sep = line.find('\t');
    if (sep == std::string::npos) sep = line.find(' ');
    return sep != 0 && sep != std::string::npos &&
           numbers(line.substr(sep + 1), x, y, z);
}

Pose read_pose(const std::string &path, int rank)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open docking results " + path);
    std::string line;
    int n;
    Pose p{};
    if (!std::getline(file, line) || !numbers(line, n, p.spacing) || n <= 0 || p.spacing <= 0 ||
        !std::getline(file, line) || !numbers(line, p.rand1, p.rand2, p.rand3) ||
        !std::getline(file, line) || !center(line, p.r1, p.r2, p.r3) ||
        !std::getline(file, line) || !center(line, p.l1, p.l2, p.l3)) {
        throw std::runtime_error("expected MEGADOCK .out header in " + path);
    }
    for (int i = 0; i < rank; ++i) {
        if (!std::getline(file, line)) {
            throw std::runtime_error("rank " + std::to_string(rank) +
                                     " not found in " + path);
        }
        float score;
        if (!numbers(line, p.a1, p.a2, p.a3, p.t1, p.t2, p.t3, score) ||
            p.t1 < 0 || p.t1 >= n || p.t2 < 0 || p.t2 >= n || p.t3 < 0 || p.t3 >= n) {
            throw std::runtime_error("invalid prediction at rank " +
                                     std::to_string(i + 1) + " in " + path);
        }
    }
    if (p.t1 >= n / 2) p.t1 -= n;
    if (p.t2 >= n / 2) p.t2 -= n;
    if (p.t3 >= n / 2) p.t3 -= n;
    return p;
}

std::string transform_ligand(const std::string &path, const Pose &p)
{
    auto transform = [&](const std::array<double, 3> &xyz) {
        float tx1, ty1, tz1, tx2, ty2, tz2;
        rotateAtom(xyz[0]-p.l1, xyz[1]-p.l2, xyz[2]-p.l3, &tx1, &ty1, &tz1, p.rand1, p.rand2, p.rand3);
        rotateAtom(tx1, ty1, tz1, &tx2, &ty2, &tz2, p.a1, p.a2, p.a3);
        return std::array<float, 3>{tx2 - p.t1 * p.spacing + p.r1,
                                    ty2 - p.t2 * p.spacing + p.r2,
                                    tz2 - p.t3 * p.spacing + p.r3};
    };
    if (mmcif::has_extension(path)) return mmcif::transform_atoms(path, transform);

    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open ligand PDB " + path);
    std::string line, result;
    bool found = false;
    size_t line_number = 0;
    while (std::getline(file, line)) {
        ++line_number;
        auto record = line.substr(0, 6);
        if (record == "ATOM  " || record == "HETATM") {
            double x, y, z;
            if (line.size() < 54 || !numbers(line.substr(30, 8), x) ||
                !numbers(line.substr(38, 8), y) || !numbers(line.substr(46, 8), z)) {
                throw std::runtime_error("invalid coordinates in " + path +
                                         " at line " + std::to_string(line_number));
            }
            const auto [dx, dy, dz] = transform({x, y, z});
            char coords[25];
            if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz) ||
                std::snprintf(coords, sizeof(coords), "%8.3f%8.3f%8.3f", dx, dy, dz) != 24) {
                throw std::runtime_error("coordinates outside PDB field width at line " +
                                         std::to_string(line_number));
            }
            line.replace(30, 24, coords);
            found = true;
        } else if (record != "TER   " && record != "TER" && record != "ENDMDL" &&
                   record != "END   " && record != "END") {
            continue;
        }
        result += line;
        result += '\n';
    }
    if (file.bad()) throw std::runtime_error("cannot read ligand PDB " + path);
    if (!found) throw std::runtime_error("no ATOM or HETATM records in " + path);
    return result;
}
} // namespace

int main(int argc, char **argv)
{
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " output ligand docking.out rank\n"
                  << "Use the same format for output and ligand: PDB or mmCIF (.cif, .mmcif).\n";
        return 2;
    }
    int rank;
    const char *end = argv[4] + std::strlen(argv[4]);
    const auto parsed = std::from_chars(argv[4], end, rank);
    if (parsed.ec != std::errc{} || parsed.ptr != end || rank < 1) {
        std::cerr << "decoygen: rank must be a positive integer starting at 1\n";
        return 2;
    }
    try {
        const std::string out = argv[1];
        if (mmcif::has_extension(out) != mmcif::has_extension(argv[2]))
            throw std::runtime_error("output and ligand must have the same format (PDB or .cif/.mmcif)");
        // Validate the complete input before opening or truncating any output.
        const auto decoy = transform_ligand(argv[2], read_pose(argv[3], rank));
        if (std::filesystem::exists(out) &&
            (std::filesystem::equivalent(out, argv[2]) || std::filesystem::equivalent(out, argv[3]))) {
            throw std::runtime_error("output must differ from both input files");
        }
        std::ofstream file(out);
        if (!file) throw std::runtime_error("cannot open output " + out);
        file << decoy;
        file.close();
        if (!file) throw std::runtime_error("cannot write output " + out);
    } catch (const std::exception &e) {
        std::cerr << "decoygen: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
