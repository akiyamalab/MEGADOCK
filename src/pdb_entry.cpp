/*
 * Copyright (C) 2014-2026 Institute of Science Tokyo
 */

//============================================================================//
//
//  Software Name : MEGADOCK
//
//  Class Name : PDBEntry
//
//  Contact address : Institute of Science Tokyo, AKIYAMA Lab.
//
//============================================================================//

#include "pdb_entry.h"
#include "mmcif.h"
#include <stdexcept>
#include <cmath>
#include <cstdlib>

namespace {
// Columns 77-78 take priority. Some writers stop after coordinates or B factors.
bool is_hydrogen(const string &line)
{
    if (line.size() > 76) {
        const string element = line.substr(76, 2);
        if (element.find_first_not_of(' ') != string::npos)
            return element == " H" || element == "H " || element == "H";
    }
    // One-letter elements are aligned in column 14, possibly after a digit.
    // Do not interpret left-aligned HETATM names such as HG as hydrogen.
    if (line[12] == ' ' || (line[12] >= '0' && line[12] <= '9'))
        return line[13] == 'H';
    return line[0] == 'A' && line[12] == 'H' && line[15] != ' ';
}
}

//============================================================================//
void PDBEntry::pdb_read()
//============================================================================//
{
#ifdef DEBUG
    cout << "Input file = " << _Input_file << endl;
#endif

    _Coordinate.clear();
    _Atom_type.clear();
    if (mmcif::has_extension(_Input_file)) {
        try {
            mmcif::read_atoms(_Input_file, [&](const mmcif::Atom &atom) {
                if (atom.hydrogen) return;
                _Atom_type.push_back(atom.name + " " + atom.residue);
                for (double x : atom.xyz) _Coordinate.push_back(static_cast<float>(x));
            });
        } catch (const std::runtime_error &e) {
            cerr << "[ERROR] " << e.what() << endl;
            exit(1);
        }
    } else {
        read_pdb_records();
    }

    _Num_atoms = _Atom_type.size();
    if (_Num_atoms == 0) {
        cerr << "[ERROR] " << _Input_file << ": No non-hydrogen ATOM or HETATM records" << endl;
        exit(1);
    }
}

void PDBEntry::read_pdb_records()
{
    string pdb, atomtype;
    ifstream Input(_Input_file.c_str(),ios::in);
    if( !Input ) {
        cerr << "[ERROR] PDB file [" << _Input_file << "] not open!!" << endl;
        exit(1);
    }

    size_t line_number = 0;
    while (getline(Input, pdb)) {
        ++line_number;
        if (!pdb.empty() && pdb.back() == '\r') pdb.pop_back();
#ifdef DEBUG2
        cout << pdb << endl;
#endif

        if (pdb.compare(0, 6, "ATOM  ") && pdb.compare(0, 6, "HETATM")) continue;
        auto invalid = [&](const char *reason) {
            cerr << "[ERROR] " << _Input_file << ":" << line_number << ": " << reason << endl;
            exit(1);
        };
        if (pdb.size() < 54) invalid("Truncated PDB record, expected coordinates through column 54");
        if (pdb.substr(12, 4).find_first_not_of(' ') == string::npos)
            invalid("Missing PDB atom name");
        if (is_hydrogen(pdb)) {
            printf("# This PDB file contains hydrogen atom. MEGADOCK skips hydrogen atom line.\n");
            continue;
        }

        for (int axis = 0; axis < 3; ++axis) {
            const string field = pdb.substr(30 + 8*axis, 8);
            char *end;
            const float value = std::strtof(field.c_str(), &end);
            if (end == field.c_str() || !std::isfinite(value) ||
                field.find_first_not_of(' ', end - field.c_str()) != string::npos)
                invalid("Invalid PDB coordinate in columns 31-54");
            _Coordinate.push_back(value);
        }
        // Column 17 is the alternate location, not part of the atom type.
        atomtype = pdb.substr(12, 4) + " " + pdb.substr(17, 4);
        _Atom_type.push_back(erase_space(atomtype));
    }
}

//============================================================================//
string PDBEntry::erase_space(const string &s0)
//============================================================================//
{
    int       n;
    string    s1;

    s1 = s0;

    while(1) {
        n = s1.find("  ");

        if( n == (int) std::string::npos ) {
            break;
        } else {
            s1.erase(n,1);
        }
    }

    if( s1.substr(0,1) == " " ) {
        s1.erase(0,1);
    }

    if( s1.substr(s1.size()-1,1) == " " ) {
        s1.erase(s1.size()-1,1);
    }

    return s1;
}
