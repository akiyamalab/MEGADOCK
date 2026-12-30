#!/usr/bin/env python3
"""Regression checks for PDB input, including short records (issue #26)."""
import argparse
from pathlib import Path
import tempfile

from cli import compare, execute, root, sample


def check_anisou(d, exe, args, lig):
    # Mix ATOM and HETATM and use a non-default occupancy in residue C 591.
    atoms = [s for s in lig if s.startswith("ATOM  ")]
    atoms[0] = "HETATM" + atoms[0][6:54] + "  0.75" + atoms[0][60:]
    ligand = d/"lig.pdb"
    ligand.write_text("\n".join(atoms) + "\n")
    reference, _ = sample(d, exe, args, 80, 3)
    execute(d, [root/"decoygen", "plain.pdb", ligand, "result.out", "2"])

    tensor = "".join(f"{v:7d}" for v in (1000, 2000, 3000, 15, -20, 10))
    errors = "".join(f"{v:7d}" for v in (12, 11, 10, 5, 4, 3))
    ligand.write_text("".join(f"{s}\nANISOU{s[6:27]} {tensor}{s[70:]}\n"
                              f"SIGUIJ{s[6:27]} {errors}{s[70:]}\n" for s in atoms))
    compare(reference, sample(d, exe, args, 80, 3)[0])
    execute(d, [root/"decoygen", "pose.pdb", ligand, "result.out", "2"])
    if (d/"pose.pdb").read_bytes() != (d/"plain.pdb").read_bytes():
        raise RuntimeError("ANISOU changed the transformed ligand")

    blocked = execute(d, [root/"block", ligand, "C", "591"]).splitlines()
    expected = [s[:17] + "BLK" + s[20:] if s[22:26].strip() == "591" else s for s in atoms]
    if blocked != expected:
        raise RuntimeError("block must omit ANISOU and SIGUIJ for blocked and unblocked residues")
    if [s[54:66] for s in (d/"pose.pdb").read_text().splitlines()] != [s[54:66] for s in atoms]:
        raise RuntimeError("decoygen changed occupancy or isotropic B factors")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=root/"megadock")
    exe = parser.parse_args().binary.resolve(strict=True)
    args = ["-R", "rec.pdb", "-L", "lig.pdb", "-r", "3", "-N", "3",
            "-T", "1", "-o", "result.out"]
    rec = (root/"data/1gcq_r.pdb").read_text().splitlines()
    lig = (root/"data/1gcq_l.pdb").read_text().splitlines()
    atom = next(line for line in rec if line.startswith("ATOM  "))

    with tempfile.TemporaryDirectory(prefix="megadock-pdb-") as tmp:
        d = Path(tmp)
        r, l = d/"rec.pdb", d/"lig.pdb"
        r.write_text("\n".join(rec) + "\n")
        l.write_text("\n".join(lig) + "\n")
        reference, _ = sample(d, exe, args, 80, 3)
        check_anisou(d, exe, args, lig)
        for width in (66, 54):
            r.write_bytes(b"".join(x[:width].encode() + b"\r\n" for x in rec))
            l.write_text("\n".join(x[:width].replace("ATOM  ", "HETATM", 1)
                                   for x in lig) + "\n")
            compare(reference, sample(d, exe, args, 80, 3)[0])

        # A populated element field has priority. An absent field uses atom alignment.
        hydrogens = [atom[:76] + " H", atom[:12] + " H  " + atom[16:66],
                     atom[:12] + " HA " + atom[16:76] + "  ",
                     atom[:12] + "HG11" + atom[16:54],
                     "HETATM" + atom[6:12] + "1HG1" + atom[16:66]]
        r.write_text("\n".join(rec + hydrogens) + "\n")
        actual, log = sample(d, exe, args, 80, 3)
        compare(reference, actual)
        if log.count("skips hydrogen") != len(hydrogens):
            raise RuntimeError(log)

        for bad, message in [(atom[:53], "Truncated"), ("HETATM", "Truncated"),
                             (atom[:12] + "    " + atom[16:], "Missing PDB atom name"),
                             (atom[:38] + "    1.0X" + atom[46:], "Invalid PDB coordinate"),
                             (atom[:46] + "     NaN", "Invalid PDB coordinate")]:
            r.write_text("REMARK\n" + bad + "\n")
            log = execute(d, [exe, *args], False)
            if f"rec.pdb:2: {message}" not in log:
                raise RuntimeError(log)
        r.write_text(hydrogens[0] + "\n")
        if "No non-hydrogen" not in execute(d, [exe, *args], False):
            raise RuntimeError("Missing diagnostic for a PDB with no usable atoms")
    print("PASS  Short PDB records, ANISOU handling, hydrogen filtering and invalid input diagnostics")


if __name__ == "__main__":
    main()
