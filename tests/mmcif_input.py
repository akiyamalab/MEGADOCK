#!/usr/bin/env python3
"""Compare PDB and PDBx/mmCIF docking and ligand transformations."""
import argparse
import math
from pathlib import Path
import shlex
import tempfile

from cli import compare, execute, root, sample


def atom_loop(fields):
    return "loop_\n" + "".join(f"_atom_site.{f}\n" for f in fields.split())


def fixture(pdb, receptor):
    # Unrelated metadata and quoted control words must not start an atom loop.
    header = ("data_example\n_struct.title\n;A title\nloop_\n_atom_site.id\n;\n"
              "loop_\n_entity.id\n_entity.pdbx_description\n1 'a # b' 2 \"loop_\"\n#\n")
    fields = ("id Cartn_z group_PDB label_atom_id label_comp_id type_symbol "
              "label_asym_id Cartn_x label_seq_id Cartn_y pdbx_PDB_model_num")
    if receptor:
        fields += " auth_atom_id auth_comp_id label_alt_id"
    rows = []
    for line in pdb.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        atom, res = line[12:16].strip(), line[17:20]
        x, y, z = line[30:54].split()
        kind = "ATOM" if receptor else "HETATM"
        # Exercise both directions of per-row fallback without changing atom types.
        auth = ""
        if receptor:
            if len(rows) % 2:
                auth = f" ' {atom} ' ? A"
                atom = "."
            else:
                auth = f' . " {res} " B'
                res = "?"
        rows.append(f"{len(rows)+1} {z} {kind} {atom} {res} {line[76:78].strip()} "
                    f"ChainAB {x} {line[22:26].strip()} {y} 1{auth}")
    if receptor:
        # Both of these outliers must be ignored when determining the FFT grid.
        rows += ["9001 100 ATOM HA GLY ' H ' ChainAB 100 1 100 1 . . .",
                 "9002 100 ATOM CA GLY C ChainAB 100 1 100 2 . . ."]
    # Split the first row and put the next two rows on the same line.
    rows[0] = rows[0].replace(" ", " # id\n", 1)
    rows[1:3] = [" ".join(rows[1:3])]
    return header + atom_loop(fields) + "\n".join(rows) + "\n#\n_entry.id example\n"


def check_decoy(d):
    for ext in ("pdb", "cif"):
        execute(d, [root/"decoygen", f"pose.{ext}", f"lig.{ext}", "result.out", "1"])
    expected = [line[30:54].split() for line in (d/"pose.pdb").read_text().splitlines()
                if line.startswith("ATOM  ")]
    # Our fixture uses simple values, so whitespace, line breaks and quotes may vary.
    words = shlex.split((d/"pose.cif").read_text(), comments=True)
    start = next(i for i, w in enumerate(words) if w.lower() == "_atom_site.cartn_x")
    while start and words[start-1].lower().startswith("_atom_site."):
        start -= 1
    end = next(i for i in range(start, len(words)) if not words[i].startswith("_"))
    columns = [w.lower().split(".")[1] for w in words[start:end]]
    if len(words) - end != len(columns) * len(expected):
        raise RuntimeError("Unexpected number of atoms in mmCIF pose")
    for i, xyz in enumerate(expected):
        offset = end + i * len(columns)
        row = dict(zip(columns, words[offset:offset+len(columns)]))
        if row["label_asym_id"] != "ChainAB" or row["group_pdb"] != "HETATM":
            raise RuntimeError(f"Lost mmCIF identifiers at atom {i+1}")
        for axis, value in zip("xyz", xyz):
            if not math.isclose(float(row["cartn_"+axis]), float(value), abs_tol=0.001):
                raise RuntimeError(f"Different {axis} coordinate at atom {i+1}")


def check_anisotropy(d, exe, args):
    # Compare the same coordinates without tensors, with a separate table
    # and with inline columns before, between and after retained fields.
    tags = ("id label_atom_id label_comp_id Cartn_x Cartn_y Cartn_z "
            "occupancy B_iso_or_equiv adp_type")
    plain = (atom_loop(tags) + "1 CA GLY 1 2 3 0.75 18.50 ?\n"
             "2 N GLY 2 3 4 1.00 13.25 Biso\n")
    separate = (plain.replace("18.50 ?", "18.50 Bani") +
                "loop_\n_atom_site_anisotrop.id\n_atom_site_anisotrop.B[1][1]\n1 2.5\n")
    inline = (atom_loop("ANISO_U[1][1] " + tags.replace("Cartn_y", "aniso_U[1][2]_esd Cartn_y")
                        + " aniso_ratio") +
              "0.25 1 CA GLY 1 0.02 2 3 0.75 18.50 'Uani' 1.5\n"
              ". 2 N GLY 2 . 3 4 1.00 13.25 Biso .\n")
    for name, table in [("plain", plain), ("separate", separate), ("inline", inline)]:
        (d/"adp.cif").write_text("data_adp\n" + table)
        execute(d, [exe, *args("rec.pdb", "adp.cif")])
        execute(d, [root/"decoygen", "adp-pose.cif", "adp.cif", "result.out", "2"])
        scores = (d/"result.out").read_bytes()
        pose = (d/"adp-pose.cif").read_text()
        if name == "plain":
            if "0.75 18.50 ?" not in pose or "1.00 13.25 Biso" not in pose:
                raise RuntimeError("Lost occupancy, isotropic B factor or displacement type")
            reference = scores, pose
        elif (scores, pose) != reference:
            raise RuntimeError(f"{name} anisotropic data changed docking or the transformed pose")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=root/"megadock")
    parser.add_argument("--gpu-host-only", action="store_true", help="pass -G 0 to a CUDA binary")
    opts = parser.parse_args()
    exe = opts.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="megadock-cif-") as tmp:
        d = Path(tmp)
        for name, suffix in (("rec", "r"), ("lig", "l")):
            (d/f"{name}.pdb").write_bytes((root/f"data/1gcq_{suffix}.pdb").read_bytes())
        (d/"rec.MMCIF").write_bytes(fixture(d/"rec.pdb", True).replace("\n", "\r\n").encode())
        (d/"lig.cif").write_text(fixture(d/"lig.pdb", False))

        def args(r, l):
            return (["-R", r, "-L", l, "-r", "3", "-N", "3", "-T", "1", "-o", "result.out"]
                    + (["-G", "0"] if opts.gpu_host_only else []))

        reference, _ = sample(d, exe, args("rec.pdb", "lig.pdb"), 80, 3)
        # Neither PDB column 17 nor label_alt_id should change scoring keys.
        pdb = (d/"rec.pdb").read_text().splitlines()
        (d/"alt.pdb").write_text("\n".join(s[:16] + "A" + s[17:] if s.startswith("ATOM  ")
                                            else s for s in pdb) + "\n")
        compare(reference, sample(d, exe, args("alt.pdb", "lig.pdb"), 80, 3)[0])
        for r, l in [("rec.MMCIF", "lig.pdb"), ("rec.pdb", "lig.cif"), ("rec.MMCIF", "lig.cif")]:
            compare(reference, sample(d, exe, args(r, l), 80, 3)[0])
        check_decoy(d)
        saved = (d/"pose.cif").read_bytes()
        execute(d, [root/"decoygen", "pose.cif", "lig.pdb", "result.out", "1"], False)
        execute(d, [root/"decoygen", "pose.pdb", "lig.cif", "result.out", "1"], False)

        # The first model need not be numbered 1. Include its hydrogen atoms
        # when writing the pose, even though docking does not score them.
        (d/"models.cif").write_text(
            "data_test\n" + atom_loop("auth_atom_id auth_comp_id Cartn_x Cartn_y Cartn_z "
                                       "pdbx_PDB_model_num type_symbol") +
            "CA GLY 1 2 3 7 C\nH GLY 2 3 4 7 H\nCA GLY 5 6 7 8 C\n")
        execute(d, [root/"decoygen", "models.mmcif", "models.cif", "result.out", "1"])
        lines = (d/"models.mmcif").read_text().splitlines()
        if [line.split()[-2:] for line in lines if " GLY " in line] != [["7","C"], ["7","H"]]:
            raise RuntimeError("Wrong model or atom selection in mmCIF pose")

        (d/"single.cif").write_text(
            "data_single\n_atom_site.auth_atom_id CA\n_atom_site.auth_comp_id GLY\n"
            "_atom_site.Cartn_x 1\n_atom_site.Cartn_y 2\n_atom_site.Cartn_z 3\n"
            "_atom_site.aniso_B[1][1] 2.5\n_atom_site.thermal_displace_type Bani\n")
        execute(d, [root/"decoygen", "single.mmcif", "single.cif", "result.out", "1"])
        single = (d/"single.mmcif").read_text()
        if "CA GLY" not in single or "aniso_B" in single or "Bani" in single:
            raise RuntimeError("Incorrect single-site mmCIF pose")

        loop = atom_loop("group_PDB type_symbol label_atom_id label_comp_id Cartn_x Cartn_y Cartn_z")
        row = "ATOM C CA ALA 1 2 3\n"
        for bad in ["_entry.id example\n",
                    loop.replace("_atom_site.Cartn_x\n", "") + "ATOM C CA ALA 2 3",
                    loop + "ATOM C ? ALA 1 2 3", loop + "ATOM C CA . 1 2 3",
                    loop + row + "ATOM C CA ALA 1 2", loop + "ATOM H H ALA 1 2 3",
                    loop + "ATOM C 'CA ALA 1 2 3", loop + "_atom_site.Cartn_x\n" + row,
                    *(loop + f"ATOM C CA ALA 1 {x} 3" for x in ("?", ".", "NaN", "inf", "1x"))]:
            (d/"bad.cif").write_text("data_bad\n" + bad)
            log = execute(d, [exe, *args("bad.cif", "lig.pdb")], False)
            if "bad.cif" not in log:
                raise RuntimeError(f"Missing filename in mmCIF diagnostic: {log}")
        execute(d, [root/"decoygen", "pose.cif", "bad.cif", "result.out", "1"], False)
        if (d/"pose.cif").read_bytes() != saved:
            raise RuntimeError("Invalid input overwrote an existing mmCIF pose")
        check_anisotropy(d, exe, args)
    print("PASS  mmCIF docking, mixed formats, anisotropy, decoygen and invalid input diagnostics")


if __name__ == "__main__":
    main()
