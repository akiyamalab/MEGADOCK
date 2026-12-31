#!/usr/bin/env python3
"""Check content detection, residue selection and docking after blocking."""
from pathlib import Path
import shlex
import subprocess
import tempfile

from cli import compare, root, sample
from mmcif_input import atom_loop, fixture


def block(path, chain, residues, *, reject=False):
    p = subprocess.run([root/"block", path, chain, residues], text=True,
                       capture_output=True, timeout=15)
    if reject:
        if p.returncode <= 0 or p.stdout or not p.stderr or "Traceback" in p.stderr:
            raise RuntimeError(f"Expected a diagnostic and no output for {path}: {p}")
    elif p.returncode:
        raise RuntimeError(p.stderr)
    return p.stdout


def check_docking(d):
    # Both formats have deliberately misleading extensions.
    pdb, cif = d/"source.cif", d/"source.pdb"
    pdb.write_bytes((root/"data/1gcq_r.pdb").read_bytes())
    cif.write_text(fixture(pdb, True))
    selection = "182-186,189,195-198,204"
    blocked = block(pdb, "B", selection)
    if sum(s[17:20] == "BLK" for s in blocked.splitlines()) != 82:
        raise RuntimeError("Unexpected number of blocked PDB atoms")
    (d/"blocked.pdb").write_text(blocked)
    blocked_cif = block(cif, "ChainAB", selection)
    if blocked_cif.count("BLK") != 2 * 82:
        raise RuntimeError("Both mmCIF residue name columns must be updated")
    (d/"blocked.cif").write_text(blocked_cif)

    def poses(rec):
        args = ["-R", rec, "-L", root/"data/1gcq_l.pdb", "-r", "3",
                "-T", "1", "-N", "3", "-o", "result.out"]
        return sample(d, root/"megadock", args, 80, 3)[0]

    compare(poses("blocked.pdb"), poses("blocked.cif"))
    block(pdb, "Z", selection, reject=True)
    block(cif, "ChainAB", "9999", reject=True)


def check_columns(d):
    path = d/"no-extension"
    header = ("# comment\ndata_test\n_struct.title\n;Title\nloop_\n_atom_site.id\n;\n"
              "loop_\n_atom_site_anisotrop.id\n_atom_site_anisotrop.U[1][1]\n1 0.05\nstop_\n#\n")
    fields = ("group_PDB auth_asym_id label_asym_id label_seq_id auth_seq_id "
              "label_comp_id auth_comp_id label_atom_id Cartn_y Cartn_x Cartn_z "
              "occupancy B_iso_or_equiv aniso_U[1][1] adp_type")
    # Only the first row matches by author IDs. The second falls back to
    # label IDs. The third has conflicting author and label identifiers.
    rows = ("ATOM 'AB' L 1 42\n'ALA' ALA CA 2.50 1.0 3 0.75 15.00 0.05 Uani\n"
            "HETATM ? AB 42 . GLY GLY N 2 1 4 1.00 17.00 . Biso "
            "ATOM Z AB 42 77 THR THR CA 5 6 7 1.00 18.00 . Biso\n")
    text = header + atom_loop(fields) + rows
    path.write_text(text + "#\n_entry.id test\n")
    out = block(path, "AB", "42")
    if "Title\nloop_\n_atom_site.id" not in out or "_entry.id" not in out:
        raise RuntimeError("Lost unrelated mmCIF metadata")
    if any(s in out.lower() for s in ("aniso", "uani", "stop_")):
        raise RuntimeError("Left anisotropic displacement data in blocked mmCIF")
    tokens = shlex.split(out, comments=True)
    data = tokens[tokens.index("_atom_site.adp_type")+1:tokens.index("_entry.id")]
    expected = ("ATOM AB L 1 42 BLK BLK CA 2.50 1.0 3 0.75 15.00 ? "
                "HETATM ? AB 42 . BLK BLK N 2 1 4 1.00 17.00 Biso "
                "ATOM Z AB 42 77 THR THR CA 5 6 7 1.00 18.00 Biso")
    if data != expected.split():
        raise RuntimeError(f"Unexpected mmCIF rows: {data}")

    for invalid in ("unknown format", "data_empty\n_entry.id test\n",
                    text + "ATOM AB\n", text + "'open\n", text + ";open\n",
                    "data_test\n" + atom_loop("label_comp_id label_seq_id") + "ALA 42\n"):
        path.write_text(invalid)
        block(path, "AB", "42", reject=True)


def check_single_site(d):
    path = d/"single.mmcif"
    site = ("DATA_one\n_atom_site.AUTH_asym_id AA\n_atom_site.auth_seq_id -2\n"
            "_atom_site.auth_comp_id 'GLY'\n_atom_site.label_atom_id CA\n"
            "_atom_site.Cartn_x 1\n_atom_site.Cartn_y 2\n_atom_site.Cartn_z 3\n")
    path.write_bytes((site + "_atom_site_anisotrop.id 1\n").replace("\n", "\r\n")
                     .encode("utf-8-sig"))
    if block(path, "AA", "-3--1").strip() != site.replace("'GLY'", "BLK").strip():
        raise RuntimeError("Unexpected single-site mmCIF output")
    for spec in ("-2,3-1", "-2,,2", "-2,2-"):
        block(path, "AA", spec, reject=True)

    atom = "ATOM      1  CA BGLY A  42       1.000   2.000   3.000  0.50 22.00           C\n"
    path.write_text(atom)
    if block(path, "A", "42") != atom.replace("GLY", "BLK"):
        raise RuntimeError("Lost PDB alternate location identifier")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="megadock-block-") as tmp:
        check_columns(Path(tmp))
        check_single_site(Path(tmp))
        check_docking(Path(tmp))
    print("PASS  block autodetection, mmCIF selection, diagnostics and PDB parity")
