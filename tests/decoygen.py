#!/usr/bin/env python3
"""Exercise decoygen with valid, missing and malformed inputs."""
import argparse
from pathlib import Path
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "decoygen")
    exe = parser.parse_args().binary.resolve(strict=True)

    with tempfile.TemporaryDirectory(prefix="megadock-decoygen-") as tmp:
        d = Path(tmp)
        atom = ("ATOM      1  CA  GLY A   1    "
                "   1.000  -2.000   3.000  1.00 18.00           C  \n")
        ligand = d / "input ligand.pdb"
        results = d / "result.out"
        output = d / "output.pdb"
        # Paths in a .out header may contain spaces or exceed 300 bytes.
        header = ("80\t1.20\n0 0 0\nrec.pdb\t0 0 0\n" +
                  "a" * 310 + " input ligand.pdb\t0 0 0\n")
        first = "0 0 0 0 0 0 10.00\n"
        second = "0 0 0 79 0 1 9.00\n"
        ligand.write_text(atom)
        results.write_text(header + first + second)

        def run(*args, valid=False):
            p = subprocess.run([exe, *args], cwd=d, capture_output=True, text=True, timeout=10)
            if (p.returncode == 0) != valid or p.returncode < 0 or (not valid and not p.stderr):
                raise RuntimeError(f"unexpected exit {p.returncode} for {args}: {p.stderr}")

        run(output, ligand, results, "1", valid=True)
        if output.read_text() != atom:
            raise RuntimeError("Identity transform changed the ligand")
        run(output, ligand, results, "2", valid=True)
        expected = atom[:30] + "   2.200  -2.000   1.800" + atom[54:]
        if output.read_text() != expected:
            raise RuntimeError("Invalid rank selection or periodic translation")

        # A failed conversion must not overwrite an existing output or an input.
        run()
        for rank in ("0", "-1", "1.2", "1abc", "invalid", "99999999999999", "3"):
            run(output, ligand, results, rank)
        run(output, "missing.pdb", results, "1")
        run(output, ligand, "missing.out", "1")
        run(output, results, ligand, "1")
        run(output, ligand, ligand, "1")
        run("missing/output.pdb", ligand, results, "1")
        run(ligand, ligand, results, "1")
        run(results, ligand, results, "1")
        if ligand.read_text() != atom or results.read_text() != header + first + second:
            raise RuntimeError("An input was overwritten")
        for content in ("", "80 1.20\n", header + "0 0 0 0 0 0\n" + second,
                        header + "0 0 0 80 0 0 1\n", header + "0 0 0 0 0 0 nan\n"):
            (d / "bad.out").write_text(content)
            run(output, ligand, "bad.out", "1")
        for content in ("", "REMARK no atoms\n", atom + "ATOM    2\n",
                        atom[:30] + " invalid" + atom[38:]):
            (d / "bad.pdb").write_text(content)
            run(output, "bad.pdb", results, "1")
        if output.read_text() != expected:
            raise RuntimeError("An unsuccessful conversion overwrote the output")
        print("PASS  decoygen transformations, rank and input validation, file handling")


if __name__ == "__main__":
    main()
