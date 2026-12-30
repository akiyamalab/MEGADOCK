#!/usr/bin/env python3
"""Check native and optional external ranking, including paths with spaces."""
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    if not shutil.which("perl"):
        print("SKIP  ppiscore requires Perl")
        return
    script = Path(__file__).resolve().parents[1] / "ppiscore"
    with tempfile.TemporaryDirectory(prefix="megadock-ppi-") as tmp:
        d = Path(tmp)
        scores = d / "raw scores.out"
        ranking = d / "order.tsv"
        scores.write_text("80 1.2\n0 0 0\nrec 0 0 0\nlig 0 0 0\n" +
                          "".join(f"0 0 0 0 0 0 {x}\n" for x in (3, 2, 1)))

        def run(*args, expected=None):
            p = subprocess.run(["perl", script, *args], text=True, cwd=d,
                               timeout=10, capture_output=True)
            if expected is None:
                if p.returncode <= 0 or not p.stderr:
                    raise RuntimeError(f"Expected a diagnostic for {args}")
            elif p.returncode or p.stdout.strip() != expected:
                raise RuntimeError(f"Unexpected output for {args}: {p.stdout} {p.stderr}")

        run(scores, "3", expected="raw scores.out, E = 1.2247, 3 decoys")
        ranking.write_text("first\t8\nsecond\t2\nthird\t-1\n")
        run(scores, "2", ranking,
            expected="raw scores.out, E = -1.0000, 2 decoys, with Reranking")
        run(scores, "3", ranking,
            expected="raw scores.out, E = -1.2247, 3 decoys, with Reranking")
        for invalid in ("first\t1\n", "a\t3\nb\t2\nc\tNaN\n", "a 1\nb 2\nc 3\n"):
            ranking.write_text(invalid)
            run(scores, "3", ranking)
        run(scores, "4")
        run(scores, "0")
        run(d / "missing.out", "2")
        print("PASS  ppiscore raw scores, ranking order and input diagnostics")


if __name__ == "__main__":
    main()
