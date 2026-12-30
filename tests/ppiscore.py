#!/usr/bin/env python3
"""Check the ppiscore CLI and Python API with native and external rankings."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile

# Prefer the public module over this test script with the same filename.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ppiscore import calculate_ppiscore


def main():
    with tempfile.TemporaryDirectory(prefix="megadock-ppi-") as tmp:
        d = Path(tmp)
        scores = d / "raw scores.out"
        ranking = d / "order.tsv"
        header = "80 1.2\n0 0 0\nrec 0 0 0\nlig 0 0 0\n"
        scores.write_text(header + "".join(f"0 0 0 0 0 0 {x}\n" for x in (3, 2, 1)))

        def run(*args, expected=None):
            p = subprocess.run([ROOT / "ppiscore", *map(str, args)], text=True, cwd=d,
                               timeout=10, capture_output=True)
            if expected is None:
                if p.returncode <= 0 or p.stdout or not p.stderr.startswith(("Usage:", "ppiscore:")):
                    raise RuntimeError(f"Expected a diagnostic for {args}")
            elif p.returncode or p.stderr or p.stdout != expected + "\n":
                raise RuntimeError(f"Unexpected output for {args}: {p.stdout} {p.stderr}")

        def check(expected, *args):
            try:
                value = calculate_ppiscore(*args)
            except (ValueError, OSError) as exc:
                if expected in (ValueError, OSError) and isinstance(exc, expected):
                    return
                raise
            if not isinstance(value, float) or not isinstance(expected, float) or not math.isclose(
                    value, expected, rel_tol=1e-12, abs_tol=1e-12):
                raise RuntimeError(f"Expected {expected} for {args}, got {value}")

        # The API returns the unrounded population z-score. The CLI prints four decimals.
        run()
        run(scores)
        run(scores, 2, ranking, "extra")
        run(scores, 3, expected="raw scores.out, E = 1.2247, 3 decoys")
        check(math.sqrt(1.5), scores, 3)
        ranking.write_text("first\t8\nsecond\t2\nthird\t-1\n")
        run(scores, 2, ranking, expected="raw scores.out, E = -1.0000, 2 decoys, with Reranking")
        run(scores, 3, ranking, expected="raw scores.out, E = -1.2247, 3 decoys, with Reranking")
        check(-math.sqrt(1.5), str(scores), 3, str(ranking))
        check(-1.0, scores, 2, ranking)

        # Equal numeric keys preserve input order, even if labels sort differently.
        ranking.write_text("first\t8\nz\t-1.0\na\t-1\n")
        run(scores, 2, ranking, expected="raw scores.out, E = 1.0000, 2 decoys, with Reranking")
        check(1.0, scores, 2, ranking)

        for invalid in ("a\t1\nb\t2\n", "a\t1\nb\t2\nc\t3\nd\t4\n",
                        "a\t3\nb\t2\nc\tNaN\n", "a\t1\nb\tinf\nc\t3\n", "a 1\nb 2\nc 3\n"):
            ranking.write_text(invalid)
            run(scores, 2, ranking)
            check(ValueError, scores, 2, ranking)
        for count in (4, 0, -1, 1.5):
            run(scores, count)
            check(ValueError, scores, count)
        for count in ("2", True, None):
            check(ValueError, scores, count)
        for args in [(d / "missing.out", 2), (scores, 2, d / "missing.tsv")]:
            run(*args)
            check(OSError, *args)

        zero = "raw scores.out, !!zero divided error!!"
        run(scores, 1, expected=zero)
        check(ValueError, scores, 1)
        # The rounded arithmetic mean of three 0.1 values differs from 0.1.
        for value, count in (("5", 2), ("0.1", 3)):
            scores.write_text(header + f"0 0 0 0 0 0 {value}\n" * count)
            run(scores, count, expected=zero)
            check(ValueError, scores, count)
        for malformed in ("80 1.2\n", header + "0 0 0 0 0 0\n", header + "0 0 0 0 0 0 NaN\n",
                          header + "0 0 0 0 0 0 -inf\n", header + "0 0 0 0 0 0 bad\n",
                          header + "0 0 0 0 0 0 1_000\n"):
            scores.write_text(malformed)
            run(scores, 1)
            check(ValueError, scores, 1)
        print("PASS  ppiscore CLI and Python API, ranking, zero variance and diagnostics")


if __name__ == "__main__":
    main()
