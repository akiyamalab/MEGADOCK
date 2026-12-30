#!/usr/bin/env python3
"""Check the MPI worker driver using the bundled job table. Run outside mpiexec."""
import argparse
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile

from mmcif_input import fixture


ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "bin/megadock-dp")
    parser.add_argument("--mpiexec", default=os.environ.get("MPIEXEC", "mpiexec"))
    parser.add_argument("--gpu-host-only", action="store_true",
                        help="run the CUDA MPI binary with no visible devices and -G 0")
    args = parser.parse_args()
    exe = args.binary.resolve(strict=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    if args.gpu_host_only:
        env["CUDA_VISIBLE_DEVICES"] = ""

    def launch(directory, table, ranks, jobs):
        cmd = shlex.split(args.mpiexec) + [
            "-n", str(ranks), str(exe), "-tb", table, "-lg", "test.log",
            "-T", "1", "-t", "1", "-E", "0", "-r", "3", "-N", "1",
        ]
        if args.gpu_host_only:
            cmd.extend(["-G", "0"])
        run = subprocess.run(cmd, cwd=directory, env=env, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        if run.returncode:
            raise RuntimeError(run.stdout[-3000:])
        log = (directory / "test.log").read_text()
        if f"MEGADOCK ver. {version} Master Process" not in log:
            raise RuntimeError("MPI log and executable versions differ")
        complete = re.findall(r"^(\d+)\s+EXEC=1 \(WID=\d+ END=1 RET=0 FILE=0\)$",
                              log, re.MULTILINE)
        if list(map(int, complete)) != list(range(1, len(jobs) + 1)):
            raise RuntimeError(log)
        for row in jobs:
            rec, lig = row.split("\t")
            stem = Path(rec).stem + "-" + Path(lig).stem
            result = (directory / (stem + ".out")).read_text().splitlines()
            if (len(result) != 5 or result[2].split()[0] != rec or result[3].split()[0] != lig
                    or not math.isfinite(float(result[4].split()[-1]))):
                raise RuntimeError(f"Invalid output from {stem}")
        print(f"PASS  {table}  {len(jobs)} jobs, {ranks} ranks")

    with tempfile.TemporaryDirectory(prefix="megadock-mpi-") as tmp:
        d = Path(tmp)
        version = None
        for ranks, flag in [(1, "-V"), (2, "--version")]:
            cmd = shlex.split(args.mpiexec) + ["-n", str(ranks), str(exe), flag]
            output = subprocess.check_output(cmd, cwd=d, env=env, text=True, timeout=60)
            match = re.fullmatch(r"MEGADOCK (\d+\.\d+\.\d+)", output.strip())
            if not match or (version and version != match[1]) or (d / "master.log").exists():
                raise RuntimeError(f"Unexpected MPI version output: {output}")
            version = match[1]
        print(f"PASS  MPI version {version} on one and two ranks")
        shutil.copytree(ROOT / "data", d / "data")
        lines = (d / "data/SAMPLE.table").read_text().splitlines()
        # A single worker processes multiple jobs with different inputs.
        launch(d, "data/SAMPLE.table", 2, lines[2:])
        # More workers than jobs must still allow a clean MPI_Finalize.
        (d / "one.table").write_text("\n".join(lines[:3]) + "\n")
        for f in d.glob("*.out"):
            f.unlink()
        launch(d, "one.table", 3, lines[2:3])
        # A single worker can switch between PDB and mmCIF in one table.
        (d / "rec.cif").write_text(fixture(d / "data/1gcq_r.pdb", True))
        (d / "lig.mmcif").write_text(fixture(d / "data/1gcq_l.pdb", False))
        jobs = ["rec.cif\tdata/1gcq_l.pdb", "data/1gcq_r.pdb\tlig.mmcif", "rec.cif\tlig.mmcif"]
        (d / "mixed.table").write_text("\n".join(lines[:2] + jobs) + "\n")
        launch(d, "mixed.table", 2, jobs)
        predictions = [(d / name).read_text().splitlines()[4] for name in
                       ("rec-1gcq_l.out", "1gcq_r-lig.out", "rec-lig.out")]
        if len(set(predictions)) != 1:
            raise RuntimeError(f"Inconsistent mixed-format results: {predictions}")


if __name__ == "__main__":
    main()
