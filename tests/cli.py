#!/usr/bin/env python3
"""Exercise the distributed examples and command-line compatibility."""
import argparse
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]


def execute(cwd, args, expect_success=True, **env):
    config = {k: v for k, v in os.environ.items()
              if not k.startswith(("MD_", "MEGADOCK_", "OMP_"))}
    config.update(OMP_NUM_THREADS="2", OMP_DYNAMIC="FALSE")
    config.update(env)
    p = subprocess.run(args, cwd=cwd, env=config, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=120)
    if (p.returncode == 0) != expect_success or p.returncode < 0:
        raise RuntimeError(f"exit {p.returncode} for {args}\n{p.stdout}")
    return p.stdout


def sample(cwd, exe, args, n, count, **env):
    path = cwd/"result.out"
    path.unlink(missing_ok=True)
    log = execute(cwd, [exe, *args], **env)
    lines = path.read_text().splitlines()
    if len(lines) != 4+count or int(lines[0].split()[0]) != n:
        raise RuntimeError(f"Unexpected dimensions or prediction count\n{log}")
    ranks = [line.split() for line in lines[4:]]
    if not all(len(row) == 7 and all(math.isfinite(float(x)) for x in row) for row in ranks):
        raise RuntimeError("Invalid result")
    scores = [float(row[-1]) for row in ranks]
    if sorted(scores, reverse=True) != scores:
        raise RuntimeError("Predictions are not ordered by score")
    return ranks, log


def compare(a, b):
    if len(a) != len(b):
        raise RuntimeError("Different number of predictions")
    for left, right in zip(a, b):
        if left[:-1] != right[:-1] or abs(float(left[-1])-float(right[-1])) > 0.04:
            raise RuntimeError(f"Sample differs: {left} vs {right}")


def check_native_table(cwd, gpu, args):
    # At 1.1 A spacing 1GCQ needs a 44-point spatial grid, hence an 88-point FFT.
    flags = args + ["-G", "1", "-v", "1.1"]
    default, _ = sample(cwd, gpu, flags, 96, 3)
    enabled, _ = sample(cwd, gpu, flags, 96, 3, MD_NATIVE_TABLE="1")
    compare(default, enabled)
    sample(cwd, gpu, flags, 88, 3, MD_NATIVE_TABLE="0")
    sample(cwd, gpu, flags, 88, 3, MD_PAD_FFT="0")
    sample(cwd, gpu, flags, 112, 3, MD_PAD_FFT="112")
    for extra in (["-F", "88"], ["-O"], ["-t", "2"], ["-T", "2"]):
        sample(cwd, gpu, flags + extra, 88, 3)
    print("PASS  GPU FFT length table default, opt-out and overrides")


def check_version(cwd, exe):
    version = execute(cwd, [exe, "--version"], CUDA_VISIBLE_DEVICES="").strip()
    match = re.fullmatch(r"MEGADOCK (\d+\.\d+\.\d+)", version)
    if not match or execute(cwd, [exe, "-V"], CUDA_VISIBLE_DEVICES="").strip() != version:
        raise RuntimeError(f"Unexpected version from {exe}: {version}")
    help_text = execute(cwd, [exe, "-h"], CUDA_VISIBLE_DEVICES="")
    if f"MEGADOCK ver. {match[1]} " not in help_text or "--version" not in help_text:
        raise RuntimeError(f"Inconsistent help banner for {exe}")
    return version


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gpu", action="store_true", help="also test an available CUDA device")
    p.add_argument("--gpu-host-only", action="store_true",
                   help="check the CUDA binary on a machine without a GPU")
    opts = p.parse_args()
    cpu, gpu = root/"megadock", root/"megadock-gpu"
    with tempfile.TemporaryDirectory(prefix="megadock-test-") as tmp:
        d = Path(tmp)
        shutil.copytree(root/"data", d/"data")
        args = ["-R","data/1gcq_r.pdb","-L","data/1gcq_l.pdb",
                "-r","3","-N","3","-o","result.out","-T","1"]
        version = check_version(d, cpu)
        for key, value in [("-t","0"),("-F","81"),("-F","-2"),("-F","abc"),
                           ("-F","4096"),("-l","5"),("-v","0")]:
            execute(d, [cpu, *args, key, value], False)
        reference, _ = sample(d, cpu, args, 80, 3, MD_HOST_SIMD="0")
        if reference[0][3:6] != ["74", "67", "1"] or abs(float(reference[0][6])-3124.81) > 0.04:
            raise RuntimeError(f"Unexpected peak in the bundled example: {reference[0]}")
        execute(d, [root/"decoygen", "decoy.pdb","data/1gcq_l.pdb","result.out","1"])
        if "ATOM" not in (d/"decoy.pdb").read_text():
            raise RuntimeError("Empty decoy")
        for extra, env in [(["-F","0"],{}), (["-T","2"],{}),
                           (["-T","4"],{"OMP_THREAD_LIMIT":"1"}),
                           (["-F","80"],{"MD_HOST_ISA":"avx2"})]:
            compare(reference, sample(d,cpu,args+extra,80,3,**env)[0])
        sample(d,cpu,args+["-F","82"],82,3)
        sample(d,cpu,args+["-v","1.1"],88,3)
        sample(d,cpu,args+["-t","3","-N","9"],80,9)
        print("PASS  CPU, fallback FFT, thread limits, CLI, decoygen")
        if opts.gpu or opts.gpu_host_only:
            if check_version(d, gpu) != version:
                raise RuntimeError("CPU and GPU versions differ")
            for extra in [["-G","0"],["-G0"]]:
                compare(reference, sample(d,gpu,args+extra,80,3,CUDA_VISIBLE_DEVICES="")[0])
            print("PASS  CUDA binary with hidden devices and -G 0")
        if opts.gpu:
            check_native_table(d, gpu, args)
            for n in [80,82,128,144,160,176,192,224,256]:
                flags = args+["-G","1","-F",str(n)]
                a, _ = sample(d,gpu,flags,n,3,MD_FFT_VARIANT="0")
                b, _ = sample(d,gpu,flags,n,3)
                compare(a,b)
            sample(d,gpu,args+["-G","1","-t","3","-N","9"],80,9)
            print("PASS  GPU, generic FFT, specialized FFT and top 3")


if __name__ == "__main__":
    main()
