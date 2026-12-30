#!/usr/bin/env python3
"""CPU arithmetic emulation of selected v5 FFT blocks on Linux x86-64.

Usage from a patched source tree: python3 tests/check_fft_blocks.py
Outputs relative errors against a double-precision direct DFT. Tests numerical
indexing and packing for synthetic inputs only. No GPU timings, scheduling or
resource checks are possible with this harness.
"""
import os
import re
import subprocess
import tempfile
from pathlib import Path

tests=Path(__file__).resolve().parent
root=tests.parent
source=root/'src'
gpu=source/'gpu'

def extract():
    paired=(gpu/'paired.cuh').read_text()
    paired=re.sub(r'<<<[^\n]*?>>>','',paired)
    spec=(gpu/'spectrum.cuh').read_text()
    product=spec[spec.index('__device__ __forceinline__ float2 md_product'):spec.index('__global__ void convolution_hermitian_half')]
    ref=(gpu/'reference_x.cuh').read_text()
    roots='\n'.join(line for line in ref.splitlines() if 'float2 gr' in line)
    lane=ref[ref.index('template<int R,int W,bool Back>'):ref.index('template<int R,int W,int A,bool Back>')]
    z=(gpu/'z_peak.cuh').read_text().split('static int zlaunch')[0]
    y=(gpu/'forward_inverse.cuh').read_text()
    inverse_y=y[y.index('template<int N> __device__ __forceinline__ float2 iy_root'):y.index('template<int C> static void iy_dispatch')]
    return '\n'.join([product,paired,roots,lane,z,inverse_y]).replace('#pragma once','')

with tempfile.TemporaryDirectory() as d:
    tmp=Path(d)
    (tmp/'host.inc').write_text(extract())
    exe=tmp/'fft_blocks'
    subprocess.run([os.environ.get('CXX','g++'),'-O1','-std=c++17','-Wall',
                    '-Wno-unknown-pragmas','-I',str(source),'-I',str(tmp),
                    str(tests/'fft_blocks.cpp'),'-o',str(exe)],check=True)
    subprocess.run([str(exe)],check=True)
