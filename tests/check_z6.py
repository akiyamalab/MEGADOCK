#!/usr/bin/env python3
"""Host-only numerical test of the three inverse Z FFT variants on synthetic data.

Run python3 tests/check_z6.py [source-tree] with a C++17 compiler. The script
reads the actual kernel and dispatch header. Each sampled thread block is
replayed at the shared-memory barrier. Warp shuffles are reconstructed from
the values supplied by each lane. This does not simulate concurrent execution,
device-specific rounding, resource use, runtime caching or GPU performance.
"""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile

base = Path(__file__).resolve().parent
root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else base.parent
src = root/'src'
gpu = src/'gpu'
ref = (gpu/'reference_x.cuh').read_text()
roots = '\n'.join(x for x in ref.splitlines() if 'float2 gr' in x)
xmul = ref[ref.index('__device__ __forceinline__ float2 xmul'):].split('}',1)[0]+'}'
z6 = (gpu/'z6.cuh').read_text()
# Keep both switches and the launched block dimensions from the CUDA header.
z6, ninit = re.subn(r'init_z6<(\d+)><<<1,(\d+)>>>\(\);',
                    r'for(threadIdx.x=0;threadIdx.x<\2;++threadIdx.x) init_z6<\1>();', z6)
z6, nkern = re.subn(r'z6_peak<R,C,(\d)><<<blocks,R\*C>>>\(in,scores,indices\);',
                    r'run_host<R,C,\1>(in,scores,indices);', z6)
assert ninit==7 and nkern==3 and z6.count('__syncthreads();')==1
assert z6.count('    iy_fft(b);')==1
z6 = z6.replace('    iy_fft(b);','''    iy_fft(b);
    for (int j=0;j<8;++j) {
        const int k=(t%C)*N+2*(t/C+j*R);
        samples[k]=b[j].x;
        samples[k+1]=b[j].y;
    }''')
z6 = z6.replace('template<int R,int C>\ninline int z6_run',r'''
template<int R,int C,int Mode>
void run_host(const float2* in, float* scores, int* indices) {
    assert(blockDim.x==R*C && blockDim.x<=512);
    // First collect shuffle operands if needed, then populate shared
    // memory, then evaluate the outputs with all shared data available.
    for (pass=Mode==3?0:1;pass<3;++pass) {
        for (threadIdx.x=0;threadIdx.x<blockDim.x;++threadIdx.x) {
            turn=0;
            z6_peak<R,C,Mode>(in,scores,indices);
            assert(turn==((Mode==3 && threadIdx.x<C*8)?2*R:0));
        }
    }
}
template<int R,int C>
inline int z6_run''')
assert 'run_host(const' in z6
host = r"""
#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>
#define __device__
#define __global__
#define __constant__
#define __forceinline__ inline
#define __shared__ static
#define __syncthreads() do {if(pass<2)return;} while(0)
#define CUDART_INF_F INFINITY
#define checkCudaErrors(x) ((void)0)
struct float2{float x,y;};
float2 make_float2(float x,float y){return {x,y};}
struct {int x;} threadIdx,blockIdx,blockDim;
int pass,turn;
float mail[512][32],samples[32*256];
float __shfl_sync(unsigned mask,float v,int lane,int width){
    const int tid=threadIdx.x,j=turn++;
    assert(mask==0xffffffffu && width==8 && lane>=0 && lane<8 && j<32);
    if(!pass){mail[tid][j]=v;return v;}
    return mail[tid/width*width+lane][j];
}
float2 __ldg(const float2* x){return *x;}
void megadock_argmax_shuffle_block(float v,int i,float*,int*,float*best,int*id){
    if(v>*best || (v==*best && i<*id)){*best=v;*id=i;}
}
#include "xmul.inc"
#include "md_small.cuh"
#include "gpu/twiddles.cuh"
#include "roots.inc"
#include "z6.inc"
using namespace std;
using Z=complex<double>;
static mt19937 gen(16581);
float rnd(){return uniform_real_distribution<float>(-1,1)(gen);}
void test_z6(int N,int C){
    const int M=N/2,H=M+1,R=N/16,B=N*N/C;
    vector<Z> w(N);
    for(int i=0;i<N;i++) w[i]=polar(1.,2*acos(-1.0)*i/N);
    vector<float2> src(N*N*H);
    vector<float> best(B),first(C*N);
    vector<int> idx(B);
    vector<double> ref(C*N);
    double max_rel[3]={},max_signal[3]={};
    int tested=0;
    blockDim.x=C*R;
    md_gpu::prepare_z6(N);
    for(int block:{0,N/C, B/2, B-1}){
      for(int repeat=0;repeat<8;++repeat){
        double vmax=-INFINITY;
        int want=2147483647;
        for(int r=0;r<C;r++){
            const int row=block*C+r;
            vector<Z> y(N);
            for(int k=0;k<=M;k++){
                float2 v={rnd(),(k>0 && k<M)?rnd():0.f};
                if(repeat==0)v={0,0};
                if(repeat==1)v={k==M?-1.f:0.f,0.f};
                if(repeat==2)v={k==0?-1.f:0.f,0.f};
                src[row*H+k]=v;
                y[k]=Z(v.x,v.y);
                if(k>0 && k<M)y[N-k]=conj(y[k]);
            }
            for(int z=0;z<N;z++){
                double v=0;
                for(int k=0;k<N;++k)v+=(y[k]*w[z*k%N]).real();
                ref[r*N+z]=v;
                int id=((row%N)*N+row/N)*N+z;
                if(v>vmax || (v==vmax && id<want)){vmax=v;want=id;}
            }
        }
        blockIdx.x=block;
        for(int i=0;i<3;++i){
            const int variant=64*(i+1);
            fill_n(samples,C*N,NAN);
            best[block]=-INFINITY;idx[block]=2147483647;
            int blocks=md_gpu::z6_launch(N,(variant>>6)&3,src.data(),best.data(),idx.data());
            assert(blocks==B && idx[block]==want);
            if(i==0)copy_n(samples,C*N,first.begin());
            else assert(!memcmp(samples,first.data(),C*N*sizeof(float)));
            double e=abs(double(best[block])*N*N*N-vmax)/max(1.,abs(vmax));
            double num=0,den=0;
            for(int j=0;j<C*N;++j) {
                double delta=samples[j]-ref[j];
                num+=delta*delta;
                den+=ref[j]*ref[j];
            }
            double rel=sqrt(num/max(1.,den));
            max_rel[i]=max(max_rel[i],e);
            max_signal[i]=max(max_signal[i],rel);
            assert(e<2.e-6 && rel<2.e-6);
        }
        ++tested;
      }
    }
    for(int i=0;i<3;++i)
        printf("%d,%d,%d,%d,%d,%.6g,%.6g\n",N,64*(i+1),C,tested,tested*C*N,max_rel[i],max_signal[i]);
}
int main(){
    puts("N,variant,rows_per_block,blocks_checked,real_values_checked,max_peak_relative_error,max_signal_relative_l2");
    for(int n:{128,144,160,176,192,224,256})test_z6(n,(n==144||n==176)?32:16);
}
"""
with tempfile.TemporaryDirectory() as d:
    tmp=Path(d)
    (tmp/'roots.inc').write_text(roots)
    (tmp/'xmul.inc').write_text(xmul)
    (tmp/'z6.inc').write_text(z6)
    (tmp/'test.cpp').write_text(host)
    subprocess.run([os.environ.get('CXX','g++'),'-O2','-std=c++17','-Wall',
                    '-Wno-unknown-pragmas','-I',str(src),str(tmp/'test.cpp'),
                    '-o',str(tmp/'test')],check=True,env=dict(os.environ,TMPDIR=d))
    subprocess.run([str(tmp/'test')],check=True)
