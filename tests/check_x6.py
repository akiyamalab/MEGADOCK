#!/usr/bin/env python3
"""CPU regression test for the X transform, Linux x86-64 and C++17.

From the kit, run python3 tests/check_x6.py, or pass the kit directory.
Use the actual kernels on synthetic data, with a synchronous host model of
one block. This is an arithmetic and indexing test, not a test of CUDA
scheduling, compiler resources or performance. CSV on standard output.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


def region(path, start, stop):
    text = path.read_text(encoding="utf-8")
    i = text.index(start)
    return text[i:text.index(stop, i)]


def kernels(src):
    gpu = src / "gpu"
    # Keep the device code intact. The launcher is replaced by the host
    # scheduler, with the same tile size and block dimensions as production.
    mul = region(gpu / "reference_x.cuh", "__device__ __forceinline__ float2 xmul", "\n}")
    product = region(gpu / "spectrum.cuh", "__device__ __forceinline__ float2 md_product", "\n}")
    pair = region(gpu / "paired.cuh", "namespace md_gpu {", "// The forward Y transform")
    x6 = region(gpu / "x6.cuh", "namespace md_gpu {", "template<int R,int L,bool Split=false>\ninline void x6_launch")
    policy = (gpu / "policy.h").read_text(encoding="utf-8")
    policy = policy[policy.index("inline unsigned fft_variant_for("):]
    return "\n".join([mul, "}", product, "}", pair, "}", x6, "}",
                       "namespace md_gpu {", policy])


HOST = r"""
#include <ucontext.h>
#include <cassert>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <vector>

#define __device__
#define __global__
#define __forceinline__ inline
#define __shared__ static
struct alignas(8) float2 {float x,y;};
struct alignas(16) float4 {float x,y,z,w;};
float2 make_float2(float x,float y) {return {x,y};}
float2 make_cuComplex(float x,float y) {return {x,y};}
struct {int x;} threadIdx,blockIdx;
struct cudaDeviceProp {char name[32];};
void cudaGetDeviceProperties(cudaDeviceProp* p, int i) {
    assert(i==0);
    std::strcpy(p->name,"Tesla T4");
}
#define checkCudaErrors(e) (e)

namespace mdfft {float2 roots[1024];}
static ucontext_t host,context[512];
alignas(16) static char stacks[512][32768];
static std::function<void()> invoke;
static int finished,steps[512];
static float inbox[512];
static void entry() {invoke(); ++finished;}
void __syncthreads() {
    int i=threadIdx.x;
    ++steps[i];
    if(swapcontext(context+i,&host)!=0) std::abort();
}
float __shfl_xor_sync(unsigned mask,float v,int lane) {
    int i=threadIdx.x;
    assert(mask==0xffffffffu && lane>0 && lane<32);
    inbox[i]=v;
    __syncthreads();
    float r=inbox[i^lane];
    __syncthreads();
    return r;
}
void run(int count,int block,const std::function<void()>& f) {
    assert(count>0 && count<=512 && count%32==0);
    invoke=f;
    finished=0;
    blockIdx.x=block;
    for(int i=0;i<count;++i) {
        auto& c=context[i];
        if(getcontext(&c)!=0) std::abort();
        c.uc_stack.ss_sp=stacks[i]; c.uc_stack.ss_size=sizeof stacks[i];
        c.uc_stack.ss_flags=0; c.uc_link=&host; steps[i]=0;
        makecontext(&c,entry,0);
    }
    do {
        for(int i=0;i<count;++i) {
            threadIdx.x=i;
            if(swapcontext(&host,context+i)!=0) std::abort();
            assert(steps[i]==steps[0]);
        }
        assert(finished==0 || finished==count);
    } while(finished==0);
}
inline float2 xmul(float2, float2);
#include "md_small.cuh"
#include "gpu/radix.cuh"
#include "kernels.inc"

using Complex=std::complex<double>;
using Line=std::vector<Complex>;
Complex cv(float2 f) {return {f.x,f.y};}
float sample() {
    static uint32_t s=0x719341af;
    s^=s<<13; s^=s>>17; s^=s<<5;
    return (int(s>>8)-8388608)*(1.f/8388608.f);
}
// Independent, dense, unnormalized C2C transform with double roots.
Line dft(const Line& a,const Line& w,bool inv) {
    const int n=a.size();
    Line b(n);
    for(int j=0;j<n;++j)
        for(int k=0;k<n;++k)
            b[j]+=a[k]*(inv?w[j*k%n]:std::conj(w[j*k%n]));
    return b;
}

template<int R,int L> void test() {
    constexpr int N=R*L,H=N/2+1,C=N>192?8:16,B=N*H/C;
    constexpr bool has_split=L==10 || L==12 || L==16;
    static_assert(B*C==N*H);
    unsigned variant=md_gpu::fft_variant_for(N);
    int selected=variant&3u;
    assert(selected<=(has_split?2:1));
    std::unique_ptr<float2[]> src(new float2[N*N*N]);
    std::unique_ptr<float4[]> rec(new float4[N*N*H]);
    std::unique_ptr<float2[]> dst(new float2[N*N*H]);
    Line w(N);
    for(int i=0;i<N;++i) {
        w[i]=std::polar(1.,6.28318530717958647693*i/N);
        mdfft::roots[i]={float(w[i].real()),float(w[i].imag())};
    }
    double worst[3]={};
    // Include the DC and Nyquist bins, a line crossing, the central plane,
    // a second crossing, and the last bin. Check every X position in a tile.
    const int blocks[]={0,H/C,B/2,(N/2+1)*H/C,B-1};
    for(int b:blocks) {
        const int lo=b*C, hi=lo+C;
        for(int i=lo;i<hi;++i) {
            int y=i/H,z=i%H;
            for(int x=0;x<N;++x) {
                for(int a:{y*N+z, ((N-y)%N)*N+(N-z)%N}) {
                    const bool valid=x>=N/4 && x<3*N/4;
                    src[x*N*N+a]=valid?float2{sample(),sample()}:float2{NAN,NAN};
                }
                rec[x*N*H+i]={sample(),sample(),sample(),sample()};
            }
        }
        std::vector<Line> expected;
        for(int i=lo;i<hi;++i) {
            int y=i/H,z=i%H;
            Line u(N),v(N),p(N);
            for(int x=N/4;x<3*N/4;++x) {
                u[x]=cv(src[(x*N+y)*N+z]);
                v[x]=cv(src[(x*N+(N-y)%N)*N+(N-z)%N]);
            }
            u=dft(u,w,false); v=dft(v,w,false);
            for(int k=0;k<N;++k) {
                auto r=rec[k*N*H+i];
                p[k]=0.5*(std::conj(Complex(r.x,r.y))*u[k]+
                       Complex(r.z,r.w)*std::conj(v[(N-k)%N]));
            }
            expected.push_back(dft(p,w,true));
        }
        for(int mode=0;mode<=(has_split?2:1);++mode) {
            // NaNs detect unwritten values and reads outside the central half.
            for(int i=std::max(0,lo-1);i<std::min(N*H,hi+1);++i)
                for(int x=0;x<N;++x)
                    dst[(i/H*N+x)*H+i%H]={NAN,NAN};
            run(2*C*R,b,[&] {
                if(mode==0) md_gpu::paired_transform<R,L,C>(src.get(),rec.get(),dst.get());
                else if(mode==1) md_gpu::x6_transform<R,L,C,false>(src.get(),rec.get(),dst.get());
                else if constexpr(has_split)
                    md_gpu::x6_transform<R,L,C,true>(src.get(),rec.get(),dst.get());
            });
            for(int i:{lo-1,hi}) if(i>=0 && i<N*H)
                for(int x=0;x<N;++x) {
                    auto z=dst[(i/H*N+x)*H+i%H];
                    assert(std::isnan(z.x) && std::isnan(z.y));
                }
            for(int i=lo;i<hi;++i) {
                double e=0,norm=0;
                for(int x=0;x<N;++x) {
                    auto ref=expected[i-lo][x];
                    auto value=cv(dst[(i/H*N+x)*H+i%H]);
                    e+=std::norm(value-ref);
                    norm+=std::norm(ref);
                }
                double rel=std::sqrt(e/std::max(1.,norm));
                if(!std::isfinite(rel) || rel>=3e-6) {
                    std::fprintf(stderr,"FAIL N=%d mode=%d block=%d column=%d rel_L2=%.8g\n",N,mode,b,i,rel);
                    std::exit(1);
                }
                worst[mode]=std::max(worst[mode],rel);
            }
        }
    }
    for(int mode=0;mode<=(has_split?2:1);++mode)
        std::printf("%d,%u,%d,%d,%zu,%.8g\n",N,variant,mode,int(mode==selected),
                    sizeof(blocks)/sizeof(int)*C*N,worst[mode]);
}
int main() {
    std::puts("N,T4_variant,X_mode,T4_selected,complex_values,max_rel_l2");
    test<16,8>(); test<12,12>(); test<16,10>(); test<16,11>();
    test<16,12>(); test<16,14>(); test<16,16>();
}
"""


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    src = p.parse_args().root.resolve() / "src"
    # Inspect the checked-in dispatcher and ensure the tested modes
    # are precisely the ones wired to x6_launch in the application.
    calls = re.findall(r"x6_mode\s*==\s*(\d+)\s*&&\s*n\s*==\s*(\d+)\)\s*"
                       r"md_gpu::x6_launch<([^>]+)>", (src / "fft_process.cu").read_text())
    allowed = {(1, r*l): (r, l) for r, l in
               [(16, 8), (12, 12), (16, 10), (16, 11), (16, 12), (16, 14), (16, 16)]}
    allowed.update({(2, n): allowed[1, n] for n in (144, 160, 192, 256)})
    observed = {(int(m), int(n)): args.replace(" ", "") for m, n, args in calls}
    if observed != {(m, n): f"{r},{l}" + (",true" if m == 2 else "")
                    for (m, n), (r, l) in allowed.items()}:
        raise RuntimeError("X dispatch changed. Update the test coverage.")
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        (tmp / "kernels.inc").write_text(kernels(src))
        (tmp / "check.cpp").write_text(HOST)
        env = dict(os.environ, TMPDIR=name)
        for key in ("MD_GPU_MASK", "MD_FFT_VARIANT"):
            env.pop(key, None)
        subprocess.run([env.get("CXX", "g++"), "-O1", "-std=c++17", "-fno-strict-aliasing",
                        "-Wall", "-Wno-unknown-pragmas", "-I", str(src),
                        str(tmp / "check.cpp"), "-o", str(tmp / "check")], env=env, check=True)
        subprocess.run([str(tmp / "check")], env=env, check=True)


if __name__ == "__main__":
    main()
