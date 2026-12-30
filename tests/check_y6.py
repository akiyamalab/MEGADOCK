#!/usr/bin/env python3
"""CPU emulation using tests/fft_blocks.cpp. Set Y6_FULL=1 to compare all blocks."""
from pathlib import Path
import sys,os,subprocess,tempfile,re
test=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else test.parent
src=base/'src'
gpu=src/'gpu'
with tempfile.TemporaryDirectory(dir=test) as tmp:
 t=Path(tmp)
 h=(base/'tests/fft_blocks.cpp').read_text().split('template<int R,int L,int C> void check_x()')[0]
 y=(gpu/'forward_inverse.cuh').read_text()
 y=y[y.index('template<int N> __device__ __forceinline__ float2 iy_root'):y.index('template<int C> static void iy_dispatch')]
 y='\n'.join([line for line in (gpu/'reference_x.cuh').read_text().splitlines() if 'float2 gr' in line]+[y])
 f=(gpu/'paired.cuh').read_text()
 f='namespace md_gpu {\n'+f[f.index('template<int R,int L,int C>\n__global__ void pruned_y'):f.index('template<int R,int L>\ninline void paired_launch')]+'}\n'
 path=gpu/'y6.cuh'
 if not path.exists():path=test/'src/gpu/y6.cuh'
 new=re.sub(r'<<<[^\n]*?>>>','',path.read_text())
 (t/'host.inc').write_text(y+f+'float4 make_float4(float a,float b,float c,float d){return {a,b,c,d};}\n'+new)
 s=r"""
#include <cstring>
template<int R,int L,bool Forward> void test(){
    constexpr int N=R*L,S=N*(N/2+!Forward),C=16;
    for(int i=0;i<N;i++){
        w[i]=polar(1.,2*M_PI*i/N);
        mdfft::roots[i]={float(w[i].real()),float(w[i].imag())};
    }
    vector<float2> src(N*S),dst(N*S),ref(N*S);
    fill_n(errors,5,0);
    bool all=(getenv("Y6_FULL")!=nullptr);
    for(int block=0;block<S/C;++block){
        bool sample=block==0||block==N/C-1||block==N/C||block==S/C/2-1||block==S/C/2||block==S/C-1;
        for(int p=block*C;p<(block+1)*C;p++)for(int q=0;q<N;q++)src[q*S+p]={rnd(),rnd()};
        if(!all && !sample)continue;
        run(C*R,block,[&]{
            if(Forward) md_gpu::pruned_y<R,L,C>(src.data(),ref.data());
            else iy_stage<R,L,C>(src.data(),ref.data());
        });
        for(int mode:{1,2}){
            if(mode==1) run(C*R,block,[&]{md_gpu::y6_split<R,L,Forward>(src.data(),dst.data());});
            else run(C*R/2,block,[&]{md_gpu::y6_vec<R,L,Forward>(reinterpret_cast<const float4*>(src.data()),reinterpret_cast<float4*>(dst.data()));});
            for(int q=0;q<N;++q){
                int p=block*C;
                int begin=Forward?(p/N)*N*N+q*N+p%N:q*S+p;
                assert(!memcmp(dst.data()+begin,ref.data()+begin,C*sizeof(float2)));
            }
            if(!sample) {
                for(int q=0;q<N;++q){
                    int p=block*C;
                    int begin=Forward?(p/N)*N*N+q*N+p%N:q*S+p;
                    fill_n(dst.data()+begin,C,make_float2(0,0));
                }
                continue;
            }
            for(int p=block*C;p<(block+1)*C;p++){
                V u(N),v(N);
                for(int q=0;q<N;q++){
                    if(!Forward || (q>=N/4 && q<3*N/4))u[q]=cv(src[q*S+p]);
                    v[q]=cv(dst[Forward?(p/N)*N*N+q*N+p%N:q*S+p]);
                    dst[Forward?(p/N)*N*N+q*N+p%N:q*S+p]={0,0};
                }
                check(mode,dft(u,!Forward),v);
            }
        }

    }
    printf("%d,%s,%.6g,%.6g\n",N,Forward?"forward":"inverse",errors[1],errors[2]);
}
int main(){
    puts("N,direction,split_rel_l2,vector_rel_l2");
    test<12,12,true>();
    test<12,12,false>();
    test<16,10,true>();
    test<16,10,false>();
}
"""
 (t/'y6.cpp').write_text(h+s)
 exe=t/'y6'
 subprocess.run([os.environ.get('CXX','g++'),'-O2','-fno-strict-aliasing','-std=c++17','-Wall','-Wno-unknown-pragmas','-I',str(src),'-I',str(t),str(t/'y6.cpp'),'-o',str(exe)],check=True,env={**os.environ,'TMPDIR':str(t)})
 subprocess.run([str(exe)],check=True)
