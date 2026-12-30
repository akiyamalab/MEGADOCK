// Test arithmetic and indexing of single CUDA thread blocks using synchronous
// CPU contexts. This deliberately does not simulate scheduling or GPU speed.
#include <ucontext.h>
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <random>
#define __device__
#define __global__
#define __constant__
#define __forceinline__ inline
#define __shared__ static
#define CUDART_INF_F INFINITY
struct float2{float x,y;};
struct float4{float x,y,z,w;};
float2 make_float2(float x,float y){return {x,y};}
float2 make_cuComplex(float x,float y){return {x,y};}
float2 xmul(float2 u,float2 v){return {u.x*v.x-u.y*v.y,u.y*v.x+u.x*v.y};}
struct {int x;} threadIdx,blockIdx,blockDim;
static ucontext_t driver,ctx[512];
static char stacks[512][32768];
std::function<void()> body;
static int done;
static float mail[512];
void __syncthreads() {assert(!swapcontext(&ctx[threadIdx.x],&driver));}
float __shfl_xor_sync(unsigned m,float v,int k,int w=32){
    int i=threadIdx.x; assert(m==0xffffffff && k<w);
    mail[i]=v;__syncthreads();float r=mail[i^k];__syncthreads();return r;
}
unsigned __brev(unsigned v){unsigned r=0;for(int i=0;i<32;i++)r=(r<<1)|((v>>i)&1);return r;}
void megadock_argmax_shuffle_block(float v,int i,float*,int*,float*best,int*id){
    if(v>*best || (v==*best && i<*id)){*best=v;*id=i;}
}
void entry(){body();done++;}
void run(int count,int b,std::function<void()> fn){
    body=fn; blockDim.x=count;blockIdx.x=b;
    assert(count%32==0 && count<=512);
    for(int i=0;i<count;i++){
        assert(!getcontext(&ctx[i]));ctx[i].uc_stack.ss_sp=stacks[i];ctx[i].uc_stack.ss_size=sizeof stacks[i];ctx[i].uc_link=&driver;makecontext(&ctx[i],entry,0);
    }
    done=0;
    do {
        for(int i=0;i<count;i++){threadIdx.x=i;assert(!swapcontext(&driver,&ctx[i]));}
        assert(!done || done==count);
    }while(done!=count);
}
#include "md_small.cuh"
#include "gpu/twiddles.cuh"
namespace mdfft {float2 roots[1024];}

#include "host.inc"
using namespace std;
using Z=complex<double>;
using V=vector<Z>;
static mt19937 gen(16581);
float rnd(){return uniform_real_distribution<float>(-1,1)(gen);}
Z cv(float2 v){return {v.x,v.y};}
Z w[512];
V dft(const V& a,bool inv=false){
    int n=a.size();
    V b(n);
    for(int j=0;j<n;j++)for(int k=0;k<n;k++)b[j]+=a[k]*(inv?w[j*k%n]:conj(w[j*k%n]));
    return b;
}
double errors[5];
void check(int k,const V& ref,const V& got){
    double e=0,n=0;
    for(size_t i=0;i<ref.size();i++){e+=norm(ref[i]-got[i]);n+=norm(ref[i]);}
    errors[k]=max(errors[k],sqrt(e/max(1.,n)));
    if(!(e<max(1.,n)*1e-11)){fprintf(stderr,"k %d err %.3g n %.3g 0=%.3g vs %.3g\n",k,e,n,ref[0].real(),got[0].real());abort();}
}
template<int R,int L,int C> void check_x(){
    constexpr int N=R*L,H=N/2+1;
    vector<float2> src(N*N*N),dst(N*N*H);
    vector<float4> rec(N*N*H);
    for(int b:{0,H/C,N*H/C-1}){
            for(int h=0;h<C;h++){
            int i=b*C+h, y=i/H,z=i%H;
            for(int x=N/4;x<3*N/4;x++)for(int yz:{y*N+z,((N-y)%N)*N+(N-z)%N})src[x*N*N+yz]={rnd(),rnd()};
            for(int x=0;x<N;x++)rec[x*N*H+i]={rnd(),rnd(),rnd(),rnd()};
        }
        run(2*C*R,b,[&]{md_gpu::paired_transform<R,L,C>(src.data(),rec.data(),dst.data());});
        for(int h=0;h<C;h++){
            int i=b*C+h, y=i/H,z=i%H;
            V u(N),v(N),o(N),got(N);
            for(int x=0;x<N;x++){
                u[x]=cv(src[x*N*N+y*N+z]);
                v[x]=cv(src[x*N*N+((N-y)%N)*N+(N-z)%N]);
            }
            u=dft(u);v=dft(v);
            for(int x=0;x<N;x++){
                auto f=rec[x*N*H+i];
                o[x]=0.5*(conj(Z(f.x,f.y))*u[x]+Z(f.z,f.w)*conj(v[(N-x)%N]));
                got[x]=cv(dst[(y*N+x)*H+z]);
            }
            check(0,dft(o,true),got);
        }
    }
}
template<int R,int L> void check_y(){
    constexpr int N=R*L,S=N*N/2,C=16;
    vector<float2> src(N*S),dst(N*S);
    for(int b:{0,S/C-1}){
        for(int p=b*C;p<(b+1)*C;p++)for(int y=N/4;y<N*3/4;y++)src[y*S+p]={rnd(),rnd()};
        run(C*R,b,[&]{md_gpu::pruned_y<R,L,C>(src.data(),dst.data());});
        for(int p=b*C;p<(b+1)*C;p++){
            V u(N),got(N);
            for(int y=0;y<N;y++){u[y]=cv(src[y*S+p]);got[y]=cv(dst[(p/N)*N*N+y*N+p%N]);}
            check(1,dft(u),got);
        }
    }
}
template<int R,int L> void check_z(){
    constexpr int N=R*L,M=N/2,C=N>=224?8:16;
    vector<float2> dst(N*M*M),full(N*N*N);
    for(int g:{M-5,M}){
        int pad=(N-g)/2;
        vector<float> a(g*g*g),b(g*g*g);
        for(int block:{0,M*M/(2*C),M*M/C-1}){
            V orig[C];
            for(int l=0;l<C;l++){
                int r=block*C+l,x=r%M+N/4,y=r/M+N/4;
                orig[l].resize(N);
                if(x-pad>=0 && x-pad<g && y-pad>=0 && y-pad<g)for(int z=pad;z<pad+g;z++){
                    int j=((x-pad)*g+y-pad)*g+z-pad;
                    a[j]=rnd()>0?1.f:0.f;b[j]=rnd();orig[l][z]={a[j],b[j]};
                }
            }
            run(C*R,block,[&]{md_gpu::register_z<R,L,C>(dst.data(),g,a.data(),b.data(),full.data(),true);});
            for(int l=0;l<C;l++){
                int r=block*C+l,x=r%M+N/4,y=r/M+N/4;
                V got(N);
                for(int z=0;z<N;z++){got[z]=cv(dst[r*N+z]);assert(cv(full[(x*N+y)*N+z])==orig[l][z]);}
                check(2,dft(orig[l]),got);
            }
            assert(count(a.begin(),a.end(),0.f)==int(a.size()));assert(count(b.begin(),b.end(),0.f)==int(b.size()));
        }
    }
}
template<int N> void check_inverse(){
    constexpr int M=N/2,H=M+1;
    vector<float2> src(16*H);
    float best=-INFINITY;
    int id=-1,want=-1;
    double vmax=-INFINITY;
    for(int r=0;r<16;r++){
        V y(N);
        for(int k=0;k<=M;k++){
            auto v=src[r*H+k]=float2{rnd(),(k>0 && k<M)?rnd():0.f};y[k]=cv(v);if(k>0 && k<M)y[N-k]=conj(y[k]);
        }
        V a=dft(y,true);
        for(int z=0;z<N;z++)if(a[z].real()>vmax){vmax=a[z].real();want=N*N*r+z;}
    }
    run(128,0,[&]{zmax<N/16,8,true>(src.data(),&best,&id);});
    assert(id==want);
    check(3,V{vmax},V{double(best)*N*N*N});
}
template<int R,int L> void check_inverse_y(){
    constexpr int N=R*L,S=N*(N/2+1),C=16;
    vector<float2> src(N*S),dst(N*S);
    for(int block:{0,S/C-1}){
        for(int p=block*C;p<(block+1)*C;p++)for(int q=0;q<N;q++)src[q*S+p]={rnd(),rnd()};
        run(C*R,block,[&]{iy_stage<R,L,C>(src.data(),dst.data());});
        for(int p=block*C;p<(block+1)*C;p++){
            V u(N),v(N);
            for(int q=0;q<N;q++){u[q]=cv(src[q*S+p]);v[q]=cv(dst[q*S+p]);}
            check(4,dft(u,true),v);
        }
    }
}
template<int R,int L> void test(){
    constexpr int N=R*L;
    for(int i=0;i<N;i++){w[i]=polar(1.,2*M_PI*i/N);mdfft::roots[i]={float(w[i].real()),float(w[i].imag())};}
    fill_n(errors,5,0);
    check_x<R,L,8>();if constexpr(N<=192)check_x<R,L,16>();
    check_y<R,L>();check_z<R,L>();check_inverse<N>();check_inverse_y<R,L>();
    printf("%d,%.4g,%.4g,%.4g,%.4g,%.4g\n",N,errors[0],errors[1],errors[2],errors[3],errors[4]);fflush(stdout);
}
int main(){puts("N,paired_x_rel_l2,pruned_y_rel_l2,register_z_rel_l2,peak_rel_abs,inverse_y_rel_l2");test<16,8>();test<12,12>();test<16,10>();test<16,11>();test<16,12>();test<16,14>();test<16,16>();}
