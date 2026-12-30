#pragma once
#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>

// Unnormalized mixed radix Stockham. One block owns one line. The two
// shared arrays permit in-place passes with no global scratch storage.
#include "md_small.cuh"
namespace mdfft {
constexpr int limit = 1024;
__constant__ float2 roots[limit];
inline void prepare(int n) {
    if (n < 2 || n > limit || (n & 1)) {
        fprintf(stderr,"MDFFT requires even lengths from 2 through %d, got %d\n",limit,n);
        exit(2);
    }
    float2 h[limit];
    for (int j=0;j<n;++j) {
        double t=6.28318530717958647693*j/n;
        h[j]=make_float2(float(cos(t)),float(sin(t)));
    }
    checkCudaErrors(cudaMemcpyToSymbol(roots,h,n*sizeof(float2)));
}
// Input and output use [x][y][z]. For C2R the X and Y passes retain
// n/2+1 bins. Only the final Z pass reconstructs the conjugate half.
template<bool Inverse, bool Real=false>
__global__ void lines(int n,int stride,int count,const float2 *src,float2 *dst) {
    extern __shared__ float2 data[];
    float2 *a=data,*b=data+n;
    int line=blockIdx.x;
    if(line>=count)return;
    int base=Real?line*(n/2+1):(line/stride)*stride*n+line%stride;
    for(int j=threadIdx.x;j<n;j+=blockDim.x) {
        bool mirror=Real && j>n/2;
        float2 z=src[base+(mirror?n-j:j)*stride];
        if(mirror)z.y=-z.y;
        a[j]=z;
    }
    __syncthreads();
    for(int p=1;p<n;) {
        int rem=n/p;
        int r=(rem%4==0)?4:2;
        if(rem%2) {r=3; while(rem%r)r+=2;}
        int size=p*r, step=n/size;
        for(int j=threadIdx.x;j<n;j+=blockDim.x) {
            int h=j%size, off=(j/size)*p+h%p;
            float2 sum=a[off];
            int k=0,delta=h*step;
            for(int i=1;i<r;i++) {
                k+=delta; if(k>=n)k-=n;
                float2 w=roots[k],v=a[off+i*(n/r)];
                if(!Inverse)w.y=-w.y;
                sum.x+=w.x*v.x-w.y*v.y;
                sum.y+=w.x*v.y+w.y*v.x;
            }
            b[j]=sum;
        }
        __syncthreads();
        float2 *tmp=a;a=b;b=tmp;p=size;
    }
    for(int j=threadIdx.x;j<n;j+=blockDim.x) {
        if(Real)reinterpret_cast<float*>(dst)[line*n+j]=a[j].x;
        else dst[base+j*stride]=a[j];
    }
}

// Adjacent lines share one CTA. Each thread performs an R or L point
// transform in registers. All loads finish before in-place writes start.
template<int R,int L,bool Z,bool Peak=false,bool Center=false> __global__ void tile(int stride,int count,
        const float2 *src,float2 *dst,bool inv,bool real,
        float *scores=nullptr,int *indices=nullptr) {
    constexpr int N=R*L, C=(N>320?8:16), PAD=Z?(L+1):L;
    __shared__ float2 sm[C*R*PAD];
    // Only the wide forward path is centered. Z omits outer Y rows.
    if constexpr (Center) { inv=false; real=false; stride=Z?1:N; count=N*N/2; }
    const int offset=Center && Z ? blockIdx.y*N+N/4 : 0;
    int tid=threadIdx.x;
    if(tid<C*L){
        int q=Z?tid%L:tid/C, c=Z?tid/L:tid%C, line=blockIdx.x*C+c+offset;
        int start=Z?line*(real?N/2+1:N):line/stride*stride*N+line%stride;
        float2 a[R];
        #pragma unroll
        for(int j=0;j<R;++j){
            int k=q+L*j;
            bool mirror=Z && real && k>N/2;
            // Y must synthesize zeros for the omitted, possibly stale rows.
            const bool valid=line<count && (!Center || (k>=N/4 && k<3*N/4));
            float2 v=valid?src[start+(mirror?N-k:k)*stride]:make_float2(0,0);
            if(mirror || !inv)v.y=-v.y;
            a[j]=v;
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;++j){
            float2 v=a[j],w=roots[q*j];
            sm[Z?(c*R+j)*PAD+q:(j*L+q)*C+c]=make_float2(v.x*w.x-v.y*w.y,v.x*w.y+v.y*w.x);
        }
    }
    __syncthreads();
    int q=Z?tid%R:tid/C, c=Z?tid/R:tid%C, line=blockIdx.x*C+c+offset;
    float best=-CUDART_INF_F;
    int index=2147483647;
    if(tid<C*R && line<count){
        int start=Z?line*N:line/stride*stride*N+line%stride;
        float2 b[L];
        #pragma unroll
        for(int j=0;j<L;++j)b[j]=sm[Z?(c*R+q)*PAD+j:(q*L+j)*C+c];
        iy_fft(b);
        #pragma unroll
        for(int j=0;j<L;++j){
            int k=start+(q+R*j)*stride;
            if constexpr(Peak) {
                const float score=b[j].x/(N*N*N);
                if(megadock_argmax_better(score,k,best,index)) {
                    best=score;
                    index=k;
                }
            } else if(Z && real) reinterpret_cast<float*>(dst)[k]=b[j].x;
            else dst[k]=make_float2(b[j].x,inv?b[j].y:-b[j].y);
        }
    }
    if constexpr(Peak) {
        __shared__ float ws[16];
        __shared__ int wi[16];
        megadock_argmax_shuffle_block(best,index,ws,wi,scores+blockIdx.x,indices+blockIdx.x);
    }
}
template<int R,int L> inline void tiled3(const float2 *src,float2 *dst,bool inv,bool real){
    constexpr int n=R*L, C=(n>320?8:16), threads=C*R, blocks=(n*n+C-1)/C;
    int width=real?n/2+1:n, xy=(width*n+C-1)/C;
    if(!real) tile<R,L,true><<<blocks,threads>>>(1,n*n,src,dst,inv,false);
    float2 *buf=real?const_cast<float2*>(src):dst;
    tile<R,L,false><<<xy,threads>>>(width,width*n,buf,buf,inv,false);
    tile<R,L,false><<<xy,threads>>>(width*n,width*n,buf,buf,inv,false);
    if(real)tile<R,L,true><<<blocks,threads>>>(1,n*n,buf,dst,true,true);
    checkCudaErrors(cudaGetLastError());
}
inline bool dispatch(int n,const float2* a,float2* b,bool inv,bool real){
    switch(n){
    case 64: tiled3<8,8>(a,b,inv,real);return true;
    case 72: tiled3<9,8>(a,b,inv,real);return true;
    case 80: tiled3<10,8>(a,b,inv,real);return true;
    case 84: tiled3<12,7>(a,b,inv,real);return true;
    case 88: tiled3<11,8>(a,b,inv,real);return true;
    case 96: tiled3<12,8>(a,b,inv,real);return true;
    case 100: tiled3<10,10>(a,b,inv,real);return true;
    case 108: tiled3<12,9>(a,b,inv,real);return true;
    case 112: tiled3<14,8>(a,b,inv,real);return true;
    case 120: tiled3<12,10>(a,b,inv,real);return true;
    case 128: tiled3<16,8>(a,b,inv,real);return true;
    case 144: tiled3<12,12>(a,b,inv,real);return true;
    case 160: tiled3<16,10>(a,b,inv,real);return true;
    case 176: tiled3<16,11>(a,b,inv,real);return true;
    case 192: tiled3<16,12>(a,b,inv,real);return true;
    case 200: tiled3<20,10>(a,b,inv,real);return true;
    case 224: tiled3<16,14>(a,b,inv,real);return true;
    case 256: tiled3<16,16>(a,b,inv,real);return true;
    case 288: tiled3<18,16>(a,b,inv,real);return true;
    case 320: tiled3<20,16>(a,b,inv,real);return true;
    case 352: tiled3<22,16>(a,b,inv,real);return true;
    case 384: tiled3<24,16>(a,b,inv,real);return true;
    case 400: tiled3<20,20>(a,b,inv,real);return true;
    case 448: tiled3<28,16>(a,b,inv,real);return true;
    case 480: tiled3<30,16>(a,b,inv,real);return true;
    case 512: tiled3<32,16>(a,b,inv,real);return true;
    default:return false;
    }
}
template<bool Inverse> inline void complex3(int n,const float2* in,float2* out) {
    if(dispatch(n,in,out,Inverse,false))return;
    int threads=n<256?n:256, bytes=2*n*sizeof(float2);
    lines<Inverse><<<n*n,threads,bytes>>>(n,1,n*n,in,out);
    lines<Inverse><<<n*n,threads,bytes>>>(n,n,n*n,out,out);
    lines<Inverse><<<n*n,threads,bytes>>>(n,n*n,n*n,out,out);
    checkCudaErrors(cudaGetLastError());
}
inline void real3(int n,float2* half,float2* out) {
    if(dispatch(n,half,out,true,true))return;
    int threads=n<256?n:256, bytes=2*n*sizeof(float2), h=n/2+1;
    lines<true><<<n*h,threads,bytes>>>(n,n*h,n*h,half,half);
    lines<true><<<n*h,threads,bytes>>>(n,h,n*h,half,half);
    lines<true,true><<<n*n,threads,bytes>>>(n,1,n*n,half,out);
    checkCudaErrors(cudaGetLastError());
}
} // namespace mdfft
