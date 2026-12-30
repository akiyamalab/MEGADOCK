#pragma once
// Each lane pair handles a frequency and its mirror. A single warp exchange
// replaces the round trip through shared memory between the two X transforms.
namespace md_gpu {
template<int R, int L, int C>
__global__ void paired_transform(const float2* __restrict__ src,
                                 const float4* __restrict__ rec,
                                 float2* __restrict__ dst) {
    constexpr int N=R*L, H=N/2+1, T=2*C;
    static_assert(R>=L && N*H%C==0 && (C==8 || C==16));
    __shared__ float2 sm[N][T];
    const int tid=threadIdx.x, q=tid/T, col=tid%T, lane=col%C;
    const int i=blockIdx.x*C+lane, y=i/H, z=i%H;
    const bool mirror=col>=C;
    const int yz=mirror?((N-y)%N)*N+(N-z)%N:y*N+z;
    if(q<L) {
        float2 a[R];
        #pragma unroll
        for(int h=0;h<R;++h) {
            const int x=q+L*h;
            float2 v=(x>=N/4 && x<3*N/4)?src[x*N*N+yz]:make_float2(0,0);
            if(!mirror) v.y=-v.y;
            a[h]=v;
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;++j) sm[j*L+q][col]=xmul(a[j],mdfft::roots[q*j]);
    }
    __syncthreads();
    float2 b[L];
    #pragma unroll
    for(int j=0;j<L;++j) b[j]=sm[q*L+j][col];
    iy_fft(b);
    // Each thread overwrites only its own slots. The xor partner never reads
    // these slots after the first barrier. Both half-warps enter each shuffle.
    #pragma unroll
    for(int j=0;j<L;++j) {
        float2 pair=make_float2(__shfl_xor_sync(0xffffffffu,b[j].x,C),
                                __shfl_xor_sync(0xffffffffu,b[j].y,C));
        if(!mirror) {
            const int x=q+R*j;
            b[j].y=-b[j].y;
            b[j]=md_product(rec[x*N*H+i],b[j],pair);
        }
    }
    if(!mirror) {
        iy_fft(b);
        #pragma unroll
        for(int j=0;j<L;++j) sm[q*L+j][lane]=xmul(b[j],mdfft::roots[q*j]);
    }
    __syncthreads();
    // Reassign the first C*L threads to restore contiguous Z lanes.
    if(tid<C*L) {
        const int h=tid/C;
        float2 a[R];
        #pragma unroll
        for(int j=0;j<R;++j) a[j]=sm[j*L+h][lane];
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;++j) dst[(y*N+h+j*L)*H+z]=a[j];
    }
}

// The forward Y transform reads the central half of the grid. Its first
// radix works along Y, and its second radix emits X-major frequency planes.
template<int R,int L,int C>
__global__ void pruned_y(const float2* __restrict__ src,float2* __restrict__ dst) {
    constexpr int N=R*L, S=N*N/2;
    static_assert(S%C==0 && R>=L);
    __shared__ float2 sm[N][C];
    const int q=threadIdx.x/C,c=threadIdx.x%C,p=blockIdx.x*C+c;
    if(q<L) {
        float2 a[R];
        #pragma unroll
        for(int j=0;j<R;++j) {
            int k=q+L*j;
            float2 v=(k>=N/4 && k<3*N/4)?src[k*S+p]:make_float2(0,0);
            a[j]=make_float2(v.x,-v.y);
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;++j) sm[j*L+q][c]=xmul(a[j],mdfft::roots[q*j]);
    }
    __syncthreads();
    float2 b[L];
    #pragma unroll
    for(int j=0;j<L;++j) b[j]=sm[q*L+j][c];
    iy_fft(b);
    #pragma unroll
    for(int j=0;j<L;++j) dst[(p/N)*N*N+(q+j*R)*N+p%N]=make_float2(b[j].x,-b[j].y);
}

template<int R,int L>
inline void paired_launch(bool compact,const float2* src,const float4* rec,float2* dst) {
    constexpr int N=R*L,H=N/2+1;
    // Keep the static shared-memory footprint at or below 48 KiB.
    if constexpr (N<=192) {
        if (!compact) {
            paired_transform<R,L,16><<<N*H/16,R*32>>>(src,rec,dst);
            return;
        }
    }
    paired_transform<R,L,8><<<N*H/8,R*16>>>(src,rec,dst);
}
}

namespace md_gpu {
// The real-space packing follows fwdz<Fuse=true>. Both complex FFT stages
// use register butterflies and exchange their results in padded shared memory.
// row indexes [Y][X], restricted to the central half of both dimensions.
template<int R,int L,int C>
__global__ void register_z(float2* __restrict__ dst,int g,float* __restrict__ real,
                          float* __restrict__ imag,float2* __restrict__ full,bool reset) {
    constexpr int N=R*L, M=N/2;
    static_assert(R>=L && M*M%C==0 && C*R*(L+1)*sizeof(float2)<=49152);
    __shared__ float2 sm[C*R][L+1];
    const int t=threadIdx.x;
    if(t<C*L) {
        const int line=t/L,q=t%L,row=blockIdx.x*C+line;
        const int x=row%M+N/4,y=row/M+N/4,pad=(N-g)/2;
        const bool active=(unsigned)(x-pad)<(unsigned)g && (unsigned)(y-pad)<(unsigned)g;
        float2 a[R];
        #pragma unroll
        for(int h=0;h<R;++h) {
            const int z=q+L*h;
            float2 v=make_float2(0,0);
            if(z>=N/4 && z<3*N/4 && active && (unsigned)(z-pad)<(unsigned)g) {
                const int j=((x-pad)*g+y-pad)*g+z-pad;
                v=make_float2(real[j]==1.0f?1.0f:0.0f,imag[j]);
                if(full) full[(x*N+y)*N+z]=v;
                if(reset) {real[j]=0;imag[j]=0;}
            }
            a[h]=make_float2(v.x,-v.y);
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;++j) sm[line*R+j][q]=xmul(a[j],mdfft::roots[q*j]);
    }
    __syncthreads();
    const int line=t/R,q=t%R,row=blockIdx.x*C+line;
    float2 b[L];
    #pragma unroll
    for(int j=0;j<L;++j) b[j]=sm[line*R+q][j];
    iy_fft(b);
    #pragma unroll
    for(int j=0;j<L;++j) dst[row*N+q+R*j]=make_float2(b[j].x,-b[j].y);
}
template<int R,int L>
inline void register_z_launch(float2 *dst,int g,float *real,float *imag,float2 *full,bool reset) {
    constexpr int N=R*L,C=N>=224?8:16;
    register_z<R,L,C><<<N*N/(4*C),C*R>>>(dst,g,real,imag,full,reset);
}
inline void register_z_dispatch(int n,float2 *dst,int g,float *real,float *imag,float2 *full,bool reset) {
    switch(n) {
    case 128:register_z_launch<16,8>(dst,g,real,imag,full,reset);return;
    case 144:register_z_launch<12,12>(dst,g,real,imag,full,reset);return;
    case 160:register_z_launch<16,10>(dst,g,real,imag,full,reset);return;
    case 176:register_z_launch<16,11>(dst,g,real,imag,full,reset);return;
    case 192:register_z_launch<16,12>(dst,g,real,imag,full,reset);return;
    case 224:register_z_launch<16,14>(dst,g,real,imag,full,reset);return;
    case 256:register_z_launch<16,16>(dst,g,real,imag,full,reset);return;
    default:std::abort();
    }
}
}
