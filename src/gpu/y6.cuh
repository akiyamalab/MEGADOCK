#pragma once
// Y transforms for centrally padded forward data and the packed inverse.
// Both variants keep the original register butterflies and twiddle tables.
namespace md_gpu {
template<int R,int L,bool Forward>
__device__ __forceinline__ float2 y6_twiddle(int q,int j) {
    if constexpr(Forward) return mdfft::roots[q*j];
    else return iy_root<R*L>(q*R+j);
}

// A 16-column tile normally takes 18 or 20 KiB. Recycle the storage for the
// second half of the first FFT, raising the potential number of resident CTAs.
template<int R,int L,bool Forward>
__global__ void y6_split(const float2* __restrict__ src,float2* __restrict__ dst) {
    constexpr int N=R*L,C=16,S=N*(N/2+!Forward);
    static_assert(S%C==0 && N%C==0 && R>=L && R%4==0);
    __shared__ float2 tile[N/2][C];
    int q=threadIdx.x/C,c=threadIdx.x%C,p=blockIdx.x*C+c;
    float2 a[R],b[L];
    if(q<L) {
        #pragma unroll
        for(int j=0;j<R;++j) {
            float2 v=make_float2(0,0);
            if(!Forward || (j>=R/4 && j<3*R/4)) v=src[(q+L*j)*S+p];
            if(Forward) v.y=-v.y;
            a[j]=v;
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R/2;++j) tile[j*L+q][c]=xmul(a[j],y6_twiddle<R,L,Forward>(q,j));
    }
    __syncthreads();
    if(q<R/2) {
        #pragma unroll
        for(int h=0;h<L;++h) b[h]=tile[q*L+h][c];
    }
    __syncthreads();
    if(q<L) {
        #pragma unroll
        for(int j=0;j<R/2;++j) tile[j*L+q][c]=xmul(a[j+R/2],y6_twiddle<R,L,Forward>(q,j+R/2));
    }
    __syncthreads();
    if(q>=R/2) {
        #pragma unroll
        for(int h=0;h<L;++h) b[h]=tile[(q-R/2)*L+h][c];
    }
    iy_fft(b);
    const int base=Forward?(p/N)*N*N+p%N:p;
    #pragma unroll
    for(int j=0;j<L;++j) {
        if(Forward) b[j].y=-b[j].y;
        dst[base+(q+j*R)*(Forward?N:S)]=b[j];
    }
}

// Aligned pairs of adjacent columns share twiddles, indices and memory ops.
template<int R,int L,bool Forward>
__global__ void y6_vec(const float4* __restrict__ src,float4* __restrict__ dst) {
    constexpr int N=R*L,C=8,S=N*(N/2+!Forward)/2;
    static_assert(S%C==0 && N%(2*C)==0 && R>=L && R%4==0);
    __shared__ float4 tile[N][C];
    int q=threadIdx.x/C,c=threadIdx.x%C,p=blockIdx.x*C+c;
    if(q<L) {
        float2 a[R],b[R];
        #pragma unroll
        for(int j=0;j<R;++j) {
            float4 v=make_float4(0,0,0,0);
            if(!Forward || (j>=R/4 && j<3*R/4)) v=src[(q+L*j)*S+p];
            a[j]=make_float2(v.x,Forward?-v.y:v.y);
            b[j]=make_float2(v.z,Forward?-v.w:v.w);
        }
        iy_fft(a);
        iy_fft(b);
        #pragma unroll
        for(int j=0;j<R;++j) {
            float2 w=y6_twiddle<R,L,Forward>(q,j);
            float2 u=xmul(a[j],w),v=xmul(b[j],w);
            tile[j*L+q][c]=make_float4(u.x,u.y,v.x,v.y);
        }
    }
    __syncthreads();
    float2 a[L],b[L];
    #pragma unroll
    for(int h=0;h<L;++h) {
        float4 v=tile[q*L+h][c];
        a[h]=make_float2(v.x,v.y);
        b[h]=make_float2(v.z,v.w);
    }
    iy_fft(a);
    iy_fft(b);
    const int base=Forward?(p/(N/2))*(N*N/2)+p%(N/2):p;
    #pragma unroll
    for(int j=0;j<L;++j) {
        dst[base+(q+j*R)*(Forward?N/2:S)]=make_float4(a[j].x,Forward?-a[j].y:a[j].y,
                                                      b[j].x,Forward?-b[j].y:b[j].y);
    }
}

template<int R,int L,bool Forward>
inline void y6_launch_tile(int mode,const float2* src,float2* dst) {
    constexpr int N=R*L,blocks=N*(N/2+!Forward)/16;
    if(mode==1) y6_split<R,L,Forward><<<blocks,R*16>>>(src,dst);
    else if(mode==2) y6_vec<R,L,Forward><<<blocks,R*8>>>(
            reinterpret_cast<const float4*>(src),reinterpret_cast<float4*>(dst));
    else std::abort();
}

template<bool Forward>
inline void launch_y6(int n,int mode,const float2* src,float2* dst) {
    if(n==144) y6_launch_tile<12,12,Forward>(mode,src,dst);
    else if(n==160) y6_launch_tile<16,10,Forward>(mode,src,dst);
    else std::abort();
}
}
