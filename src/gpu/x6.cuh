#pragma once
// Interleave positive and reflected bins. Each warp consumes 16 packed float4
// coefficients per frequency as 32 consecutive complex values. The mirror
// lanes now contribute their own product before reduction by an XOR shuffle.
namespace md_gpu {
// The 10-point and 12-point inverse transforms can use a leading radix-2
// DIF stage. Adjacent threads take the even and odd frequencies respectively.
__device__ __forceinline__ void x6_three(float2& u, float2& v, float2& w) {
    const float2 p=iy_add(v,w), s=iy_sub(v,w);
    const float2 f=iy_madd(u,p,-0.5f);
    const float2 g=iy_i(iy_madd(make_float2(0,0),s,0.8660254037844386f));
    u=iy_add(u,p); v=iy_add(f,g); w=iy_sub(f,g);
}
__device__ __forceinline__ void x6_six(float2 (&a)[6]) {
    x6_three(a[0],a[2],a[4]);
    x6_three(a[1],a[3],a[5]);
    const float2 v=xmul(a[3],make_float2(0.5f,0.8660254037844386f));
    const float2 w=xmul(a[5],make_float2(-0.5f,0.8660254037844386f));
    const float2 u=a[0], t=a[1], s=a[2], r=a[4];
    a[0]=iy_add(u,t); a[3]=iy_sub(u,t);
    a[1]=iy_add(s,v); a[4]=iy_sub(s,v);
    a[2]=iy_add(r,w); a[5]=iy_sub(r,w);
}
template<int R, int L, int C, bool Split=false>
__global__ void x6_transform(const float2* __restrict__ src,
                             const float4* __restrict__ rec,
                             float2* __restrict__ dst) {
    constexpr int N=R*L, H=N/2+1, T=2*C;
    static_assert(R>=L && R%4==0 && N*H%C==0 && (C==8 || C==16));
    static_assert(N*T*sizeof(float2)<=49152);
    __shared__ float2 sm[N][T];
    const int t=threadIdx.x, q=t/T, col=t%T;
    const int i=blockIdx.x*C+col/2, y=i/H, z=i%H;
    const bool mirror=(col&1)!=0;
    const int yz=mirror?((N-y)%N)*N+(N-z)%N:y*N+z;
    if(q<L) {
        float2 a[R];
        // L divides the quarter length. All central loads are unconditional.
        #pragma unroll
        for(int h=0;h<R;++h) {
            float2 v=make_float2(0,0);
            if(h>=R/4 && h<3*R/4) {
                v=src[(q+L*h)*N*N+yz];
                if(!mirror) v.y=-v.y;
            }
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
    const float2* coef=reinterpret_cast<const float2*>(rec);
    // The direct forward transform is conjugated. For a pair of bins,
    // conj(r * b_direct + conj(r_mirror) * b_mirror) / 2 == md_product.
    #pragma unroll
    for(int j=0;j<L;++j) {
        float2 r=coef[(q+R*j)*(N*H*2)+blockIdx.x*T+col];
        if(mirror) r.y=-r.y;
        const float2 v=xmul(r,b[j]);
        const float x=__shfl_xor_sync(0xffffffffu,v.x,1);
        const float y2=__shfl_xor_sync(0xffffffffu,v.y,1);
        b[j]=make_float2(0.5f*(v.x+x),-0.5f*(v.y+y2));
    }
    // Reuse only each thread's own column before the second barrier.
    if constexpr(Split) {
        static_assert(L==10 || L==12 || L==16);
        constexpr int P=L/2;
        float2 c[P];
        const float sign=mirror?-1.0f:1.0f;
        #pragma unroll
        for(int j=0;j<P;++j) {
            const float2 u=iy_madd(b[j],b[j+P],sign);
            c[j]=mirror && j!=0 ? xmul(u,mdfft::roots[j*R]) : u;
        }
        if constexpr(P==6) x6_six(c);
        else iy_fft(c);
        #pragma unroll
        for(int j=0;j<P;++j)
            sm[q*L+j][col]=xmul(c[j],mdfft::roots[q*(2*j+(col&1))]);
        __syncthreads();
        if(q<P) {
            float2 a[R];
            #pragma unroll
            for(int j=0;j<R;++j) a[j]=sm[j*L+q][col];
            iy_fft(a);
            const int h=2*q+(col&1);
            #pragma unroll
            for(int j=0;j<R;++j) dst[(y*N+h+j*L)*H+z]=a[j];
        }
    } else {
        if(!mirror) {
            iy_fft(b);
            #pragma unroll
            for(int j=0;j<L;++j) sm[q*L+j][col]=xmul(b[j],mdfft::roots[q*j]);
        }
        __syncthreads();
        if(t<C*L) {
            const int h=t/C, lane=t%C, p=blockIdx.x*C+lane;
            float2 a[R];
            #pragma unroll
            for(int j=0;j<R;++j) a[j]=sm[j*L+h][2*lane];
            iy_fft(a);
            const int offset=(p/H)*N*H+p%H;
            #pragma unroll
            for(int j=0;j<R;++j) dst[offset+(h+j*L)*H]=a[j];
        }
    }
}
template<int R,int L,bool Split=false>
inline void x6_launch(const float2* src,const float4* rec,float2* dst) {
    constexpr int N=R*L, H=N/2+1, C=N>192?8:16;
    x6_transform<R,L,C,Split><<<N*H/C,2*C*R>>>(src,rec,dst);
}
} // namespace md_gpu
