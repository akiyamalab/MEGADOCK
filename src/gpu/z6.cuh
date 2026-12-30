#pragma once
// Two register FFTs for the final real inverse. Natural-order reads replace
// bit reversal and the exchange between stages uses one block barrier.
namespace md_gpu {
// Non-uniform warp reads of a twiddle table can serialize in constant
// memory. Mirror the original bits once for the read-only data cache.
static __device__ float2 z6_lut[256];
template<int R> __global__ void init_z6() {
    if (threadIdx.x<16*R) z6_lut[threadIdx.x]=gr<R>(threadIdx.x);
}
inline void prepare_z6(int n) {
    switch(n) {
    case 128: init_z6<8><<<1,128>>>(); break;
    case 144: init_z6<9><<<1,144>>>(); break;
    case 160: init_z6<10><<<1,160>>>(); break;
    case 176: init_z6<11><<<1,176>>>(); break;
    case 192: init_z6<12><<<1,192>>>(); break;
    case 224: init_z6<14><<<1,224>>>(); break;
    case 256: init_z6<16><<<1,256>>>(); break;
    default: std::abort();
    }
    checkCudaErrors(cudaGetLastError());
}
template<int R,int Mode> __device__ __forceinline__ float2 z6_tw(int j) {
    if constexpr (Mode==1) return gr<R>(j);
    else return __ldg(&z6_lut[j]);
}
template<int R,int C,int Mode>
__global__ void z6_peak(const float2* __restrict__ in,
                        float* __restrict__ scores, int* __restrict__ indices) {
    constexpr int N=16*R, M=N/2, H=M+1;
    static_assert(C%16==0 && R>=8 && C*R%32==0 && C*R<=512 && N*N%C==0);
    // For a fixed j, every half warp scatters two rows of eight float2s.
    // Pitch 2 (mod 16) interleaves those two rows without bank conflicts.
    __shared__ float2 sm[8][C*R+2];
    const int t=threadIdx.x, start=blockIdx.x*C;
    if(t<8*C) {
        const int line=t/8, q=t%8;
        const float2* src=in+(start+line)*H;
        float2 a[R],stage[R+1];
        if constexpr(Mode==3) {
            #pragma unroll
            for(int j=0;j<R;++j) stage[j]=src[q+8*j];
            stage[R]=src[M];
        }
        #pragma unroll
        for(int h=0;h<R;++h) {
            const int k=q+8*h;
            float2 x,y,w=z6_tw<R,Mode>(k);
            if constexpr(Mode==3) {
                // (-q) mod 8 owns the reflected bin. The zero lane
                // supplies the extra endpoint from the next radix group.
                x=stage[h];
                const float2 peer=q?stage[R-1-h]:stage[R-h];
                y=make_float2(__shfl_sync(0xffffffffu,peer.x,(8-q)&7,8),
                              __shfl_sync(0xffffffffu,peer.y,(8-q)&7,8));
            } else {
                x=src[k]; y=src[M-k];
            }
            float2 f=xmul(make_float2(x.x-y.x,x.y+y.y),make_float2(w.y,w.x));
            a[h]=make_float2((x.x+y.x)+f.x,(x.y-y.y)+f.y);
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;++j) {
            float2 u=z6_tw<R,Mode>(2*q*j);
            u.y=-u.y;
            sm[q][j*C+line]=xmul(a[j],u);
        }
    }
    __syncthreads();
    // Contiguous reads in the second pass. The resulting packed outputs
    // are (2*z,2*z+1) where z=t/C + R*j.
    float2 b[8];
    #pragma unroll
    for(int j=0;j<8;++j) b[j]=sm[j][t];
    iy_fft(b);
    const int row=start+t%C;
    const int base=((row%N)*N+row/N)*N+2*(t/C);
    float best=-CUDART_INF_F;
    int id=2147483647;
    #pragma unroll
    for(int j=0;j<8;++j) {
        int i=base+2*j*R;
        if(b[j].x>best){best=b[j].x;id=i;}
        if(b[j].y>best){best=b[j].y;id=i+1;}
    }
    __shared__ float ws[16];
    __shared__ int wi[16];
    megadock_argmax_shuffle_block(best/(N*N*N),id,ws,wi,
                                 scores+blockIdx.x,indices+blockIdx.x);
}

template<int R,int C>
inline int z6_run(int mode,const float2* in,float* scores,int* indices) {
    constexpr int blocks=(R*16)*(R*16)/C;
    switch(mode) {
    case 1:z6_peak<R,C,1><<<blocks,R*C>>>(in,scores,indices);break;
    case 2:z6_peak<R,C,2><<<blocks,R*C>>>(in,scores,indices);break;
    case 3:z6_peak<R,C,3><<<blocks,R*C>>>(in,scores,indices);break;
    default:std::abort();
    }
    return blocks;
}
inline int z6_launch(int n,int mode,const float2* in,float* scores,int* indices) {
    switch(n) {
    case 128:return z6_run<8,16>(mode,in,scores,indices);
    case 144:return z6_run<9,32>(mode,in,scores,indices);
    case 160:return z6_run<10,16>(mode,in,scores,indices);
    case 176:return z6_run<11,32>(mode,in,scores,indices);
    case 192:return z6_run<12,16>(mode,in,scores,indices);
    case 224:return z6_run<14,16>(mode,in,scores,indices);
    case 256:return z6_run<16,16>(mode,in,scores,indices);
    default:std::abort();
    }
}
}
