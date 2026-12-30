#pragma once
// Pair positive and negative YZ frequencies. The second column computes
// F(-kx,-ky,-kz), so both results have the same register index.
namespace mdfft {
template<int R,int L> __global__ void wide_x(const float2 *src,const float4 *rec,float2 *dst){
    constexpr int N=R*L,H=N/2+1,C=4;
    __shared__ float2 sm[N][2*C];
    int t=threadIdx.x,q=t/(2*C),col=t%(2*C),c=col%C;
    int i=blockIdx.x*C+c,y=i/H,z=i%H;
    bool mirror=col>=C;
    int yz=mirror?((N-y)%N)*N+(N-z)%N:y*N+z;
    if(q<L){
        float2 a[R];
        #pragma unroll
        for(int h=0;h<R;h++){
            int x=q+L*h;
            float2 v=(x>=N/4 && x<3*N/4)?src[x*N*N+yz]:make_float2(0,0);
            if(!mirror)v.y=-v.y;
            a[h]=v;
        }
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;j++)sm[j*L+q][col]=xmul(a[j],roots[q*j]);
    }
    __syncthreads();
    float2 b[L];
    #pragma unroll
    for(int k=0;k<L;k++)b[k]=sm[q*L+k][col];
    iy_fft(b);
    // Every group of 8 lanes contains four complete mirror pairs.
    // A final partial warp uses exactly its active low lanes.
    constexpr int nt=2*C*R;
    const unsigned mask=t/32<nt/32?0xffffffffu:(1u<<(nt%32))-1u;
    #pragma unroll
    for(int k=0;k<L;k++){
        float2 m=make_float2(__shfl_xor_sync(mask,b[k].x,C,2*C),
                             __shfl_xor_sync(mask,b[k].y,C,2*C));
        if(!mirror){
            int x=q+R*k;
            float2 v=b[k];v.y=-v.y;
            b[k]=md_product(rec[x*N*H+i],v,m);
        }
    }
    // The next pass only overwrites slots read by this same thread.
    if(!mirror){
        iy_fft(b);
        #pragma unroll
        for(int k=0;k<L;k++)sm[q*L+k][c]=xmul(b[k],roots[q*k]);
    }
    __syncthreads();
    if(t<C*L){
        int h=t/C;float2 a[R];
        #pragma unroll
        for(int j=0;j<R;j++)a[j]=sm[j*L+h][c];
        iy_fft(a);
        #pragma unroll
        for(int j=0;j<R;j++)dst[(h+j*L)*N*H+i]=a[j];
    }
}
template<int R,int L> inline void wide_step(int stage,float2* input,float2* output,float2* half,const float4* rec,float* scores=nullptr,int* indices=nullptr){
    constexpr int N=R*L,H=N/2+1,C=N>320?8:16,B=N*N/C,T=R*C;
    static_assert(N%16==0,"tile alignment");
    if(stage==0){
        constexpr int off=N*N*(N/4);
        static_assert(N%(2*C)==0);
        tile<R,L,true,false,true><<<dim3(N/(2*C),N/2),T>>>(1,N*N/2,input+off,output+off,false,false);
        tile<R,L,false,false,true><<<B/2,T>>>(N,N*N/2,output+off,output+off,false,false);
    }else if(stage==1){
        wide_x<R,L><<<N*H/4,R*8>>>(output,rec,half);
    }else{
        tile<R,L,false><<<N*H/C,T>>>(H,N*H,half,half,true,false);
        if(scores) {
            // Round the last warp up for R=22 and 30. Inactive lanes take
            // part in the reduction with a negative-infinity sentinel.
            constexpr int TP=((T+31)/32)*32;
            tile<R,L,true,true><<<B,TP>>>(1,N*N,half,output,true,true,scores,indices);
        } else tile<R,L,true><<<B,T>>>(1,N*N,half,output,true,true);
    }
    checkCudaErrors(cudaGetLastError());
}
inline void wide_dispatch(int stage,int n,float2* input,float2* output,float2* half,const float4* rec,float* scores=nullptr,int* indices=nullptr){
    switch(n){
    case 288:wide_step<18,16>(stage,input,output,half,rec,scores,indices);return;
    case 320:wide_step<20,16>(stage,input,output,half,rec,scores,indices);return;
    case 352:wide_step<22,16>(stage,input,output,half,rec,scores,indices);return;
    case 384:wide_step<24,16>(stage,input,output,half,rec,scores,indices);return;
    case 400:wide_step<20,20>(stage,input,output,half,rec,scores,indices);return;
    case 448:wide_step<28,16>(stage,input,output,half,rec,scores,indices);return;
    case 480:wide_step<30,16>(stage,input,output,half,rec,scores,indices);return;
    case 512:wide_step<32,16>(stage,input,output,half,rec,scores,indices);return;
    default:abort();
    }
}
}
