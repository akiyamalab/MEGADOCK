#pragma once
// Derived from the 2020 MEGADOCK GPU kernels.
// Copyright (C) 2014-2026 Institute of Science Tokyo

// Each block processes 16 adjacent lines in the transposed Y buffer.
template<int R,int L,int A> __global__ void md_forward_y(const float2 *__restrict__ src,float2 *__restrict__ dst){
 constexpr int N=R*L, stride=N*N/2;
 __shared__ float2 buf[N][17];
 int t=threadIdx.x,col=t%16,q=t/16,lane=t%L,s=t/L;
 int pos=blockIdx.x*16+col;
 float2 a[R];
 #pragma unroll
 for(int h=0;h<R;h++)a[h]=(q+L*h>=N/4 && q+L*h<3*N/4)?src[(q+L*h)*stride+pos]:make_float2(0,0);
 line_dft<R,L,A,false>(a,buf,q,col);__syncthreads();
 int rev=__brev((unsigned)lane)>>(L==16?28:29);
 #pragma unroll
 for(int j=0;j<R;j++)a[j]=buf[j*L+rev][s];
 lane_fft<R,L,false>(a,lane);__syncthreads();
 #pragma unroll
 for(int j=0;j<R;j++)buf[lane*R+j][s]=a[j];
 __syncthreads();
 if(pos<stride){
 #pragma unroll
 for(int j=0;j<R;j++)dst[(pos/N)*N*N+(q+L*j)*N+pos%N]=buf[q+L*j][col];
 }
}
static void md_forward_launch(int n,const float2 *src,float2 *dst){
 int blocks=(n*n/2+15)/16;
 switch(n){
 case 80:md_forward_y<5,16,1><<<blocks,256>>>(src,dst);return;
 case 96:md_forward_y<6,16,2><<<blocks,256>>>(src,dst);return;
 case 112:md_forward_y<7,16,1><<<blocks,256>>>(src,dst);return;
 case 120:md_forward_y<15,8,3><<<blocks,128>>>(src,dst);return;
 case 128:md_forward_y<8,16,2><<<blocks,256>>>(src,dst);return;
 case 144:md_forward_y<9,16,3><<<blocks,256>>>(src,dst);return;
 case 160:md_forward_y<10,16,2><<<blocks,256>>>(src,dst);return;
 case 192:md_forward_y<12,16,3><<<blocks,256>>>(src,dst);return;
    case 176:md_forward_y<11,16,1><<<blocks,256>>>(src,dst);return;
    case 224:md_forward_y<14,16,2><<<blocks,256>>>(src,dst);return;
    case 256:md_forward_y<16,16,4><<<blocks,256>>>(src,dst);return;
 default:abort();
 }
}

template<int R, int W, int A, bool Inv>
__device__ __forceinline__ void zradix(float2 (&a)[R],int s){
 static_assert(R%A==0 && (W==8 || W==16),"radix");
 constexpr int B=R/A;
 float2 tmp[R];
 // h = h0 + B*h1, j = j0 + A*j1. The second pass includes the cross term.
 #pragma unroll
 for(int j0=0;j0<A;j0++){
   #pragma unroll
   for(int h0=0;h0<B;h0++){
     float2 sum=make_float2(0,0);
     #pragma unroll
     for(int h1=0;h1<A;h1++){
       int h=h0+B*h1;
       if(!Inv && (4*(h+1)<=R || 4*h>=3*R))continue;
       float2 w=gr<R>(16*B*((j0*h1)%A));if(Inv)w.y=-w.y;
       float2 v=A==1?a[h]:xmul(a[h],w);sum.x+=v.x;sum.y+=v.y;
     }
     tmp[j0*B+h0]=sum;
   }
 }
 #pragma unroll
 for(int j=0;j<R;j++){
   float2 sum=make_float2(0,0);
   #pragma unroll
   for(int h=0;h<B;h++){
     if(A==1 && !Inv && (4*(h+1)<=R || 4*h>=3*R))continue;
     float2 w=gr<R>(16*((j*h)%R));if(Inv)w.y=-w.y;
     float2 v=xmul(tmp[(j%A)*B+h],w);sum.x+=v.x;sum.y+=v.y;
   }
   float2 w=gr<R>((16/W)*s*j);if(Inv)w.y=-w.y;
   a[j]=xmul(sum,w);
 }
}

// Sixteen transforms per block. The bit reversal is folded into the load.
template<int R,int L,int A,bool Fuse> __global__ void fwdz(const float2 *input,float2 *dest,int g,float *grd,float *gi,float2 *full,bool reset){
 constexpr int N=R*L,M=N/2;
 int lane=threadIdx.x%L,group=threadIdx.x/L;
 int row=blockIdx.x*16+group, x=row%M+N/4, y=row/M+N/4;
 int pad=(N-g)/2, rev=__brev((unsigned)lane)>>(L==16?28:29);
 float2 a[R];
 #pragma unroll
 for(int h=0;h<R;h++){
  int z=L*h+rev; float2 v=make_float2(0,0);
  if(z>=N/4 && z<3*N/4){
   if(Fuse){
    if((unsigned)(x-pad)<(unsigned)g && (unsigned)(y-pad)<(unsigned)g && (unsigned)(z-pad)<(unsigned)g){
     int j=((x-pad)*g+y-pad)*g+z-pad;
     v=make_float2(grd[j]==1.0f?1.0f:0.0f,gi[j]);
     if(full) full[(x*N+y)*N+z]=v;
     if(reset){grd[j]=0;gi[j]=0;}
    }
   }else v=input[row*N+z];
  }
  a[h]=v;
 }
 zradix<R,L,A,false>(a,rev);lane_fft<R,L,false>(a,lane);
 __shared__ float2 strip[N][17];
 #pragma unroll
 for(int j=0;j<R;j++)strip[lane*R+j][group]=a[j];
 __syncwarp();
 #pragma unroll
 for(int j=0;j<R;j++)dest[row*N+L*j+lane]=strip[L*j+lane][group];
}
template<bool Fuse> static void run_zf(int n,const float2* input,float2 *dest,int g,float *grd,float *gi,float2 *full,bool reset){
 int blocks=n*n/64;
 switch(n){
 case 80:fwdz<5,16,1,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 case 96:fwdz<6,16,2,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 case 112:fwdz<7,16,1,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 case 120:fwdz<15,8,3,Fuse><<<blocks,128>>>(input,dest,g,grd,gi,full,reset);return;
 case 128:fwdz<8,16,2,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 case 144:fwdz<9,16,3,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 case 160:fwdz<10,16,2,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 case 192:fwdz<12,16,3,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
    case 176:fwdz<11,16,1,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
    case 224:fwdz<14,16,2,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
    case 256:fwdz<16,16,4,Fuse><<<blocks,256>>>(input,dest,g,grd,gi,full,reset);return;
 default:abort();
 }
}










// The first radix runs along h at y=q+L*h. The second runs along q.
template<int N> __device__ __forceinline__ float2 iy_root(int i);
template<> __device__ __forceinline__ float2 iy_root<80>(int i){return iy_tw80[i];}
template<> __device__ __forceinline__ float2 iy_root<96>(int i){return iy_tw96[i];}
template<> __device__ __forceinline__ float2 iy_root<112>(int i){return iy_tw112[i];}
template<> __device__ __forceinline__ float2 iy_root<120>(int i){return iy_tw120[i];}
template<> __device__ __forceinline__ float2 iy_root<128>(int i){return iy_tw128[i];}
template<> __device__ __forceinline__ float2 iy_root<144>(int i){return iy_tw144[i];}
template<> __device__ __forceinline__ float2 iy_root<160>(int i){return iy_tw160[i];}
template<> __device__ __forceinline__ float2 iy_root<192>(int i){return iy_tw192[i];}
template<> __device__ __forceinline__ float2 iy_root<176>(int i){float2 z=gr<11>((i/16)*(i%16));z.y=-z.y;return z;}
template<> __device__ __forceinline__ float2 iy_root<224>(int i){float2 z=gr<14>((i/16)*(i%16));z.y=-z.y;return z;}
template<> __device__ __forceinline__ float2 iy_root<256>(int i){float2 z=gr<16>((i/16)*(i%16));z.y=-z.y;return z;}
template<int R,int L,int C> __global__ void iy_stage(const float2* __restrict__ src,float2* __restrict__ dst){
 constexpr int N=R*L,S=N*(N/2+1);
 __shared__ float2 buf[N][C];
 int q=threadIdx.x/C,c=threadIdx.x%C,p=blockIdx.x*C+c;
 if(q<L){
  float2 a[R];
  #pragma unroll
  for(int h=0;h<R;h++)a[h]=p<S?src[(q+L*h)*S+p]:make_float2(0,0);
  iy_fft(a);
  #pragma unroll
  for(int j=0;j<R;j++)buf[j*L+q][c]=xmul(a[j],iy_root<N>(q*R+j));
 }
 __syncthreads();
 if(p<S){
  float2 b[L];
  #pragma unroll
  for(int h=0;h<L;h++)b[h]=buf[q*L+h][c];
  iy_fft(b);
  #pragma unroll
  for(int j=0;j<L;j++)dst[(q+R*j)*S+p]=b[j];
 }
}
template<int C> static void iy_dispatch(int n,const float2* a,float2* b){int blocks=(n*(n/2+1)+C-1)/C;switch(n){
case 80:iy_stage<10,8,C><<<blocks,10*C>>>(a,b);return;
case 96:iy_stage<12,8,C><<<blocks,12*C>>>(a,b);return;
case 112:iy_stage<14,8,C><<<blocks,14*C>>>(a,b);return;
case 120:iy_stage<12,10,C><<<blocks,12*C>>>(a,b);return;
case 128:iy_stage<16,8,C><<<blocks,16*C>>>(a,b);return;
case 144:iy_stage<12,12,C><<<blocks,12*C>>>(a,b);return;
case 160:iy_stage<16,10,C><<<blocks,16*C>>>(a,b);return;
case 192:iy_stage<16,12,C><<<blocks,16*C>>>(a,b);return;
default:abort();}}
