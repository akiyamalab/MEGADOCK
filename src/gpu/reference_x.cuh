#pragma once
// Derived from the 2020 MEGADOCK GPU kernels.
// Copyright (C) 2014-2026 Institute of Science Tokyo

__device__ __constant__ int md_ymajor;
template<int N> __device__ __forceinline__ int md_src(int x,int row){
 return md_ymajor ? ((row/N)*(N/2)+x-N/4)*N+row%N : x*N*N+row;
}
__device__ __constant__ int md_z_enabled;

__device__ __forceinline__ float2 xmul(float2 a,float2 b){
 return make_float2(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);
}
// Flatten the half spectrum into tiles of eight contiguous bins.
template<int N> __device__ __forceinline__ void x_tile(int lane,int &y,int &z){
 int i=8*blockIdx.x+lane;y=i/(N/2+1);z=i%(N/2+1);
}
__global__ void full128(const float2 *__restrict__ src,float2 *__restrict__ dst,const float4 *__restrict__ packed){
 __shared__ float2 buf[128][17];
 int t=threadIdx.x, r=t&15, s=t>>4;
 int y,z;x_tile<128>(r&7,y,z);
 int row=true?(r<8?y*128+z:((-y)&127)*128+((-z)&127)):blockIdx.x*16+r;
 float2 a[8];
 #pragma unroll
 for(int i=0;i<8;i++){
   int j=((i&1)<<2)+(i&2)+(i>>2);
   a[i]=(j>=2 && j<6)?src[md_src<128>(s+16*j,row)]:make_float2(0,0);
 }
 #pragma unroll
 for(int d=1;d<=4;d*=2){
   #pragma unroll
   for(int b=0;b<4;b++){
     int p=2*(b/d)*d+b%d;
     float2 u=a[p],v=xmul(a[p+d],xroot[(b%d)*(64/d)]);
     a[p]=make_float2(u.x+v.x,u.y+v.y);a[p+d]=make_float2(u.x-v.x,u.y-v.y);
   }
 }
 #pragma unroll
 for(int j=0;j<8;j++)buf[j*16+s][r]=xmul(a[j],xroot[s*j&63]);
 // For s*j >=64, W128 has the opposite sign.
 __syncthreads();
 int rev=__brev((unsigned)r)>>28;
 #pragma unroll
 for(int j=0;j<8;j++){
   a[j]=buf[j*16+rev][s];
   if(rev*j>=64){a[j].x=-a[j].x;a[j].y=-a[j].y;}
 }
 __syncthreads();
 #pragma unroll
 for(int d=1;d<16;d*=2){
   float2 w=xroot[(r%d)*(64/d)];
   #pragma unroll
   for(int j=0;j<8;j++){
     float2 u=a[j],v=make_float2(__shfl_xor_sync(0xffffffff,u.x,d,16),__shfl_xor_sync(0xffffffff,u.y,d,16));
     float2 lo=(r&d)?v:u,hi=xmul((r&d)?u:v,w);
     a[j]=(r&d)?make_float2(lo.x-hi.x,lo.y-hi.y):make_float2(lo.x+hi.x,lo.y+hi.y);
   }
 }
 #pragma unroll
 for(int j=0;j<8;j++)buf[8*r+j][s]=a[j];
 __syncthreads();

 // IFFT128 as a length-4 DIT followed by 32-point warp FFTs.
 const int l=t&7, q=t>>3, k=__brev((unsigned)q)>>27;
 float2 b[4];
 #pragma unroll
 for(int j=0;j<4;++j){
   int x=k+32*((j>>1)+2*(j&1));
   b[j]=make_float2(0,0);
   if(z<65)b[j]=md_product(packed[(x*128+y)*65+z],buf[x][l],buf[(-x)&127][8+l]);
 }
 __syncthreads();
 #pragma unroll
 for(int d=1;d<=2;d*=2){
   #pragma unroll
   for(int j=0;j<2;j++){
     int i=(j/d)*2*d+j%d;
     float2 u=b[i],v=b[i+d];
     if(j%d)v=make_float2(-v.y,v.x);
     b[i]=make_float2(u.x+v.x,u.y+v.y); b[i+d]=make_float2(u.x-v.x,u.y-v.y);
   }
 }
 #pragma unroll
 for(int j=0;j<4;j++){
   float2 w=xroot[(k*j)&63];w.y=-w.y;
   if(k*j>=64){w.x=-w.x;w.y=-w.y;}
   buf[q+32*j][l]=xmul(b[j],w);
 }
 __syncthreads();
 int lane=t&31, line=t>>5;
 #pragma unroll
 for(int j=0;j<4;j++)b[j]=buf[lane+32*j][line];
 __syncthreads();
 #pragma unroll
 for(int d=1;d<=16;d*=2){
   float2 w=xroot[(lane%d)*(64/d)];w.y=-w.y;
   #pragma unroll
   for(int j=0;j<4;j++){
     float2 u=b[j],v=make_float2(__shfl_xor_sync(0xffffffff,u.x,d),__shfl_xor_sync(0xffffffff,u.y,d));
     float2 lo=(lane&d)?v:u,hi=xmul((lane&d)?u:v,w);
     b[j]=(lane&d)?make_float2(lo.x-hi.x,lo.y-hi.y):make_float2(lo.x+hi.x,lo.y+hi.y);
   }
 }
 #pragma unroll
 for(int j=0;j<4;j++)buf[4*lane+j][line]=b[j];
 __syncthreads();
 if(z<65){
   #pragma unroll
   for(int j=0;j<4;j++)dst[(md_z_enabled?(y*128+q+32*j):((q+32*j)*128+y))*65+z]=buf[q+32*j][l];
 }
}

template<int R> __device__ __forceinline__ float2 gr(int j);

template<> __device__ __forceinline__ float2 gr<4>(int j){return gr4[j];}

template<> __device__ __forceinline__ float2 gr<5>(int j){return gr5[j];}

template<> __device__ __forceinline__ float2 gr<6>(int j){return gr6[j];}

template<> __device__ __forceinline__ float2 gr<7>(int j){return gr7[j];}

template<int R,bool Back>
__device__ __forceinline__ void g16(float2 (&a)[R],int lane){
 #pragma unroll
 for(int d=1;d<16;d*=2){
   float2 w=gr<R>((lane%d)*(8*R/d));if(Back)w.y=-w.y;
   #pragma unroll
   for(int j=0;j<R;j++){
     float2 f=a[j],v=make_float2(__shfl_xor_sync(0xffffffff,f.x,d,16),__shfl_xor_sync(0xffffffff,f.y,d,16));
     float2 lo=(lane&d)?v:f,hi=xmul((lane&d)?f:v,w);
     a[j]=(lane&d)?make_float2(lo.x-hi.x,lo.y-hi.y):make_float2(lo.x+hi.x,lo.y+hi.y);
   }
 }
}
template<int R,bool Back>
__device__ __forceinline__ void small_dft(float2 (&a)[R],float2 (&buf)[16*R][17],int s,int col){
 #pragma unroll
 for(int j=0;j<R;j++){
    float2 sum=make_float2(0,0);
    #pragma unroll
    for(int h=0;h<R;h++){
       if(!Back && (16*(h+1)<=4*R || 16*h>=12*R))continue;
       float2 w=gr<R>(16*((j*h)%R));if(Back)w.y=-w.y;
       float2 v=xmul(a[h],w);sum.x+=v.x;sum.y+=v.y;
    }
    float2 w=gr<R>(s*j);if(Back)w.y=-w.y;
    buf[j*16+s][col]=xmul(sum,w);
 }
}
template<int R,bool Back>
__global__ void fused_rx16(const float2 *__restrict__ src,float2 *__restrict__ dst,const float4 *__restrict__ packed){
 constexpr int N=R*16,H=N/2+1;
 __shared__ float2 buf[N][17];
 int t=threadIdx.x,r=t&15,s=t>>4,l=t&7;
 int y,z;x_tile<N>(l,y,z);
 int row=r<8?y*N+z:((N-y)%N)*N+(N-z)%N;
 float2 a[R];
 #pragma unroll
 for(int h=0;h<R;h++){
    int x=s+16*h;a[h]=(x>=N/4 && x<3*N/4)?src[md_src<N>(x,row)]:make_float2(0,0);
 }
 small_dft<R,false>(a,buf,s,r);__syncthreads();
 int rev=__brev((unsigned)r)>>28;
 #pragma unroll
 for(int j=0;j<R;j++)a[j]=buf[j*16+rev][s];
 __syncthreads();g16<R,false>(a,r);
 #pragma unroll
 for(int j=0;j<R;j++)buf[R*r+j][s]=a[j];
 __syncthreads();
 if(!Back){
   if(z>=H)return;
   #pragma unroll
   for(int j=0;j<(R+1)/2;j++){
     int x=(t>>3)+32*j;
     if(x<N){int id=(x*N+y)*H+z;dst[id]=md_product(packed[id],buf[x][l],buf[(N-x)%N][l+8]);}
   }
   return;
 }
 int q=t>>3;
 if(t<128){
   #pragma unroll
   for(int h=0;h<R;h++){
      int x=q+16*h;
      a[h]=z<H?md_product(packed[(x*N+y)*H+z],buf[x][l],buf[(N-x)%N][l+8]):make_float2(0,0);
   }
 }
 __syncthreads();
 if(t<128)small_dft<R,true>(a,buf,q,l);
 __syncthreads();
 if(t<128){
   #pragma unroll
   for(int j=0;j<R;j++)a[j]=buf[j*16+rev][s];
   g16<R,true>(a,r);
 }
 __syncthreads();
 if(t<128){
   #pragma unroll
   for(int j=0;j<R;j++)buf[R*r+j][s]=a[j];
 }
 __syncthreads();
 if(z<H){
   #pragma unroll
   for(int j=0;j<(R+1)/2;j++){
     int x=(t>>3)+32*j;if(x<N)dst[(md_z_enabled?(y*N+x):(x*N+y))*H+z]=buf[x][l];
   }
 }
}
static void run_rx16(int n,const float2 *in,float2 *out,const float4 *rec){
    const int blocks=n*(n/2+1)/8;
    switch(n){
    case 80: fused_rx16<5,true><<<blocks,256>>>(in,out,rec);break;
    case 96: fused_rx16<6,true><<<blocks,256>>>(in,out,rec);break;
    case 112: fused_rx16<7,true><<<blocks,256>>>(in,out,rec);break;
    default: abort();
    }
}
template<> __device__ __forceinline__ float2 gr<9>(int j){return gr9[j];}

template<> __device__ __forceinline__ float2 gr<10>(int j){return gr10[j];}

template<> __device__ __forceinline__ float2 gr<11>(int j){return gr11[j];}

template<> __device__ __forceinline__ float2 gr<12>(int j){return gr12[j];}

template<> __device__ __forceinline__ float2 gr<14>(int j){return gr14[j];}

template<> __device__ __forceinline__ float2 gr<15>(int j){return gr15[j];}

template<> __device__ __forceinline__ float2 gr<16>(int j){return gr16[j];}

template<int R, int W, int A, bool Inv>
__device__ __forceinline__ void line_dft(float2 (&a)[R],float2 (&buf)[R*W][17],int s,int col){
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
   buf[j*W+s][col]=xmul(sum,w);
 }
}
template<int R,int W,bool Back>
__device__ __forceinline__ void lane_fft(float2 (&a)[R],int lane){
 #pragma unroll
 for(int d=1;d<W;d*=2){
   float2 w=gr<R>((lane%d)*(8*R/d));if(Back)w.y=-w.y;
   #pragma unroll
   for(int j=0;j<R;j++){
     float2 f=a[j],v=make_float2(__shfl_xor_sync(0xffffffff,f.x,d,W),__shfl_xor_sync(0xffffffff,f.y,d,W));
     float2 lo=(lane&d)?v:f,hi=xmul((lane&d)?f:v,w);
     a[j]=(lane&d)?make_float2(lo.x-hi.x,lo.y-hi.y):make_float2(lo.x+hi.x,lo.y+hi.y);
   }
 }
}
template<int R,int W,int A,bool Back>
__global__ void mixed_x(const float2 *__restrict__ src,float2 *__restrict__ dst,const float4 *__restrict__ packed){
 constexpr int N=R*W,H=N/2+1;
 __shared__ float2 buf[N][17];
 int t=threadIdx.x,r=t%W,s=t/W,l=t&7,col=t%16,batch=t/16;
 int y,z;x_tile<N>(l,y,z);
 int row=col<8?y*N+z:((N-y)%N)*N+(N-z)%N;
 float2 a[R];
 #pragma unroll
 for(int h=0;h<R;h++){
    int x=batch+W*h;a[h]=(x>=N/4 && x<3*N/4)?src[md_src<N>(x,row)]:make_float2(0,0);
 }
 line_dft<R,W,A,false>(a,buf,batch,col);__syncthreads();
 int rev=__brev((unsigned)r)>>(W==16?28:29);
 #pragma unroll
 for(int j=0;j<R;j++)a[j]=buf[j*W+rev][s];
 __syncthreads();lane_fft<R,W,false>(a,r);
 #pragma unroll
 for(int j=0;j<R;j++)buf[R*r+j][s]=a[j];
 __syncthreads();
 if(!Back){
   if(z>=H)return;
   #pragma unroll
   for(int j=0;j<(R+1)/2;j++){
     int x=(t>>3)+2*W*j;
     if(x<N){int id=(x*N+y)*H+z;dst[id]=md_product(packed[id],buf[x][l],buf[(N-x)%N][l+8]);}
   }
   return;
 }
 int q=t>>3;
 if(t<8*W){
   #pragma unroll
   for(int h=0;h<R;h++){
      int x=q+W*h;
      a[h]=z<H?md_product(packed[(x*N+y)*H+z],buf[x][l],buf[(N-x)%N][l+8]):make_float2(0,0);
   }
 }
 __syncthreads();
 if(t<8*W)line_dft<R,W,A,true>(a,buf,q,l);
 __syncthreads();
 if(t<8*W){
   #pragma unroll
   for(int j=0;j<R;j++)a[j]=buf[j*W+rev][s];
   lane_fft<R,W,true>(a,r);
 }
 __syncthreads();
 if(t<8*W){
   #pragma unroll
   for(int j=0;j<R;j++)buf[R*r+j][s]=a[j];
 }
 __syncthreads();
 if(z<H){
   #pragma unroll
   for(int j=0;j<(R+1)/2;j++){
     int x=(t>>3)+2*W*j;if(x<N)dst[(md_z_enabled?(y*N+x):(x*N+y))*H+z]=buf[x][l];
   }
 }
}

static void run_mixed(int n,const float2 *in,float2 *out,const float4 *rec){
    const int blocks=n*(n/2+1)/8;
    switch(n){
    case 120: mixed_x<15,8,3,true><<<blocks,128>>>(in,out,rec);break;
    case 144: mixed_x<9,16,3,true><<<blocks,256>>>(in,out,rec);break;
    case 160: mixed_x<10,16,2,true><<<blocks,256>>>(in,out,rec);break;
    case 176: mixed_x<11,16,1,true><<<blocks,256>>>(in,out,rec);break;
    case 192: mixed_x<12,16,3,true><<<blocks,256>>>(in,out,rec);break;
    case 224: mixed_x<14,16,2,true><<<blocks,256>>>(in,out,rec);break;
    case 256: mixed_x<16,16,4,true><<<blocks,256>>>(in,out,rec);break;
    default: abort();
    }
}
template<> __device__ __forceinline__ float2 gr<8>(int j){return gr<16>(j*2); }
