#pragma once
// Derived from the 2020 MEGADOCK GPU kernels.
// Copyright (C) 2014-2026 Institute of Science Tokyo

// Packed real inverse: form twice the complex spectrum of even + i*odd.
template<int R,int L,bool Fast=false> __global__ void zmax(const float2* __restrict__ in,float* scores,int* indices){
 constexpr int M=R*L,N=2*M,H=M+1;
 int row=(blockIdx.x*blockDim.x+threadIdx.x)/L, lane=threadIdx.x%L;
 int base=((row%N)*N+row/N)*N;
 int rev=__brev((unsigned)lane)>>(L==8?29:30);
 float2 a[R],b[R];
 #pragma unroll
 for(int h=0;h<R;h++){
  int k=rev+L*h;float2 x=in[row*H+k],y=in[row*H+M-k];
  float2 w=gr<R>((8/L)*k);
  float2 f=xmul(make_float2(x.x-y.x,x.y+y.y),make_float2(w.y,w.x));
  a[h]=make_float2((x.x+y.x)+f.x,(x.y-y.y)+f.y);
 }
 if constexpr(Fast) {
    iy_fft(a);
    #pragma unroll
    for(int j=0;j<R;j++) {
        float2 u=gr<R>((16/L)*rev*j);
        u.y=-u.y;
        b[j]=xmul(a[j],u);
    }
 } else {
 #pragma unroll
 for(int j=0;j<R;j++){
  float2 t=make_float2(0,0);
  #pragma unroll
  for(int h=0;h<R;h++){
   float2 w=gr<R>(16*((h*j)%R));w.y=-w.y;
   float2 q=xmul(a[h],w);t.x+=q.x;t.y+=q.y;
  }
  float2 u=gr<R>((16/L)*rev*j);u.y=-u.y;b[j]=xmul(t,u);
 }
 }
 lane_fft<R,L,true>(b,lane);
 float best=-CUDART_INF_F;int id=2147483647;
 #pragma unroll
 for(int j=0;j<R;j++){
  int i=base+2*(lane*R+j);
  if(b[j].x>best){best=b[j].x;id=i;}
  if(b[j].y>best){best=b[j].y;id=i+1;}
 }
 __shared__ float ws[16];__shared__ int wi[16];
 megadock_argmax_shuffle_block(best/(N*N*N),id,ws,wi,scores+blockIdx.x,indices+blockIdx.x);
}
static int zlaunch(int n,const float2* in,float* scores,int* indices,bool fast){
 if(fast && n==80){zmax<5,8,true><<<400,128>>>(in,scores,indices);return 400;}
 if(fast && n==128){zmax<8,8,true><<<1024,128>>>(in,scores,indices);return 1024;}
 if(fast && n==144){zmax<9,8,true><<<1296,128>>>(in,scores,indices);return 1296;}
 if(fast && n==160){zmax<10,8,true><<<1600,128>>>(in,scores,indices);return 1600;}
 if(fast && n==176){zmax<11,8,true><<<1936,128>>>(in,scores,indices);return 1936;}
 if(fast && n==192){zmax<12,8,true><<<2304,128>>>(in,scores,indices);return 2304;}
 if(fast && n==224){zmax<14,8,true><<<3136,128>>>(in,scores,indices);return 3136;}
 if(fast && n==256){zmax<16,8,true><<<4096,128>>>(in,scores,indices);return 4096;}
 switch(n){
 case 80:zmax<5,8><<<400,128>>>(in,scores,indices);return 400;
 case 96:zmax<6,8><<<576,128>>>(in,scores,indices);return 576;
 case 112:zmax<7,8><<<784,128>>>(in,scores,indices);return 784;
 case 120:zmax<15,4><<<450,128>>>(in,scores,indices);return 450;
 case 128:zmax<8,8><<<1024,128>>>(in,scores,indices);return 1024;
 case 144:zmax<9,8><<<1296,128>>>(in,scores,indices);return 1296;
 case 160:zmax<10,8><<<1600,128>>>(in,scores,indices);return 1600;
 case 192:zmax<12,8><<<2304,128>>>(in,scores,indices);return 2304;
    case 176:zmax<11,8><<<1936,128>>>(in,scores,indices);return 1936;
    case 224:zmax<14,8><<<3136,128>>>(in,scores,indices);return 3136;
    case 256:zmax<16,8><<<4096,128>>>(in,scores,indices);return 4096;
 default:abort();
 }
}
