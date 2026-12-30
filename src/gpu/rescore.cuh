#pragma once
// Derived from the 2020 MEGADOCK GPU kernels.
// Copyright (C) 2014-2026 Institute of Science Tokyo

__device__ __forceinline__ double md_sum(double v){
 __shared__ double a[8];
 int l=threadIdx.x&31,w=threadIdx.x>>5;
 for(int d=16;d;d/=2)v+=__shfl_down_sync(0xffffffff,v,d);
 if(!l)a[w]=v;
 __syncthreads();
 v=threadIdx.x<8?a[l]:0.;
 if(!w)for(int d=16;d;d/=2)v+=__shfl_down_sync(0xffffffff,v,d);
 return v;
}
template<bool Skip> __global__ void md_direct(int n,int g,const int *winner,const float2 *rec,const float2 *lig,double *partial){
 int id=*winner,x=id/(n*n),y=id/n%n,z=id%n;
 if(x>=n/2)x-=n;if(y>=n/2)y-=n;if(z>=n/2)z-=n;
 int off=(n-g)/2,dx=(x*n+y)*n+z;
 double v=0.;
 int u=g-abs(x),h=g-abs(y),k=g-abs(z);
 if(u>0&&h>0&&k>0){
  for(int line=blockIdx.x*8+threadIdx.x/32;line<u*h;line+=gridDim.x*8){
   int base=((line/h+off+max(0,-x))*n+line%h+off+max(0,-y))*n+off+max(0,-z);
   for(int j=threadIdx.x%32;j<k;j+=32){
    float2 b=lig[base+j+dx];if(Skip && b.x==0.f && b.y==0.f)continue;float2 a=rec[base+j];v+=double(a.x)*b.x+double(a.y)*b.y;
   }
  }
 }
 v=md_sum(v);if(!threadIdx.x)partial[blockIdx.x]=v;
}
__global__ void md_finish(const double *partial,float *score){
 double v=md_sum(partial[threadIdx.x]);if(!threadIdx.x)*score=float(v);
}

__global__ void md_sparse(int n,int count,const int *winner,const float4 *rec,const float2 *lig,double *partial){
 int id=*winner,x=id/(n*n),y=id/n%n,z=id%n;
 if(x>=n/2)x-=n;if(y>=n/2)y-=n;if(z>=n/2)z-=n;
 int shift=(x*n+y)*n+z;double sum=0;
 for(int j=blockIdx.x*blockDim.x+threadIdx.x;j<count;j+=blockDim.x*gridDim.x){
   float4 r=rec[j];int q=__float_as_int(r.z)+shift;
   // The occupied cube spans at most half a period. Carries across a row
   // or plane can only occur when a lower coordinate is in zero padding.
   if(q>=0 && q<n*n*n){float2 l=lig[q];sum+=double(r.x)*l.x+double(r.y)*l.y;}
 }
 sum=md_sum(sum);if(!threadIdx.x)partial[blockIdx.x]=sum;
}

// Same 256 x 256 partial reduction and accumulation order as md_direct.
// Lower bounds for the two grids differ by the signed periodic translation.
__global__ void md_grid_direct(int n,int g,const int *winner,
                               const float2 *rec,const float *real,const float *imag,double *partial) {
    int id=*winner,x=id/(n*n),y=id/n%n,z=id%n;
    if(x>=n/2)x-=n;
    if(y>=n/2)y-=n;
    if(z>=n/2)z-=n;
    const int off=(n-g)/2,u=g-abs(x),h=g-abs(y),k=g-abs(z);
    double v=0.;
    if(u>0 && h>0 && k>0) {
        for(int line=blockIdx.x*8+threadIdx.x/32;line<u*h;line+=gridDim.x*8) {
            const int i=line/h,l=line%h;
            const int r=((i+off+max(0,-x))*n+l+off+max(0,-y))*n+off+max(0,-z);
            const int b=((i+max(0,x))*g+l+max(0,y))*g+max(0,z);
            for(int j=threadIdx.x%32;j<k;j+=32) {
                float br=real[b+j]==1.0f?1.0f:0.0f,bi=imag[b+j];
                if(br==0.f && bi==0.f)continue;
                float2 a=rec[r+j];
                v+=double(a.x)*br+double(a.y)*bi;
            }
        }
    }
    v=md_sum(v);
    if(!threadIdx.x)partial[blockIdx.x]=v;
}
