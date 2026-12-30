#pragma once
#include <cmath>
#include <vector>
using HostComplex = float[2];
namespace mdhost {
struct Pair {float r,i;};
// Mixed radix Stockham. One private line buffer per OpenMP worker.
inline void transform(int n,HostComplex *src,HostComplex *dst,bool inverse) {
    std::vector<Pair> roots(n), first(n), second(n);
    for(int j=0;j<n;j++) {
        double angle=(inverse?1:-1)*6.2831853071795864769*j/n;
        roots[j]={float(std::cos(angle)),float(std::sin(angle))};
    }
    for(int axis=0,stride=1;axis<3;axis++,stride*=n){
        HostComplex *from=axis?dst:src;
        for(int line=0;line<n*n;line++){
            size_t base=size_t(line/stride)*stride*n+line%stride;
            Pair *a=first.data(),*b=second.data();
            for(int j=0;j<n;++j){auto &v=from[base+j*stride];a[j]={v[0],v[1]};}
            for(int p=1;p<n;){
                int m=n/p,r=m%4?2:4;
                if(m%2){r=3;while(m%r)r+=2;}
                int span=p*r;
                for(int j=0;j<n;++j){
                    int h=j%span,off=j/span*p+h%p,k=0;
                    Pair sum=a[off];
                    for(int t=1;t<r;t++){
                        k+=h*(n/span);if(k>=n)k-=n;
                        Pair x=a[off+t*(n/r)],w=roots[k];
                        sum.r+=x.r*w.r-x.i*w.i;
                        sum.i+=x.r*w.i+x.i*w.r;
                    }
                    b[j]=sum;
                }
                std::swap(a,b);p=span;
            }
            for(int j=0;j<n;++j){auto &v=dst[base+j*stride];v[0]=a[j].r;v[1]=a[j].i;}
        }
    }
}
}
