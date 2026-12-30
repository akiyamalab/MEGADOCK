// End-to-end complex cross-correlation test and paired CPU benchmark.
// Build using make -f Makefile.fused after building the CPU kernel library.
// The only large allocations are the three complex volumes (3 GiB at N=512).
// Set MD_RECPACK=1 for packed input. The default tests the linear layout.
#include "md_cpu.h"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <omp.h>
#include <stdexcept>

#if defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
#error "The verifier must be able to detect nonfinite results."
#endif

namespace {
using Clock=std::chrono::steady_clock;
struct C { float r,i; };
struct Peak {float value=0; size_t index=0;};
inline void update(Peak &p,float v,size_t i){
    if(v>p.value || (v==p.value && i<p.index))p={v,i};
}
constexpr int dx=1,dy=-2,dz=3;
float value(uint32_t v){
    v=(v^(v>>16))*0x7feb352du;
    v=(v^(v>>15))*0x846ca68bu;
    return (int((v^(v>>16))>>16)-32768)*0x1p-15f;
}
C receptor(uint32_t i){
    return {value(i+0x836d391u),value(i+0x96f22019u)};
}
C ligand(C a,uint32_t i){
    // Asymmetric complex phase and independent noise. Neither component
    // can be discarded. The unique real peak is displaced from the origin.
    return {a.r-a.i*0.25f+value(i+0x618f7d02u)*0.5f,
            a.i+a.r*0.25f+value(i+0xd05c1421u)*0.5f};
}
struct Trial {
    int n,lo,hi;
    size_t count;
    std::unique_ptr<float[]> ref,now,rr,ri;
    double dot_r=0,dot_i=0;
    int width=0;
    bool packed=false;
    Trial(int k):n(k),lo(k/4+3),hi(k-k/4-3),count(size_t(n)*n*n),
                 ref(new float[2*count]),now(new float[2*count]),
                 rr(new float[count]),ri(new float[count]){
        const char* pack=std::getenv("MD_RECPACK");
        if(pack && !std::strcmp(pack,"1")){
            width=md_pack_width(n);
            if(width<=0 || n%width)throw std::runtime_error("requested packed layout unavailable");
        }
        double dr=0,di=0;
        #pragma omp parallel for schedule(static) reduction(+:dr,di)
        for(int xy=0;xy<n*n;xy++){
            const int off=xy*n;
            std::fill_n(ref.get()+2*off,2*n,0.f);
            if(xy/n<lo || xy/n>=hi || xy%n<lo || xy%n>=hi)continue;
            for(int z=lo;z<hi;z++){
                int i=off+z;
                C a=receptor(i),b=ligand(a,i);
                ref[2*i]=a.r;ref[2*i+1]=a.i;
                dr+=double(a.r)*b.r+double(a.i)*b.i;
                di+=double(a.r)*b.i-double(a.i)*b.r;
            }
        }
        dot_r=dr*count;dot_i=di*count;
        if(!md_try_fft(n,ref.get(),ref.get(),false,true))throw std::runtime_error("receptor FFT unavailable");
        #pragma omp parallel for schedule(static)
        for(size_t i=0;i<count;i++){
            rr[i]=ref[2*i];ri[i]=ref[2*i+1];
        }
    }
    void reset(float *p,bool dirty)const{
        // Use different values outside the active cube. This exercises a
        // pruned implementation that reuses an uncleared correlation buffer.
        int s=n/4,e=n-s;
        #pragma omp parallel for schedule(static)
        for(int xy=0;xy<n*n;xy++){
            int x=xy/n,y=xy%n,off=xy*n;
            float *out=p+2*off;
            std::fill_n(out,2*n,dirty?7.5f:0.f);
            if(x<s || x>=e || y<s || y>=e)continue;
            if(dirty)std::fill(out+2*s,out+2*e,0.f);
            if(x-dx<lo || x-dx>=hi || y-dy<lo || y-dy>=hi)continue;
            for(int z=lo+dz;z<hi+dz;z++){
                int i=off+z-((dx*n+dy)*n+dz);
                C b=ligand(receptor(i),i);
                out[2*z]=b.r;out[2*z+1]=b.i;
            }
        }
    }
    void reorder(float *scratch,bool want){
        if(want==packed)return;
        // Reuse the next input buffer for the receptor transpose. In the
        // application it is prepared once per receptor, outside the timer.
        const int plane=n*n;
        #pragma omp parallel for schedule(static)
        for(int yz=0;yz<plane;yz+=width){
            for(int x=0;x<n;x++)for(int j=0;j<width;j++){
                const int linear=x*plane+yz+j,tile=yz*n+x*width+j;
                const int a=want?linear:tile,b=want?tile:linear;
                scratch[b]=rr[a];scratch[b+count]=ri[a];
            }
        }
        #pragma omp parallel for schedule(static)
        for(size_t i=0;i<count;i++){
            rr[i]=scratch[i];ri[i]=scratch[i+count];
        }
        packed=want;
    }
    double timed(bool fused){
        float *p=fused?now.get():ref.get();
        reorder(p,fused && width>0);
        reset(p,fused);
        auto start=Clock::now();
        if(fused){
            const auto correlate=packed?md_try_packed:md_try_correlate;
            if(!correlate(n,p,rr.get(),ri.get()))throw std::runtime_error("fused path unavailable");
        } else {
            if(!md_try_fft(n,p,p,false,true))throw std::runtime_error("forward path unavailable");
            // Match the existing CPU loop: SIMD product, no extra thread team.
            const float *r=rr.get(),*im=ri.get();
            #pragma omp simd
            for(size_t j=0;j<count;j++){
                float a=p[2*j],b=p[2*j+1];
                p[2*j]=r[j]*a+im[j]*b;
                p[2*j+1]=r[j]*b-im[j]*a;
            }
            if(!md_try_fft(n,p,p,true,false))throw std::runtime_error("inverse path unavailable");
        }
        return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    }
    bool verify(int rep,double base,double fused)const{
        double err=0,norm=0,mx=0,refmax=0;
        long long bad=0;
        Peak a,b;
        #pragma omp parallel reduction(+:err,norm,bad) reduction(max:mx,refmax)
        {
            Peak pa,pb;
            #pragma omp for schedule(static) nowait
            for(size_t i=0;i<count;i++){
                float r=ref[2*i],s=ref[2*i+1],u=now[2*i],v=now[2*i+1];
                if(!std::isfinite(r)||!std::isfinite(s)||!std::isfinite(u)||!std::isfinite(v)){++bad;continue;}
                double dr=double(u)-r,di=double(v)-s;
                double de=dr*dr+di*di,dn=double(r)*r+double(s)*s;
                err+=de;norm+=dn;mx=std::max(mx,de);refmax=std::max(refmax,dn);
                update(pa,r,i);update(pb,u,i);
            }
            #pragma omp critical
            {
                update(a,pa.value,pa.index);update(b,pb.value,pb.index);
            }
        }
        const size_t known=(size_t(dx)*n+(n+dy))*n+dz;
        const double l2=std::sqrt(err/norm),max_scaled=std::sqrt(mx/refmax);
        auto peak_error=[&](const float *p){
            return std::hypot(p[2*known]-dot_r,p[2*known+1]-dot_i)/std::hypot(dot_r,dot_i);
        };
        const double ref_error=peak_error(ref.get()),fused_error=peak_error(now.get());
        bool ok=bad==0 && a.index==known && b.index==known && ref_error<5e-6 && fused_error<5e-6
                && l2<5e-6 && max_scaled<1e-4 && base>0 && fused>0;
        if(rep>=0 || !ok){
            std::printf("%d,%s,%d,%d,%.7f,%.7f,%.6f,%.9g,%.9g,%lld,%zu,%zu,%zu,%.9g,%.9g,%d,%s\n",
                n,md_cpu_isa(),md_fft_threads(),rep,base,fused,base/fused,l2,max_scaled,bad,
                known,a.index,b.index,ref_error,fused_error,width,ok?"PASS":"FAIL");
            std::fflush(stdout);
        }
        return ok;
    }
};
int positive(const char *p,int upper){
    int i=0;const char *end=p+std::strlen(p);const auto parsed=std::from_chars(p,end,i);
    if(parsed.ec!=std::errc()||parsed.ptr!=end||i<1||i>upper)throw std::invalid_argument("invalid count or size");
    return i;
}
}
int main(int argc,char **argv){
    int n=0;
    try {
        if(argc<3)throw std::invalid_argument("Usage: MD_X_FUSION=1 ./fused REPS N [N ...]");
        const int reps=positive(argv[1],10000);
        const char *isa=std::getenv("MD_HOST_ISA"),*nt=std::getenv("MD_FFT_THREADS");
        if(isa && std::strcmp(isa,"auto") && std::strcmp(isa,md_cpu_isa()))throw std::runtime_error("requested ISA unavailable");
        int team=md_fft_threads(),actual=1;
        if(nt && positive(nt,1024)!=team)throw std::runtime_error("thread count capped");
        omp_set_dynamic(0);omp_set_num_threads(team);
        #pragma omp parallel
        {
            #pragma omp single
            actual=omp_get_num_threads();
        }
        if(actual!=team)throw std::runtime_error("actual team too small");
        std::puts("n,isa,threads,rep,base_ms,fused_ms,ratio,rel_l2,max_scaled,nonfinite,expected_peak,base_peak,fused_peak,base_dot_rel,fused_dot_rel,pack_width,status");
        for(int k=2;k<argc;k++){
            n=positive(argv[k],512);
            if(n<64 || n%8 || !md_can_crop(n))throw std::runtime_error("unsupported size or ISA");
            Trial test(n);
            for(int rep=-1;rep<reps;rep++){
                const bool first=rep%2!=0;
                const double t1=test.timed(first),t2=test.timed(!first);
                if(!test.verify(rep,first?t2:t1,first?t1:t2))return 1;
            }
        }
        return 0;
    }catch(const std::exception &x){std::fprintf(stderr,"N=%d: %s\n",n,x.what());return 2;}
}
