#include "md_cpu.h"
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <omp.h>
#include <algorithm>
#include <climits>
#include "entries.h"
namespace {
struct Config {
    int bits=0, team=1;
    Config(){
        const char *nt=std::getenv("MD_FFT_THREADS");
        if(nt){
            char *end=nullptr;
            long n=std::strtol(nt,&end,10);
            if(end!=nt && !*end && n>0 && n<=INT_MAX)
                team=std::min(int(n),std::min(omp_get_num_procs(),omp_get_thread_limit()));
        }
        const char *allow=std::getenv("MD_HOST_SIMD");
        if(allow && !std::strcmp(allow,"0"))return;
        const char *s=std::getenv("MD_HOST_ISA");
        const bool automatic=(!s || !*s || !std::strcmp(s,"auto"));
        if(!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma"))return;
        if((automatic || !std::strcmp(s,"avx512")) && __builtin_cpu_supports("avx512f") &&
           __builtin_cpu_supports("avx512dq")) bits=512;
        else if(automatic || !std::strcmp(s,"avx2")) bits=256;
    }
};
const Config &config(){static const Config c;return c;}
}
extern "C" const char *md_cpu_isa(){int b=config().bits;return b==512?"avx512":b==256?"avx2":"scalar";}
extern "C" int md_fft_threads(){return omp_in_parallel()?1:config().team;}
extern "C" bool md_try_fft(int n,const float *src,float *dst,bool inverse,bool crop){
    if(!src || !dst || !config().bits)return false;
    int nt=md_fft_threads();
    bool ok=md_run_selected(config().bits,n,src,dst,inverse,!inverse && crop,nt);
    static thread_local bool reported=false;
    if(ok && !reported && std::getenv("MD_FFT_VERBOSE")){
        std::fprintf(stderr,"MD_HOST %s N=%d fft_threads=%d\n",md_cpu_isa(),n,nt);
        reported=true;
    }
    return ok;
}
#include "supported.h"
extern "C" bool md_can_crop(int n){return config().bits && md_supported(n);}

extern "C" bool md_can_correlate(int n){
    static const char* value=std::getenv("MD_X_FUSION");
    // Small grids showed no repeatable gain in application trials.
    const bool tuned=(n==128 || n==256 || n==512);
    return md_can_crop(n) && (value ? std::strcmp(value,"0")!=0 : tuned);
}
extern "C" int md_pack_width(int n){
    static const char* value=std::getenv("MD_RECPACK");
    if(!md_can_correlate(n) || (value && !std::strcmp(value,"0")))return 0;
    return config().bits/64;
}
static bool do_corr(int n,float* x,const float* rr,const float* ri,bool packed){
    if(!x || !rr || !ri || !md_can_correlate(n))return false;
    int nt=md_fft_threads();
    bool ok=md_run_correlation(config().bits,n,x,rr,ri,nt,packed);
    static thread_local bool reported=false;
    if(ok && !reported && std::getenv("MD_FFT_VERBOSE")){
        std::fprintf(stderr,"MD_CORR %s N=%d fft_threads=%d packed=%d\n",md_cpu_isa(),n,nt,int(packed));reported=true;
    }
    return ok;
}
extern "C" bool md_try_correlate(int n,float* x,const float* rr,const float* ri){return do_corr(n,x,rr,ri,false);}
extern "C" bool md_try_packed(int n,float* x,const float* rr,const float* ri){return do_corr(n,x,rr,ri,true);}
