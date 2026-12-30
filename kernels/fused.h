// Conjugate the cross spectrum once. The following 3 forward transforms
// then implement the inverse, with one final sign change at the Y output.
template<bool Packed> inline V pair_product(V ligand,const float* rr,const float* ri) {
#if MD_BITS == 512
    const __m512i idx=_mm512_setr_epi32(0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7);
    V r=_mm512_permutexvar_ps(idx,_mm512_castps256_ps512(_mm256_loadu_ps(rr)));
    V i=_mm512_permutexvar_ps(idx,_mm512_castps256_ps512(_mm256_loadu_ps(ri)));
    return plus(_mm512_mul_ps(r,cj(ligand)),_mm512_mul_ps(i,_mm512_permute_ps(ligand,0xb1)));
#else
    const __m256i idx=_mm256_setr_epi32(0,0,1,1,2,2,3,3);
    V r=_mm256_permutevar8x32_ps(_mm256_castps128_ps256(_mm_loadu_ps(rr)),idx);
    V i=_mm256_permutevar8x32_ps(_mm256_castps128_ps256(_mm_loadu_ps(ri)),idx);
    return plus(_mm256_mul_ps(r,cj(ligand)),_mm256_mul_ps(i,_mm256_permute_ps(ligand,0xb1)));
#endif
}
template<int N,int R> struct Correlation : Plan<N,R> {
    // X forward reads only the central half. Its intermediates and the
    // spectral product stay in a cache-local column before X inverse.
    template<bool Packed,int S=N*N> inline void column(float *line,const float* rr,const float* ri,int offset) const {
        alignas(64) V x[N];

        this->template lines<S,true,false,0>(line,(float*)x);
        #pragma GCC unroll 4
        for(int j=0;j<N;j++) {
            const int p=Packed?offset*N+j*W:offset+j*N*N;
            x[j]=pair_product<Packed>(x[j],rr+p,ri+p);
        }
        this->template lines<0,false,false,S>((float*)x,line);
    }
    static constexpr int B=Plan<N,R>::XB;
    template<bool Packed>
    __attribute__((noinline)) void tile_column(float* buf,const float* rr,const float* ri,int start) const {
        alignas(64) V tile[N][B+1];
        for(int j=N/4;j<3*N/4;j++){
            #pragma GCC unroll 16
            for(int h=0;h<B;h++)tile[j][h]=load(buf+2*(start+j*N*N+h*W));
        }
        #pragma GCC unroll 1
        for(int h=0;h<B;h++)column<Packed,(B+1)*W>((float*)&tile[0][h],rr,ri,start+h*W);
        for(int j=0;j<N;j++){
            #pragma GCC unroll 16
            for(int h=0;h<B;h++)store(buf+2*(start+j*N*N+h*W),tile[j][h]);
        }
    }
    template<bool Packed> void run(float* buf,const float* rr,const float* ri,int nt)const {
        const char* opt=std::getenv("MD_X_TILE");
        const bool tiled=B>1 && (!opt || std::atoi(opt)!=0);
        const int step=tiled?B*W:W;
        auto work=[&](int i){
            if constexpr(B>1) {
                if(tiled){tile_column<Packed>(buf,rr,ri,i);return;}
            }
            column<Packed>(buf+2*i,rr,ri,i);
        };
        if(nt==1){
            for(int i=N/4;i<3*N/4;i++){
                float *p=buf+2*i*N*N;
                this->template plane<false,true>(p,p);
            }
            for(int i=0;i<N*N;i+=step)work(i);
            for(int i=0;i<N;i++){
                float *p=buf+2*i*N*N;
                this->template plane<false,false,true>(p,p);
            }
            return;
        }
        #pragma omp parallel num_threads(nt)
        {
            #pragma omp for schedule(static)
            for(int i=N/4;i<3*N/4;i++){
                float *p=buf+2*i*N*N;
                this->template plane<false,true>(p,p);
            }
            #pragma omp for schedule(static)
            for(int i=0;i<N*N;i+=step)work(i);
            #pragma omp for schedule(static) nowait
            for(int i=0;i<N;i++){
                float *p=buf+2*i*N*N;
                this->template plane<false,false,true>(p,p);
            }
        }
    }
};
template<int N,int R> void correlate(float* buf,const float* rr,const float* ri,int nt,bool packed){
    static const Correlation<N,R> plan;
    if(packed)plan.template run<true>(buf,rr,ri,nt);
    else plan.template run<false>(buf,rr,ri,nt);
}
