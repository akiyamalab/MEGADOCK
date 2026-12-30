// W independent transforms in SIMD lanes. Complex values are interleaved.
// Do the two contiguous axes while a plane is hot. The independent
// perpendicular lines can start only after all selected planes are ready.
template<int N,int R> struct Plan {
    static constexpr int L=N/R;
    static_assert(N%R==0 && R%4==0 && N%W==0);
    struct Tw {float r,i;};
    Tw w[L][R];
    Plan(){
        for(int h=0;h<L;h++)for(int j=0;j<R;j++){
            double a=-6.28318530717958647693*h*j/N;
            w[h][j]={float(std::cos(a)),float(std::sin(a))};
        }
    }
    template<int S,bool Prune,bool ConjOut,int Out=S>
    inline __attribute__((always_inline)) void lines(const float *x,float *y) const {
        alignas(64) V tmp[R][L];
        #pragma GCC unroll 1
        for(int h=0;h<L;h++){
            V a[R];
            #pragma GCC unroll 32
            for(int j=0;j<R;j++){
                if(Prune && (j<R/4 || j>=3*R/4))a[j]=zero();
                else if(S==0)a[j]=reinterpret_cast<const V*>(x)[h+L*j];
                else a[j]=load(x+2*S*(h+L*j));
            }
            fft<R>(a);
            tmp[0][h]=a[0];
            #pragma GCC unroll 32
            for(int j=1;j<R;j++)tmp[j][h]=mul(a[j],w[h][j].r,w[h][j].i);
        }
        #pragma GCC unroll 1
        for(int j=0;j<R;j++){
            V a[L];
            #pragma GCC unroll 32
            for(int h=0;h<L;h++)a[h]=tmp[j][h];
            fft<L>(a);
            #pragma GCC unroll 32
            for(int h=0;h<L;h++){
                V t=ConjOut?cj(a[h]):a[h];
                if(Out==0)reinterpret_cast<V*>(y)[j+R*h]=t;
                else store(y+2*Out*(j+R*h),t);
            }
        }
    }
    template<bool Inv,bool Crop,bool ConjFinal=false>
    void plane(const float *in,float *out) const {
        // Round outwards only for the SIMD loads. In the pruned Y pass
        // the extra rows are ignored. No uninitialized plane is read.
        constexpr int first=Crop?(N/4/W)*W:0, end=N-first;
        alignas(64) V z[N];
        for(int row=first;row<end;row+=W){
            for(int k=first;k<end;k+=W){
                #pragma GCC unroll 8
                for(int j=0;j<W;j++){
                    V a=load(in+2*((row+j)*N+k));
                    z[k+j]=Inv?cj(a):a;
                }
                transpose(z+k);
            }
            lines<0,Crop,false>((float*)z,(float*)z);
            for(int k=0;k<N;k+=W){
                transpose(z+k);
                #pragma GCC unroll 8
                for(int j=0;j<W;j++)store(out+2*((row+j)*N+k),z[k+j]);
            }
        }
        for(int k=0;k<N;k+=W)lines<N,Crop,ConjFinal>(out+2*k,out+2*k);
    }
    // Break power-of-two aliases in the X pass. A bundle carries B vectors
    // from one cache-line group in each plane. The extra vector skews rows.
    static constexpr int XB=(N==128?8:((N==256 || N==512)?16:1));
    template<bool Inv,bool Crop>
    __attribute__((noinline)) void xtile(float* d)const{
        static_assert(N*N%(XB*W)==0);
        alignas(64) V tile[N][XB+1];
        constexpr int begin=Crop?N/4:0,end=N-begin;
        for(int j=begin;j<end;j++){
            #pragma GCC unroll 16
            for(int h=0;h<XB;h++)tile[j][h]=load(d+2*(j*N*N+h*W));
        }
        #pragma GCC unroll 1
        for(int h=0;h<XB;h++){
            float *p=reinterpret_cast<float*>(&tile[0][h]);
            lines<(XB+1)*W,Crop,Inv>(p,p);
        }
        for(int j=0;j<N;j++){
            #pragma GCC unroll 16
            for(int h=0;h<XB;h++)store(d+2*(j*N*N+h*W),tile[j][h]);
        }
    }
    template<bool Inv,bool Crop>
    void execute(const float *src,float *dst,int nt) const {
        const char *opt=std::getenv("MD_X_TILE");
        const bool tile=XB>1 && (opt?std::atoi(opt)!=0:W==8);
        const int step=tile?XB*W:W;
        constexpr int first=Crop?N/4:0, end=N-first;
        if(nt<=1){
            for(int i=first;i<end;i++)plane<Inv,Crop>(src+2*i*N*N,dst+2*i*N*N);
            for(int i=0;i<N*N;i+=step){
                if constexpr(XB>1) {
                    if(tile) {xtile<Inv,Crop>(dst+2*i);continue;}
                }
                lines<N*N,Crop,Inv>(dst+2*i,dst+2*i);
            }
            return;
        }
        #pragma omp parallel num_threads(nt)
        {
            #pragma omp for schedule(static)
            for(int i=first;i<end;i++)plane<Inv,Crop>(src+2*i*N*N,dst+2*i*N*N);
            #pragma omp for schedule(static) nowait
            for(int i=0;i<N*N;i+=step){
                if constexpr(XB>1) {
                    if(tile) {xtile<Inv,Crop>(dst+2*i);continue;}
                }
                lines<N*N,Crop,Inv>(dst+2*i,dst+2*i);
            }
        }
    }
};
template<int N,int R> void apply(const float *src,float *dst,bool inv,bool crop,int nt){
    static const Plan<N,R> plan;
    // Inverse by two conjugations for the full 3D transform.
    if(inv)plan.template execute<true,false>(src,dst,nt);
    else if(crop)plan.template execute<false,true>(src,dst,nt);
    else plan.template execute<false,false>(src,dst,nt);
}
