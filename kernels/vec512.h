using V=__m512;
inline V plus(V a,V b){return _mm512_add_ps(a,b);}
inline V sub(V a,V b){return _mm512_sub_ps(a,b);}
inline V scale(V a,float c){return _mm512_mul_ps(a,_mm512_set1_ps(c));}
inline V cj(V a){return _mm512_xor_ps(a,_mm512_castsi512_ps(_mm512_set1_epi64((long long)0x8000000000000000ull)));}
inline V ni(V a){return cj(_mm512_permute_ps(a,0xb1));}
inline V mul(V a,float r,float i){return _mm512_fmaddsub_ps(a,_mm512_set1_ps(r),scale(_mm512_permute_ps(a,0xb1),i));}
inline V load(const float* x){return _mm512_loadu_ps(x);}
inline void store(float* x,V a){_mm512_storeu_ps(x,a);}
inline void transpose(V* p){
 __m512d a[8],b[8];
 #pragma GCC unroll 4
 for(int i=0;i<8;i+=2){
  a[i]=_mm512_unpacklo_pd(_mm512_castps_pd(p[i]),_mm512_castps_pd(p[i+1]));
  a[i+1]=_mm512_unpackhi_pd(_mm512_castps_pd(p[i]),_mm512_castps_pd(p[i+1]));
 }
 #pragma GCC unroll 2
 for(int j=0;j<8;j+=4){
  b[j]=_mm512_shuffle_f64x2(a[j],a[j+2],0x44);
  b[j+1]=_mm512_shuffle_f64x2(a[j+1],a[j+3],0x44);
  b[j+2]=_mm512_shuffle_f64x2(a[j],a[j+2],0xee);
  b[j+3]=_mm512_shuffle_f64x2(a[j+1],a[j+3],0xee);
 }
 #pragma GCC unroll 4
 for(int i=0;i<4;i++){
  p[2*(i/2)*2+(i%2)]=_mm512_castpd_ps(_mm512_shuffle_f64x2(b[i],b[i+4],0x88));
  p[2*(i/2)*2+(i%2)+2]=_mm512_castpd_ps(_mm512_shuffle_f64x2(b[i],b[i+4],0xdd));
 }
}
