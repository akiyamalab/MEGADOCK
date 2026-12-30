using V=__m256;
inline V plus(V a,V b){return _mm256_add_ps(a,b);}
inline V sub(V a,V b){return _mm256_sub_ps(a,b);}
inline V scale(V a,float c){return _mm256_mul_ps(a,_mm256_set1_ps(c));}
inline V cj(V a){return _mm256_xor_ps(a,_mm256_castsi256_ps(_mm256_set1_epi64x((long long)0x8000000000000000ull)));}
inline V ni(V a){return cj(_mm256_permute_ps(a,0xb1));}
inline V mul(V a,float r,float i){return _mm256_fmaddsub_ps(a,_mm256_set1_ps(r),scale(_mm256_permute_ps(a,0xb1),i));}
inline V load(const float* x){return _mm256_loadu_ps(x);}
inline void store(float* x,V a){_mm256_storeu_ps(x,a);}
inline void transpose(V* p){
  __m256d a=_mm256_castps_pd(p[0]),b=_mm256_castps_pd(p[1]),c=_mm256_castps_pd(p[2]),d=_mm256_castps_pd(p[3]);
  auto ab0=_mm256_unpacklo_pd(a,b),ab1=_mm256_unpackhi_pd(a,b);
  auto cd0=_mm256_unpacklo_pd(c,d),cd1=_mm256_unpackhi_pd(c,d);
  p[0]=_mm256_castpd_ps(_mm256_permute2f128_pd(ab0,cd0,0x20));
  p[1]=_mm256_castpd_ps(_mm256_permute2f128_pd(ab1,cd1,0x20));
  p[2]=_mm256_castpd_ps(_mm256_permute2f128_pd(ab0,cd0,0x31));
  p[3]=_mm256_castpd_ps(_mm256_permute2f128_pd(ab1,cd1,0x31));
}
