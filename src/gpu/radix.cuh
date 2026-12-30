#pragma once
// Positive-sign complex DFT of length five, evaluated as two symmetric pairs.
__device__ __forceinline__ void iy_fft(float2 (&a)[5]){
    const float2 p=iy_add(a[1],a[4]), r=iy_sub(a[1],a[4]);
    const float2 q=iy_add(a[2],a[3]), s=iy_sub(a[2],a[3]);
    constexpr float c=0.30901699437494745f, d=-0.80901699437494745f;
    constexpr float u=0.95105651629515357f, v=0.58778525229247314f;
    const float2 z=make_float2(0.f,0.f);
    const float2 h=iy_madd(iy_madd(a[0],p,c),q,d);
    const float2 k=iy_madd(iy_madd(a[0],p,d),q,c);
    const float2 j=iy_i(iy_madd(iy_madd(z,r,u),s,v));
    const float2 l=iy_i(iy_madd(iy_madd(z,r,v),s,-u));
    a[0]=iy_add(iy_add(a[0],p),q);
    a[1]=iy_add(h,j);a[4]=iy_sub(h,j);
    a[2]=iy_add(k,l);a[3]=iy_sub(k,l);
}
