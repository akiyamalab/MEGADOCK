#pragma once
// CPU entry points. src and dst each hold N^3 interleaved complex floats.
// Exact aliasing is supported. Never set crop for non-centered data.
// false means the caller must run its portable fallback.
extern "C" bool md_try_fft(int n,const float *src,float *dst,bool inverse,bool crop);
extern "C" const char *md_cpu_isa();
extern "C" int md_fft_threads();
extern "C" bool md_can_crop(int n);
// Only for centered ligands supported inside the middle half on all axes.
// Unnormalized complex cross correlation. False leaves the buffer intact.
extern "C" bool md_try_correlate(int n,float* buf,const float* rr,const float* ri);
extern "C" bool md_can_correlate(int n);
extern "C" bool md_try_packed(int n,float* buf,const float* rr,const float* ri);
extern "C" int md_pack_width(int n);
