#pragma once
// Derived from the 2020 MEGADOCK GPU kernels.
// Copyright (C) 2014-2026 Institute of Science Tokyo

__device__ __forceinline__ void receptor_pair_indices(int n, int id, int &k, int &mirror)
{
    const int half_z = n / 2 + 1;
    const int row = id / half_z, z = id % half_z;
    const int x = row / n, y = row % n;
    k = row * n + z;
    mirror = (((x ? n-x : 0) * n + (y ? n-y : 0)) * n + (z ? n-z : 0));
}

__global__ void pack_receptor(int n, int count, const float *real,
                              const float *imag, float4 *packed)
{
    const int id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= count) return;
    int k, mirror;
    receptor_pair_indices(n, id, k, mirror);
    packed[id] = make_float4(real[k], imag[k], real[mirror], imag[mirror]);
}

template<int N>
__global__ void project_packed_receptor(int size, int count, const float4 *packed,
                                        const float2 *ligand, float2 *output)
{
    const int id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= count) return;
    const int n = N ? N : size;
    int k, mirror;
    receptor_pair_indices(n, id, k, mirror);
    const float4 r = packed[id];
    const float2 l = ligand[k], m = ligand[mirror];
    const float pr = r.x*l.x + r.y*l.y, pi = r.x*l.y - r.y*l.x;
    const float mr = r.z*m.x + r.w*m.y, mi = r.z*m.y - r.w*m.x;
    output[id] = make_cuComplex(0.5f*(pr + mr), 0.5f*(pi - mi));
}
__device__ __forceinline__ float2 md_product(float4 r,float2 l,float2 m) {
    const float pr = r.x*l.x + r.y*l.y, pi = r.x*l.y - r.y*l.x;
    const float mr = r.z*m.x + r.w*m.y, mi = r.z*m.y - r.w*m.x;
    return make_cuComplex(0.5f*(pr + mr), 0.5f*(pi - mi));
}

__global__ void convolution_hermitian_half(
    int n, const float *rec_r, const float *rec_i,
    const float2 *ligand, float2 *half_spectrum)
{
    const int id = blockIdx.x * blockDim.x + threadIdx.x;
    const int half_z = n / 2 + 1;
    const int count = n * n * half_z;
    if(id < count) {
        const int z = id % half_z;
        const int y = (id / half_z) % n;
        const int x = id / (n * half_z);
        const int k = (x * n + y) * n + z;
        const int mx = x == 0 ? 0 : n - x;
        const int my = y == 0 ? 0 : n - y;
        const int mz = z == 0 ? 0 : n - z;
        const int mirror = (mx * n + my) * n + mz;
        const float pr = rec_r[k]*ligand[k].x + rec_i[k]*ligand[k].y;
        const float pi = rec_r[k]*ligand[k].y - rec_i[k]*ligand[k].x;
        const float mr = rec_r[mirror]*ligand[mirror].x + rec_i[mirror]*ligand[mirror].y;
        const float mi = rec_r[mirror]*ligand[mirror].y - rec_i[mirror]*ligand[mirror].x;
        half_spectrum[id] = make_cuComplex(0.5f*(pr + mr), 0.5f*(pi - mi));
    }
}
