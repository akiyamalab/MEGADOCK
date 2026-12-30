#pragma once

// Exactly one block per spatial X, 640 threads per block. The incoming
// half-spectrum is [frequency Y][spatial X][frequency Z]. Keep one 80 x 41
// slice in shared memory through the Y inverse, real Z inverse and peak search.
__global__ void __launch_bounds__(640)
z80_fused(const float2 *__restrict__ src, float *scores, int *indices) {
    constexpr int N = 80, M = N / 2, H = M + 1;
    constexpr int R = 10, L = 8, ZR = 5;
    static_assert(R * L == N && ZR * L == M, "invalid radix decomposition");
    constexpr int warps = N * L / 32;
    __shared__ float2 plane[N][H];
    __shared__ float warp_score[warps];
    __shared__ int warp_index[warps];

    const int x = blockIdx.x, tid = threadIdx.x;
    const int q = tid / H, c = tid % H;
    if (q < L) {
        float2 a[R];
        #pragma unroll
        for (int h = 0; h < R; ++h)
            a[h] = src[((q + L*h)*N + x)*H + c];
        iy_fft(a);
        #pragma unroll
        for (int j = 0; j < R; ++j)
            plane[j*L + q][c] = xmul(a[j], iy_root<N>(q*R + j));
    }
    __syncthreads();

    float2 b[L];
    if (q < R) {
        #pragma unroll
        for (int h = 0; h < L; ++h) b[h] = plane[q*L + h][c];
        iy_fft(b);
    }
    // The output permutation reuses the same storage. All readers must
    // finish before any thread overwrites a different thread's input.
    __syncthreads();
    if (q < R) {
        #pragma unroll
        for (int j = 0; j < L; ++j) plane[q + R*j][c] = b[j];
    }
    __syncthreads();

    // Match zmax<5,8> in both arithmetic order and smallest-index tie rule.
    const int row = tid / L, lane = tid % L;
    const int base = (x*N + row)*N;
    const int rev = __brev(static_cast<unsigned>(lane)) >> 29;
    float2 a[ZR], z[ZR];
    #pragma unroll
    for (int h = 0; h < ZR; ++h) {
        const int k = rev + L*h;
        const float2 u = plane[row][k], v = plane[row][M-k];
        const float2 w = gr<ZR>(k);
        const float2 f = xmul(make_float2(u.x-v.x, u.y+v.y),
                              make_float2(w.y, w.x));
        a[h] = make_float2((u.x+v.x)+f.x, (u.y-v.y)+f.y);
    }
    #pragma unroll
    for (int j = 0; j < ZR; ++j) {
        float2 t = make_float2(0, 0);
        #pragma unroll
        for (int h = 0; h < ZR; ++h) {
            float2 w = gr<ZR>(16*((h*j)%ZR));
            w.y = -w.y;
            const float2 v = xmul(a[h], w);
            t.x += v.x;
            t.y += v.y;
        }
        float2 w = gr<ZR>(2*rev*j);
        w.y = -w.y;
        z[j] = xmul(t, w);
    }
    lane_fft<ZR,L,true>(z, lane);
    float best = -CUDART_INF_F;
    int id = 2147483647;
    #pragma unroll
    for (int j = 0; j < ZR; ++j) {
        const int i = base + 2*(lane*ZR + j);
        if (z[j].x > best) { best = z[j].x; id = i; }
        if (z[j].y > best) { best = z[j].y; id = i+1; }
    }
    megadock_argmax_shuffle_block(best/(N*N*N), id, warp_score, warp_index,
                                  scores+x, indices+x);
}
