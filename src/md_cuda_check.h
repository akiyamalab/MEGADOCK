#pragma once

#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>

// Keep the call site and evaluate each runtime operation exactly once.
namespace md_cuda {
inline void check(cudaError_t status, const char *expression, const char *file, int line) {
    if (status == cudaSuccess) return;
    std::fprintf(stderr, "CUDA error at %s:%d in %s: %s (%d): %s\n",
                 file, line, expression, cudaGetErrorName(status),
                 static_cast<int>(status), cudaGetErrorString(status));
    std::exit(EXIT_FAILURE);
}
} // namespace md_cuda

#define checkCudaErrors(expr) ::md_cuda::check((expr), #expr, __FILE__, __LINE__)
