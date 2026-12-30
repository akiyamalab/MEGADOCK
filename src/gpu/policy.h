#pragma once
#include "md_cuda_check.h"
#include <cstring>
#include <cstdio>
#include <cstdlib>

namespace md_gpu {
enum Option : unsigned {
    paired_x = 1u, forward_y = 2u, radix_z = 4u, wide_peak = 8u,
    narrow_y = 16u, plane80 = 32u, compact_x = 64u, forward_z = 128u
};

inline unsigned select(int n) {
    const char *arg = std::getenv("MD_GPU_MASK");
    if (!arg) {
        // Only the T4 was measured. Other devices retain the reference kernels.
        cudaDeviceProp prop{};
        checkCudaErrors(cudaGetDeviceProperties(&prop,0));
        if (std::strcmp(prop.name,"Tesla T4") != 0) return 0;
        switch (n) {
            case 80: return paired_x | forward_y | plane80;
            case 160: case 176: return paired_x | forward_y | radix_z;
            case 128: case 144: case 192: case 224: case 256:
                return paired_x | forward_y | radix_z | forward_z;
            case 288: case 320: case 352: case 384:
            case 400: case 448: case 480: case 512: return wide_peak;
            default: return 0;
        }
    }
    char *end = nullptr;
    const auto mask = std::strtoul(arg, &end, 10);
    if (end == arg || *end || mask > 255) {
        std::fprintf(stderr, "MD_GPU_MASK must be an integer from 0 to 255\n");
        std::exit(2);
    }
    return static_cast<unsigned>(mask);
}
}

namespace md_gpu {
// Stage-specific modes. The low two bits control X, the next two forward Y,
// the next two inverse Y, the next two real inverse Z. Bit 8 uses the grid
// directly in the verification pass, with no padded global write.
inline unsigned fft_variant_for(int n) {
    if(n!=128 && n!=144 && n!=160 && n!=176 && n!=192 && n!=224 && n!=256) return 0;
    if(const char *val=std::getenv("MD_FFT_VARIANT")) {
        char *end=nullptr;
        unsigned long code=std::strtoul(val,&end,10);
        bool bad=end==val || *end || code>511 || ((code&3)==3) ||
               ((code&12)==12) || ((code&48)==48);
        if(bad || ((code&60) && n!=144 && n!=160) ||
            ((code&3)==2 && n!=144 && n!=160 && n!=192 && n!=256)) {
            std::fprintf(stderr,"Invalid MD_FFT_VARIANT for N=%d\n",n);
            std::exit(2);
        }
        return static_cast<unsigned>(code);
    }
    if(std::getenv("MD_GPU_MASK"))return 0;
    cudaDeviceProp prop{};
    checkCudaErrors(cudaGetDeviceProperties(&prop,0));
    if (std::strcmp(prop.name,"Tesla T4") != 0) return 0;
    switch(n) {
        case 128: return 384;
        case 144: return 321;
        case 160: return 321;
        case 176: return 449;
        case 192: return 449;
        case 224: return 321;
        case 256: return 448;
        default:return 0;
    }
}
}
