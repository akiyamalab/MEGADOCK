#pragma once
// Opt-in Linux CPU calibration. Call only in the automatic, CPU-only branch.
#include "md_cpu.h"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>

namespace md_table {
inline std::string cpu_id() {
    const std::string keys[] = {"vendor_id", "cpu family", "model", "stepping", "model name"};
    std::string values[5], line, id;
    std::ifstream in("/proc/cpuinfo");
    while (std::getline(in, line) && !line.empty()) {
        const auto sep = line.find(':');
        if (sep == std::string::npos) continue;
        const auto name = line.substr(0, line.find_last_not_of(" \t", sep-1) + 1);
        for (int i=0; i<5; ++i) if (keys[i] == name) {
            std::istringstream words(line.substr(sep+1));
            for (std::string word; words >> word; )
                values[i] += (values[i].empty() ? "" : " ") + word;
        }
    }
    for (auto &v : values) {
        if (v.empty()) return {};
        id += (id.empty() ? "" : "|") + v;
    }
    return id;
}

inline int reject(const char* reason) {
    std::fprintf(stderr, "MD_FFT_TABLE ignored (%s)\n", reason);
    return 0;
}
} // namespace md_table

// Return the full transform length. Zero preserves the caller's default.
inline int md_pick_grid(int minimum_fft, int workers=1) {
    using md_table::reject;
    const char *path = std::getenv("MD_FFT_TABLE");
    if (!path || !*path || minimum_fft < 64 || minimum_fft > 512 || workers < 1) return 0;
    std::ifstream in(path);
    std::string format, isa, host, trailing;
    int threads;
    if (!(in >> format >> isa >> threads) || format != "MDFFT1")
        return reject("unreadable or incorrect format");
    std::getline(in, trailing);
    if (trailing.find_first_not_of(" \t") != std::string::npos ||
        !std::getline(in,host) || host.empty() || host != md_table::cpu_id())
        return reject("CPU mismatch");
    if ((isa != "avx512" && isa != "avx2") || isa != md_cpu_isa() ||
        threads < 1 || threads != (workers>1 ? 1 : md_fft_threads()))
        return reject("ISA or FFT thread count mismatch");

    constexpr int sizes[] = {64,80,96,112,120,128,144,160,176,192,224,256,
                             288,320,352,384,400,448,480,512};
    constexpr int total = sizeof(sizes)/sizeof(sizes[0]);
    int chosen[total], reps[total];
    double med[total], mad[total];
    for (int i=0; i<total; ++i) {
        int n;
        double err;
        if (!(in >> n >> chosen[i] >> reps[i] >> med[i] >> mad[i] >> err) ||
            n != sizes[i] || chosen[i] < n || chosen[i] > n*9/8 ||
            (i && chosen[i-1] > chosen[i]) || reps[i] < 0 ||
            !(err >= 0 && err <= 5e-6 && mad[i] >= 0 && med[i] >= 0) ||
            (reps[i] ? med[i] == 0 : (med[i] != 0 || mad[i] != 0 || err != 0 || chosen[i] != n)))
            return reject("invalid data");
    }
    if (in >> trailing) return reject("trailing data");
    int answer = 0;
    for (int i=0; i<total; ++i) {
        int j=i;
        while (j<total && sizes[j]!=chosen[i]) ++j;
        if (j == total || (j != i && (reps[i]<3 || reps[j]<3 ||
            med[j]+mad[j] > .95*(med[i]-mad[i])))) return reject("unsubstantiated choice");
        if (sizes[i] >= minimum_fft && (!i || sizes[i-1] < minimum_fft) && reps[i]) {
            // Never add more than 25% in length including the nearest-kernel round-up.
            answer = chosen[i]*4 <= 5*minimum_fft ? chosen[i] : sizes[i];
        }
    }
    return answer;
}
