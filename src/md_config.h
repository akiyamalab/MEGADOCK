#pragma once
// Unified GPU build. The supported runtime switches live in gpu/policy.h.
// All translation units must agree on allocation, layout and reduction.
#define MEGADOCK_TUNE_ARGMAX 1
#define MEGADOCK_TUNE_C2R 1
#define MEGADOCK_LOCAL_DISTANCE 1
#define MEGADOCK_WARP_FILL 1
#define MEGADOCK_FUSED_PREP 1
#define MEGADOCK_FUSED_PACK 1
#define MEGADOCK_SHUFFLE_REDUCE 1
#define MEGADOCK_PRUNE 2
#define MEGADOCK_SPECIALIZE 0
#define MEGADOCK_ITEMS 8
