#pragma once
// Derived from the 2020 MEGADOCK GPU kernels.
// Copyright (C) 2014-2026 Institute of Science Tokyo

__device__ __forceinline__ bool megadock_argmax_better(
    float candidate_score, int candidate_index, float score, int index)
{
    return candidate_score > score ||
           (candidate_score == score && candidate_index < index);
}

// NUM_THREADS is 512 in fft_process.cu. These kernels also accept smaller
// power-of-two blocks, up to 512 threads.
__device__ __forceinline__ void megadock_argmax_block_reduce(
    float value, int index, float *scores, int *indices,
    float *output_score, int *output_index)
{
    const int tid = threadIdx.x;
    scores[tid] = value;
    indices[tid] = index;
    __syncthreads();
    for(int offset = blockDim.x / 2; offset > 0; offset /= 2) {
        if(tid < offset && megadock_argmax_better(
                scores[tid + offset], indices[tid + offset],
                scores[tid], indices[tid])) {
            scores[tid] = scores[tid + offset];
            indices[tid] = indices[tid + offset];
        }
        __syncthreads();
    }
    if(tid == 0) {
        *output_score = scores[0];
        *output_index = indices[0];
    }
}

__global__ void max_pos_block_stable(
    int count, const float2 *input, float *scores, int *indices)
{
    __shared__ float shared_scores[512];
    __shared__ int shared_indices[512];
    const int id = blockIdx.x * blockDim.x + threadIdx.x;
    float score = -CUDART_INF_F;
    int index = 2147483647;
    if(id < count) {
        const float value = input[id].x / count;
        if(!isnan(value)) {
            score = value;
            index = id;
        }
    }
    megadock_argmax_block_reduce(score, index, shared_scores, shared_indices,
                                scores + blockIdx.x, indices + blockIdx.x);
}

__global__ void max_pos_real_block_stable(
    int count, const float *input, float *scores, int *indices)
{
    __shared__ float shared_scores[512];
    __shared__ int shared_indices[512];
    const int id = blockIdx.x * blockDim.x + threadIdx.x;
    float score = -CUDART_INF_F;
    int index = 2147483647;
    if(id < count) {
        const float value = input[id] / count;
        if(!isnan(value)) { score = value; index = id; }
    }
    megadock_argmax_block_reduce(score, index, shared_scores, shared_indices,
                                scores + blockIdx.x, indices + blockIdx.x);
}

// Packed per-atom distance tables cover only the original search window.
// Shuffle pairs within each warp, then reduce the warp winners. There is one
// block-wide barrier. Valid block sizes are multiples of 32, up to 512.
__device__ __forceinline__ void megadock_argmax_shuffle_pair(float &score,int &index)
{
    for(int offset=16;offset>0;offset/=2) {
        const float candidate=__shfl_down_sync(0xffffffffu,score,offset);
        const int position=__shfl_down_sync(0xffffffffu,index,offset);
        if(megadock_argmax_better(candidate,position,score,index)) {
            score=candidate;index=position;
        }
    }
}
__device__ __forceinline__ void megadock_argmax_shuffle_block(float score,int index,
    float *warp_scores,int *warp_indices,float *output_score,int *output_index)
{
    const int lane=threadIdx.x%32,warp=threadIdx.x/32;
    megadock_argmax_shuffle_pair(score,index);
    if(lane==0){warp_scores[warp]=score;warp_indices[warp]=index;}
    __syncthreads();
    if(warp==0) {
        score=lane<blockDim.x/32?warp_scores[lane]:-CUDART_INF_F;
        index=lane<blockDim.x/32?warp_indices[lane]:2147483647;
        megadock_argmax_shuffle_pair(score,index);
        if(lane==0){*output_score=score;*output_index=index;}
    }
}
template<int Items,bool Vec>
__global__ void tuned_reduce(int count,const float *input,
    float *scores,int *indices)
{
    __shared__ float warp_scores[16];__shared__ int warp_indices[16];
    float score = -CUDART_INF_F;
    int index = 2147483647;
    if (Vec) {
        #pragma unroll
        for(int q=0;q<Items/4;++q) {
            const int base=4*((blockIdx.x*(Items/4)+q)*blockDim.x+threadIdx.x);
            if (base>=count) continue;
            float4 v;
            if(count-base>=4) v=reinterpret_cast<const float4*>(input)[base/4];
            else v=make_float4(input[base],count-base>1?input[base+1]:0.f,
                                count-base>2?input[base+2]:0.f,0.f);
            const float values[4]={v.x,v.y,v.z,v.w};
            #pragma unroll
            for(int j=0;j<4;++j) {
                const float value=values[j]/count;
                if(j<count-base && !isnan(value) && megadock_argmax_better(value,base+j,score,index)) {
                    score=value; index=base+j;
                }
            }
        }
    } else {
    #pragma unroll
    for (int item=0; item<Items; ++item) {
        const int id = (blockIdx.x*Items + item)*blockDim.x + threadIdx.x;
        if (id < count) {
            const float value = input[id]/count;
            if (!isnan(value) && megadock_argmax_better(value,id,score,index)) {
                score = value;
                index = id;
            }
        }
    }
    }
    megadock_argmax_shuffle_block(score,index,warp_scores,warp_indices,
        scores+blockIdx.x,indices+blockIdx.x);
}
template<int Items, int Threads, bool Vec>
static int launch_reduction(int count,const float *input,float *scores,int *indices) {
    static_assert(Items*Threads>=512 && Threads<=512 && Threads%32==0 && Items%4==0,"invalid shape");
    const int blocks=1+(count-1)/(Items*Threads);
    tuned_reduce<Items,Vec><<<blocks,Threads>>>(count,input,scores,indices);
    return blocks;
}
static int tuned_launch(int mode,int count,const float *input,float *scores,int *indices) {
    switch(mode) {
    case 0: return launch_reduction<8,512,0>(count,input,scores,indices);
    case 1: return launch_reduction<8,256,0>(count,input,scores,indices);
    case 2: return launch_reduction<8,128,0>(count,input,scores,indices);
    case 3: return launch_reduction<16,256,0>(count,input,scores,indices);
    case 4: return launch_reduction<8,256,1>(count,input,scores,indices);
    case 5: return launch_reduction<16,256,1>(count,input,scores,indices);
    default: return 0;
    }
}
__global__ void max_pos_finalize_shuffle(int count,const float *scores,const int *indices,
    float *output_score,int *output_index)
{
    __shared__ float warp_scores[16];__shared__ int warp_indices[16];
    float score=-CUDART_INF_F;int index=2147483647;
    for(int id=threadIdx.x;id<count;id+=blockDim.x) {
        if(megadock_argmax_better(scores[id],indices[id],score,index)){
            score=scores[id];index=indices[id];
        }
    }
    megadock_argmax_shuffle_block(score,index,warp_scores,warp_indices,output_score,output_index);
}
