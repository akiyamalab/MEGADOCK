/*
 * Copyright (C) 2014-2026 Institute of Science Tokyo
 */

//============================================================================//
//
//  Software Name : MEGADOCK
//
//  Class Name : FFTProcess
//
//  Contact address : Institute of Science Tokyo, AKIYAMA Lab.
//
//============================================================================//

#include "fft_process.h"
#include "md_cpu.h"

#include <string.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>

#define NUM_THREADS 512 //should be power of 2
static int megadock_local_span(int ng,float width) {
    const int radius=(2.4+width-0.01)/width;
    return min(ng,2*radius+1);
}


#ifdef MD_GPU_FFT
#include "md_config.h"
#include "gpu/policy.h"
#include "gpu/voxel.cuh"
#include "gpu/reduce.cuh"
#include "gpu/rescore.cuh"
#include "gpu/spectrum.cuh"
#include "gpu/twiddles.cuh"
#include "gpu/reference_x.cuh"
#include "mdfft.cuh"
#include "wide_x.cuh"
#include "gpu/radix.cuh"
#include "gpu/forward_inverse.cuh"
#include "gpu/z_peak.cuh"
#include "gpu/paired.cuh"
#include "gpu/fused_yz80.cuh"
#include "gpu/x6.cuh"
#include "gpu/y6.cuh"
#include "gpu/z6.cuh"

// Keep the GPU FFT in its original order and split its components on device.
__global__ void md_split_receptor(int count,const float2 *in,float *rr,float *ri) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<count) {
        const float2 v=in[i];
        rr[i]=v.x;
        ri[i]=v.y;
    }
}

// Optional numerical diagnostics. Disabled unless a diagnostic directory is
// supplied. Never enable during performance measurements.
static bool megadock_diagnostic_angle(int angle)
{
    const char *directory = getenv("MEGADOCK_FFT_DIAGNOSTICS");
    const char *list = getenv("MEGADOCK_FFT_DIAGNOSTIC_ANGLES");
    if(!directory || !directory[0] || !list) return false;
    while(*list) {
        char *end;
        const long value = strtol(list, &end, 10);
        if(end == list) break;
        if(value == angle) return true;
        list = *end == ',' ? end + 1 : end;
    }
    return false;
}

static void megadock_dump_device(const char *name, int angle, int gpu,
                                 const void *device, size_t size)
{
    const char *directory = getenv("MEGADOCK_FFT_DIAGNOSTICS");
    char path[4096];
    const int length = snprintf(path, sizeof(path), "%s/gpu%d_angle%06d_%s.bin",
                                directory, gpu, angle, name);
    if(length < 0 || size_t(length) >= sizeof(path)) {
        fprintf(stderr, "FFT diagnostic path too long\n"); exit(1);
    }
    vector<unsigned char> bytes(size);
    checkCudaErrors(cudaMemcpy(bytes.data(), device, size, cudaMemcpyDeviceToHost));
    FILE *file = fopen(path, "wb");
    if(!file) { perror(path); exit(1); }
    if(fwrite(bytes.data(), 1, size, file) != size) {
        perror(path); fclose(file); exit(1);
    }
    if(fclose(file) != 0) { perror(path); exit(1); }
}

// All GPU stages use the same default stream. Stream ordering
// maintains dependencies; the result D2H copies below remain blocking. Keep
// immediate launch checks, and report asynchronous errors at the result copy.
#define MEGADOCK_GPU_STAGE_WAIT() checkCudaErrors(cudaGetLastError())

#endif


//============================================================================//
void FFTProcess::alloc_array(const int &num_fft)
//============================================================================//
{
    //cout << "FFT::alloc_array |" <<num_fft<< endl; cout.flush();
    _Num_fft = num_fft;

    const size_t nf3       = _Num_fft * _Num_fft * _Num_fft;
    const int num_sort  = _parameter->_Num_sort;
    const int num_angle = _parameter->_Num_rot_angles;
    const int no        = _parameter->_Num_output;
    const size_t nproc2    = _parallel->nproc2();
    int   num_toprank;

    num_toprank = num_angle * num_sort;
    if( no > num_toprank ) num_toprank = no;

    alloc_fft();

    _Select.resize(nproc2);
    for( int i = 0 ; i < nproc2 ; i++ ) {
        _Select[i].resize(num_sort);
    }

    _Top.resize(num_toprank);

    //---------- memory allocation for _Current_rot_angle_num
    _Current_rot_angle_num = new int[nproc2];

    _cputime->record_malloc( sizeof(float)*nf3*2);

    //---------- memory allocation for _FFT_rec_r
    _FFT_rec_r = new float[nf3];
    if( !_FFT_rec_r ) {
        cerr << "[ERROR] Out of memory. Number of listed receptors = ("
             << nf3 << ") for (_FFT_rec_r) in fft_process.cu\n";
        exit(1);
    }

    //---------- memory allocation for _FFT_rec_i
    _FFT_rec_i = new float[nf3];
    if( !_FFT_rec_i ) {
        cerr << "[ERROR] Out of memory. Number of listed receptors = ("
             << nf3 << ") for (_FFT_rec_i) in fft_process.cu\n";
        exit(1);
    }

    return;
}

//============================================================================//
void FFTProcess::alloc_fft()
//============================================================================//
{
    const int nf1 = _Num_fft;
    const size_t nf3 = _Num_fft * _Num_fft * _Num_fft;
    const size_t nproc2  = _parallel->nproc2();
    const int num_gpu = _parallel->num_gpu();
    const int na = _ligand->num_atoms();

#ifdef MD_GPU_FFT
    const int num_sort = _parameter->_Num_sort;
    const int ng1 = _parameter->_Num_grid;
    const int ng3 = ng1 * ng1 * ng1;
    const int distance_span=MEGADOCK_LOCAL_DISTANCE?megadock_local_span(ng1,_parameter->grid_width):ng1;
    const int nag = na * distance_span;
    //for ligand voxelization on GPU
    const int nThreads = NUM_THREADS;
    const int nBlocks_nf3 = (nf3 + (nThreads-1)) / nThreads;

    DeviceIn_host  = new float2[nf3];
    DeviceOut_host = new float2[nf3];

    _cputime->record_malloc( sizeof(float2)*nf3*2 ); //_in/outBuf

    printf("# GPU refine: local=%d warp=%d prep=%d pack=%d reduce=%d\n",
        MEGADOCK_LOCAL_DISTANCE,MEGADOCK_WARP_FILL,MEGADOCK_FUSED_PREP,MEGADOCK_FUSED_PACK,MEGADOCK_SHUFFLE_REDUCE);

    DeviceIn_gpu = new float2*[num_gpu];
    DeviceOut_gpu = new float2*[num_gpu];
    _FFT_rec_r_gpu = new float*[num_gpu];
    _FFT_rec_i_gpu = new float*[num_gpu];

    grid_r_gpu = new float*[num_gpu];
    grid_i_gpu = new float*[num_gpu];
    grid_coord_gpu = new float*[num_gpu];
    radius_core2_gpu = new float*[num_gpu];
    radius_surf2_gpu = new float*[num_gpu];
    _Charge_gpu = new float*[num_gpu];
    xd_gpu = new float*[num_gpu];
    yd_gpu = new float*[num_gpu];
    zd_gpu = new float*[num_gpu];
    atom_coord_rotated_gpu = new float*[num_gpu];
    atom_coord_orig_gpu = new float*[num_gpu];
    mole_center_coord_gpu = new float*[num_gpu];
    ligand_rotation_angle_gpu = new float*[num_gpu];
    top_score_gpu = new float*[num_gpu];
    top_index_gpu = new int*[num_gpu];
    top_score_host = new float*[num_gpu];
    top_index_host = new int*[num_gpu];


    if(num_gpu > 0) {
        printf("# Inverse FFT mode: %s; candidates per rotation: %d\n",
               MEGADOCK_TUNE_C2R ? "C2R" : "C2C", num_sort);
    }

    for(int gpu_id = 0; gpu_id < num_gpu; gpu_id++) {
        cudaSetDevice(gpu_id);
        mdfft::prepare(nf1);

        checkCudaErrors( cudaMalloc((void **)&DeviceIn_gpu[gpu_id],  sizeof(float2)*nf3) );
        checkCudaErrors( cudaMalloc((void **)&DeviceOut_gpu[gpu_id], sizeof(float2)*nf3) );
        checkCudaErrors( cudaMalloc((void **)&_FFT_rec_r_gpu[gpu_id], sizeof(float)*nf3) );
        checkCudaErrors( cudaMalloc((void **)&_FFT_rec_i_gpu[gpu_id], sizeof(float)*nf3) );

        checkCudaErrors( cudaMalloc((void **)&grid_r_gpu[gpu_id],  sizeof(float)*ng3));
        checkCudaErrors( cudaMalloc((void **)&grid_i_gpu[gpu_id],  sizeof(float)*ng3));
        checkCudaErrors( cudaMalloc((void **)&grid_coord_gpu[gpu_id],  sizeof(float)*ng1));
        checkCudaErrors( cudaMalloc((void **)&radius_core2_gpu[gpu_id],  sizeof(float)*na));
        checkCudaErrors( cudaMalloc((void **)&radius_surf2_gpu[gpu_id],  sizeof(float)*na));
        checkCudaErrors( cudaMalloc((void **)&_Charge_gpu[gpu_id],  sizeof(float)*na));
        checkCudaErrors( cudaMalloc((void **)&xd_gpu[gpu_id],  sizeof(float)*nag));
        checkCudaErrors( cudaMalloc((void **)&yd_gpu[gpu_id],  sizeof(float)*nag));
        checkCudaErrors( cudaMalloc((void **)&zd_gpu[gpu_id],  sizeof(float)*nag));
        checkCudaErrors( cudaMalloc((void **)&atom_coord_rotated_gpu[gpu_id],  sizeof(float)*na*3));
        checkCudaErrors( cudaMalloc((void **)&atom_coord_orig_gpu[gpu_id],  sizeof(float)*na*3));
        checkCudaErrors( cudaMalloc((void **)&mole_center_coord_gpu[gpu_id],  sizeof(float)*3));
        checkCudaErrors( cudaMalloc((void **)&ligand_rotation_angle_gpu[gpu_id],  sizeof(float)*3));
        checkCudaErrors( cudaMalloc((void **)&top_score_gpu[gpu_id], sizeof(float)*(nBlocks_nf3 + MEGADOCK_TUNE_ARGMAX)) );
        checkCudaErrors( cudaMalloc((void **)&top_index_gpu[gpu_id], sizeof(int)*(nBlocks_nf3 + MEGADOCK_TUNE_ARGMAX)) );

        top_score_host[gpu_id] = new float[nBlocks_nf3];
        top_index_host[gpu_id] = new int[nBlocks_nf3];

    }

    _cputime->record_malloc( sizeof(float)*nBlocks_nf3*num_gpu + sizeof(int)*nBlocks_nf3*num_gpu );

    if (num_gpu > 0) {
        size_t available = 0, total = 0;
        checkCudaErrors(cudaMemGetInfo(&available, &total));
        constexpr double MiB = 1024.0 * 1024.0;
        printf("# GPU memory: %.1f MiB free of %.1f MiB\n", available/MiB, total/MiB);
    }

#endif /* MD_GPU_FFT */

    // The CPU buffers are indexed by the worker ID, including GPU slots in mixed runs.
    size_t slots=nproc2>size_t(num_gpu)?nf3*nproc2:0;
    // Forward and inverse transforms operate in place on the worker buffer.
    _HostOut=slots?new HostComplex[slots]:nullptr;
    _cputime->record_malloc(slots*sizeof(HostComplex));
    return;
}

//============================================================================//
void FFTProcess::receptor_fft(float *grid_r,float *grid_i)
//============================================================================//
{
    const int num_grid= _parameter->_Num_grid;
    const size_t nf3 = _Num_fft * _Num_fft * _Num_fft;
    const int ndata   = ( _Num_fft - num_grid ) / 2;
    const float   theta   = -2.0 * PI / _Num_fft;

    const int num_gpu = _parallel->num_gpu();

    if(num_gpu > 0) {
#ifdef MD_GPU_FFT
        struct timeval et1, et2;
        //memset(DeviceIn_host[0], make_cuComplex(0.0, 0.0), sizeof(float2)*nf3);
        for( int i = 0 ; i < nf3 ; i++ ) {
            DeviceIn_host[i] = make_cuComplex(0.0, 0.0);
        }

        for( int i = 0, m = 0 ; i < num_grid ; i++ ) {
            const int ic = _Num_fft*_Num_fft*(i+ndata);
            for( int j = 0 ; j < num_grid ; j++ ) {
                const int jc = ic + _Num_fft*(j+ndata);
                for( int k = 0 ; k < num_grid ; k++ ) {
                    DeviceIn_host[jc+k+ndata] = make_cuComplex(grid_r[m  ], grid_i[m]);
                    m++;
                }
            }
        }

        cudaSetDevice(0); //DeviceIn_dev[0] : [0] means 0th GPU

        gettimeofday(&et1,NULL);
        checkCudaErrors( cudaMemcpy(DeviceIn_gpu[0], DeviceIn_host, sizeof(float2)*nf3, cudaMemcpyHostToDevice) );
        gettimeofday(&et2,NULL);
        _cputime->t6_data_transfer_rec += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));

        cpu_tail = -1;
        if (getenv("MD_HYBRID") && atoi(getenv("MD_HYBRID"))==1) {
            const int angles = _parameter->_Num_rot_angles;
            const int helpers = int(_parallel->nproc2()) - 1;
            if (num_gpu!=1 || helpers<1 || _parameter->_Num_sort!=1 || angles<1) {
                fprintf(stderr,"MD_HYBRID requires one GPU, at least two threads and -t 1\n");
                exit(2);
            }
            // A conservative initial quota. Set an explicit count for short runs.
            cpu_tail = min(angles/8, (angles/96)*helpers);
            if (const char *value=getenv("MD_CPU_ROTATIONS")) {
                char *end=nullptr;
                long requested=strtol(value,&end,10);
                if (end==value || *end || requested<0 || requested>=angles) {
                    fprintf(stderr,"MD_CPU_ROTATIONS must be in [0,%d)\n",angles);
                    exit(2);
                }
                cpu_tail=int(requested);
            }
        }
        rescore_mode = (num_gpu==1 && (_parallel->nproc2()==1 || cpu_tail>=0) && _parameter->_Num_sort==1)
            ? (getenv("MD_RESCORE") ? atoi(getenv("MD_RESCORE")) : 3) : 0;
        if(rescore_mode>=1 && rescore_mode<=3){

          checkCudaErrors(cudaMalloc((void**)&direct_partial,256*sizeof(double)));
          if(rescore_mode==2){
            int g=_parameter->_Num_grid,off=(_Num_fft-g)/2;
            float4 *list=new float4[g*g*g];sparse_count=0;
            for(int i=0;i<g;i++)for(int j=0;j<g;j++)for(int k=0;k<g;k++){
              int id=((i+off)*_Num_fft+j+off)*_Num_fft+k+off;
              float2 a=DeviceIn_host[id];if(a.x==0.f && a.y==0.f)continue;
              float4 item=make_float4(a.x,a.y,0,0);memcpy(&item.z,&id,sizeof(int));list[sparse_count++]=item;
            }
            size_t bytes=sizeof(float4)*(sparse_count?sparse_count:1);
            checkCudaErrors(cudaMalloc((void**)&direct_rec,bytes));
            checkCudaErrors(cudaMemcpy(direct_rec,list,bytes,cudaMemcpyHostToDevice));delete[] list;
            printf("SPARSE COUNT %d of %d\n",sparse_count,g*g*g);
          }else{
          checkCudaErrors(cudaMalloc((void**)&direct_rec,sizeof(float2)*nf3));
          checkCudaErrors(cudaMemcpy(direct_rec,DeviceIn_gpu[0],sizeof(float2)*nf3,cudaMemcpyDeviceToDevice));
          }
        }
        if(getenv("MD_AUDIT_INPUT")){
          FILE *file=fopen("audit_rec.bin","wb");
          if(!file || fwrite(DeviceIn_host,sizeof(float2),nf3,file)!=nf3) abort();
          fclose(file);
        }
        fft3d(theta,0); // [0] means performed on 0th GPU

        const char *device_option=getenv("MD_DEVICE_REC");
        const bool device_rec=num_gpu==1 && (device_option ? atoi(device_option)==1 :
            (_parameter->_Num_sort==1 && (_parallel->nproc2()==1 || cpu_tail>=0)));
        if(device_rec) {
            md_split_receptor<<<(nf3+255)/256,256>>>(int(nf3),DeviceOut_gpu[0],
                                                      _FFT_rec_r_gpu[0],_FFT_rec_i_gpu[0]);
            checkCudaErrors(cudaGetLastError());
            printf("MD_DEVICE_REC=1 host_readback=%d\n",int(_parallel->nproc2()>1));
            if(_parallel->nproc2()==1) return;
            // A mixed team still needs host receptor spectra for the CPU FFT.
        }

        gettimeofday(&et1,NULL);
        checkCudaErrors( cudaMemcpy(DeviceOut_host,DeviceOut_gpu[0],sizeof(float2)*nf3,cudaMemcpyDeviceToHost) );
        gettimeofday(&et2,NULL);
        _cputime->t6_data_transfer_rec += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));

        if(!device_rec || num_grid>_Num_fft/2 || !md_pack_width(_Num_fft))
        for( int i = 0 ; i < nf3 ; i++ ) {
            _FFT_rec_r[i] = cuCrealf(DeviceOut_host[i]);
            _FFT_rec_i[i] = cuCimagf(DeviceOut_host[i]);
        }

        gettimeofday(&et1,NULL);

        if (!device_rec) {
            #pragma omp parallel for num_threads(num_gpu)
            for (int gpu_id=0; gpu_id<num_gpu; ++gpu_id) {
                checkCudaErrors(cudaSetDevice(gpu_id));
                checkCudaErrors(cudaMemcpy(_FFT_rec_r_gpu[gpu_id],_FFT_rec_r,sizeof(float)*nf3,cudaMemcpyHostToDevice));
                checkCudaErrors(cudaMemcpy(_FFT_rec_i_gpu[gpu_id],_FFT_rec_i,sizeof(float)*nf3,cudaMemcpyHostToDevice));
            }
        }
        gettimeofday(&et2,NULL);
        _cputime->t6_data_transfer_rec += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));
#endif
    } else {
        memset(_HostOut, 0.0, sizeof(HostComplex)*nf3);

        for( int i = 0, m = 0 ; i < num_grid ; i++ ) {
            const int ic = _Num_fft*_Num_fft*(i+ndata);

            for( int j = 0 ; j < num_grid ; j++ ) {
                const int jc = ic + _Num_fft*(j+ndata);

                for( int k = 0 ; k < num_grid ; k++ ) {
                    _HostOut[jc+k+ndata][0] = grid_r[m  ];
                    _HostOut[jc+k+ndata][1] = grid_i[m++];
                }
            }
        }

        fft3d(theta,0);

        if(num_grid>_Num_fft/2 || !md_pack_width(_Num_fft)){
            for( int i=0; i<nf3; i++ ){
                _FFT_rec_r[i]=_HostOut[i][0];
                _FFT_rec_i[i]=_HostOut[i][1];
            }
        }
    }
    // Only CPU workers use the packed layout. GPU spectra stay in native order.
    const int n=_Num_fft, w=md_pack_width(n);
    if (_parallel->nproc2()>size_t(num_gpu) && num_grid<=n/2 && w) {
        const float *source=_HostOut[0];
#ifdef MD_GPU_FFT
        if(num_gpu) source=reinterpret_cast<const float*>(DeviceOut_host);
#endif
        // Group adjacent lanes, then stream all X frequencies for each group.
        // Split the complex components while transposing the small blocks.
        const int nt=md_fft_threads();
        #pragma omp parallel for schedule(static) num_threads(nt) if(nt>1)
        for(int block=0;block<n*n;block+=64){
            for(int x=0;x<n;x++){
                for(int k=block;k<block+64;k+=w){
                    const int src=x*n*n+k, dst=k*n+x*w;
                    #pragma omp simd
                    for(int lane=0;lane<w;lane++){
                        _FFT_rec_r[dst+lane]=source[2*(src+lane)];
                        _FFT_rec_i[dst+lane]=source[2*(src+lane)+1];
                    }
                }
            }
        }
    }
}

bool FFTProcess::cpu_correlation(size_t myid2){
    const int n=_Num_fft;
    if(_parameter->_Num_grid>n/2 || !md_can_correlate(n)) return false;
    float *buf=_HostOut[size_t(n)*n*n*myid2];
    if(!md_pack_width(n)) return md_try_correlate(n,buf,_FFT_rec_r,_FFT_rec_i);
    // A conventional convolution cannot consume the transposed spectrum.
    if(!md_try_packed(n,buf,_FFT_rec_r,_FFT_rec_i)) std::abort();
    return true;
}

//============================================================================//
void FFTProcess::ligand_preparation(float *grid_r,float *grid_i, size_t myid2)
//============================================================================//
{
    const int ng1 = _parameter->_Num_grid;
    const int nf2 = _Num_fft * _Num_fft;
    const size_t nf3 = _Num_fft * _Num_fft * _Num_fft;
    const int ndata   = ( _Num_fft - ng1 ) / 2;
   
    HostComplex *const volume = _HostOut + nf3 * myid2;
    if (ng1 > _Num_fft/2 || !md_can_crop(_Num_fft)) {
        // Unsupported lengths and portable Stockham read the entire cube.
        memset(volume, 0, sizeof(HostComplex)*nf3);
    } else {
        // Pruned forward FFTs consume only the central half per axis.
        // Round Y and Z out to complete SIMD tiles, including AVX-512.
        const int x0 = _Num_fft / 4, edge = x0 / 8 * 8;
        const int end = _Num_fft - edge, stop = ndata + ng1;
        if (ndata != edge || stop != end) {
            for (int i = x0; i < _Num_fft - x0; ++i) {
                for (int j = edge; j < end; ++j) {
                    HostComplex *row = volume + i*nf2 + j*_Num_fft;
                    if (i < ndata || i >= stop || j < ndata || j >= stop) {
                        memset(row + edge, 0, sizeof(HostComplex)*(end-edge));
                    } else {
                        memset(row + edge, 0, sizeof(HostComplex)*(ndata-edge));
                        memset(row + stop, 0, sizeof(HostComplex)*(end-stop));
                    }
                }
            }
        }
    }

    for( int i = 0, m = 0 ; i < ng1 ; i++ ) {
        const int ic = nf2*(i+ndata);

        for( int j = 0 ; j < ng1 ; j++ ) {
            int jc = ic + _Num_fft*(j+ndata);
            
            for( size_t k = 0, myijk=nf3*myid2+jc+ndata ; k < ng1 ; k++, myijk++ ) {
                _HostOut[myijk][0] = grid_r[m  ];
                _HostOut[myijk][1] = grid_i[m++];
            }
        }
    }
    
    return;
}

//============================================================================//
void FFTProcess::convolution(size_t myid2)
//============================================================================//
{
    const int nf1 = _Num_fft;
    const int nf2 = nf1*nf1;
    const size_t nf3 = nf1*nf2;

    HostComplex *const buf = _HostOut + nf3 * myid2;
    const float *const rr = _FFT_rec_r, *const ri = _FFT_rec_i;
    #pragma omp simd
    for (size_t i = 0; i < nf3; ++i) {
        const float real = buf[i][0], imag = buf[i][1];
        buf[i][0] = rr[i]*real + ri[i]*imag;
        buf[i][1] = rr[i]*imag - ri[i]*real;
    }

    return;
}

//============================================================================//
void FFTProcess::fft3d(const float &theta, size_t myid2)
//============================================================================//
{   
    const size_t nproc2  = _parallel->nproc2();
    const int num_gpu = _parallel->num_gpu();
    struct timeval et3, et4;

    if(myid2 < num_gpu) {
#ifdef MD_GPU_FFT
        const int nf1 = _Num_fft;
        if(theta<0) mdfft::complex3<false>(nf1,DeviceIn_gpu[myid2],DeviceOut_gpu[myid2]);
        else mdfft::complex3<true>(nf1,DeviceIn_gpu[myid2],DeviceOut_gpu[myid2]);
#endif
    } else {
        gettimeofday(&et3,NULL);
        size_t base=size_t(_Num_fft)*_Num_fft*_Num_fft*myid2;
        // Both host forward inputs are centered and zero outside the spatial grid.
        bool crop=theta<0 && _parameter->_Num_grid<=_Num_fft/2;
        if(!md_try_fft(_Num_fft,_HostOut[base],_HostOut[base],theta>=0,crop))
            mdhost::transform(_Num_fft,_HostOut+base,_HostOut+base,theta>=0);
        gettimeofday(&et4,NULL);
        //printf(" [FFT(host),%s] %10.5f\n\n",((theta<0.0)?"Forward":"Inverse"),(et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6)));
    }

    return;
}

//============================================================================//
void FFTProcess::score_sort(size_t myid2)
//============================================================================//
{
    const int num_sort  = _parameter->_Num_sort;
    const int nf2 = _Num_fft * _Num_fft;
    const int nf3 = _Num_fft * _Num_fft * _Num_fft;
    float temp_top_score;
    int temp_top_index;

    for( int i = 0 ; i < num_sort ; i++ ) {
        _Select[myid2][i].score = -99999.0;
    }

    HostComplex *fftout;
    fftout = _HostOut;
    
    if(num_sort!=1) {
        for( size_t i = 0,myi= nf3*myid2 ; i < nf3 ; i++,myi++ ) {
            const float raw = fftout[myi][0] / nf3;
            if( raw < _Select[myid2][num_sort-1].score) continue;
            for( int j = 0 ; j < num_sort ; j++ ) {
                if( raw > _Select[myid2][j].score ) {
                    for( int k = num_sort-1 ; k > j ; k-- ) {
                        _Select[myid2][k] = _Select[myid2][k-1];
                    }
                    _Select[myid2][j].score    = raw;
                    _Select[myid2][j].index[1] = i / nf2;
                    _Select[myid2][j].index[2] = (i / _Num_fft) % _Num_fft;
                    _Select[myid2][j].index[3] = i % _Num_fft;
                    break;
                }
            }
        }
    } else { // num_sort = 1, take only 1 score per angle
        temp_top_score = 0.0;
        temp_top_index = 0;
        // Keep the previous zero floor and the first index on ties. Reduce
        // blocks independently, then search just the winning cache-sized block.
        const HostComplex *const scores = fftout + size_t(nf3) * myid2;
        const int block = 1024;
        int best_block = 0;
        for (int begin = 0; begin < nf3; begin += block) {
            const int end = min(nf3, begin + block);
            float best = 0.0f;
            #pragma omp simd reduction(max:best)
            for (int i = begin; i < end; ++i) {
                const float raw = scores[i][0];
                best = raw > best ? raw : best;
            }
            if (best > temp_top_score) {
                temp_top_score = best;
                best_block = begin;
            }
        }
        if (temp_top_score > 0.0f) {
            const int end = min(nf3, best_block + block);
            for (int i = best_block; i < end; ++i)
                if (scores[i][0] == temp_top_score) { temp_top_index = i; break; }
        }
        _Select[myid2][0].score    = temp_top_score / nf3;
        _Select[myid2][0].index[1] = temp_top_index / nf2;
        _Select[myid2][0].index[2] = (temp_top_index / _Num_fft) % _Num_fft;
        _Select[myid2][0].index[3] = temp_top_index % _Num_fft;
    }

    for( int i = 0 ; i < num_sort ; i++ ) {
        //printf(" top %d %f\n",i,_Select[myid2][i].score);
        _Select[myid2][i].index[0] = _Current_rot_angle_num[myid2];
    }

    for( int i = 0 ; i < num_sort ; i++ ) {
        _Top[_Current_rot_angle_num[myid2]*num_sort+i] = _Select[myid2][i];
    }

    return;
}


//============================================================================//
bool ascending_struct(const SortScore &s1,const SortScore &s2)  // for sort
//============================================================================//
{
    return s1.score > s2.score;
}

//============================================================================//
void FFTProcess::sort_index(float *fwork,int *iwork)
//============================================================================//
{
    const int     no  = _parameter->_Num_output;
    const int     nt  = (_Top.size() < no) ? _Top.size() : no;

#ifdef MD_GPU_FFT
    if (rotation_results) {
        // GPU IDs form a prefix. Leave the CPU-owned suffix in _Top intact.
        const int count = _parameter->_Num_rot_angles - max(0,cpu_tail);
        vector<RotationResult> results(count);
        checkCudaErrors(cudaSetDevice(0));
        checkCudaErrors(cudaMemcpy(&results[0], rotation_results, count * sizeof(RotationResult),
                                   cudaMemcpyDeviceToHost));
        checkCudaErrors(cudaFree(rotation_results));
        rotation_results = NULL;
        if(planes) {checkCudaErrors(cudaFree(planes));planes=nullptr;}
        if (packed_receptor) {
            checkCudaErrors(cudaFree(packed_receptor));
            packed_receptor = NULL;
        }
        if (inverse_input) {
            if(direct_rec){checkCudaErrors(cudaFree(direct_rec));checkCudaErrors(cudaFree(direct_partial));direct_rec=NULL;direct_partial=NULL;}
        checkCudaErrors(cudaFree(inverse_input));
            inverse_input = NULL;
        }
        const int plane = _Num_fft * _Num_fft;
        for (int angle = 0; angle < count; ++angle) {
            int index = results[angle].index;
            float score = results[angle].score;
            // Preserve the existing single-candidate host selection and sentinels.
            if (index < 0 || index / plane >= _Num_fft) {
                fprintf(stderr,"Invalid GPU peak index %d at angle %d\n",index,angle);
                exit(2);
            }
            if (!(score > -999999.0f)) {
                score = -999999.0f;
                index = -999999;
            }
            _Top[angle].score = score;
            _Top[angle].index[0] = angle;
            _Top[angle].index[1] = index / plane;
            _Top[angle].index[2] = (index / _Num_fft) % _Num_fft;
            _Top[angle].index[3] = index % _Num_fft;
        }
    }
#endif

    // Optional validation-only dump before sorting. Nine significant digits
    // preserve float scores that the normal output rounds to two decimals.
    const char *validation_path = getenv("MEGADOCK_VALIDATION_DUMP");
    if(validation_path && validation_path[0]) {
        FILE *dump = fopen(validation_path, "w");
        if(!dump) { perror("MEGADOCK_VALIDATION_DUMP"); exit(1); }
        fprintf(dump, "angle,ix,iy,iz,score\n");
        const int count = _parameter->_Num_rot_angles * _parameter->_Num_sort;
        for(int i = 0; i < count; ++i) {
            const SortScore &p = _Top[i];
            fprintf(dump, "%d,%d,%d,%d,%.9g\n", p.index[0], p.index[1],
                    p.index[2], p.index[3], p.score);
        }
        if(fclose(dump) != 0) { perror("MEGADOCK_VALIDATION_DUMP"); exit(1); }
    }

    partial_sort(_Top.begin(),_Top.begin()+nt,_Top.end(),
                 ascending_struct);

    return;
}

//============================================================================//
void FFTProcess::top_score_clean()
//============================================================================//
{
    const int     num_sort  = _parameter->_Num_sort;
    const int     num_angle  = _parameter->_Num_rot_angles;
    const int     no  = _parameter->_Num_output;
    int   num_toprank;

    num_toprank = num_angle * num_sort;
    if( no > num_toprank ) num_toprank = no;

    for( int j = 0 ; j < num_toprank ; j++ ) {
        _Top[j].score = 0.0;
    }

    return;
}

#ifdef MD_GPU_FFT
// Match md_direct on the winning translation. The retained host receptor
// is padded, whereas the CPU ligand is held in its original compact cube.
void FFTProcess::hybrid_rescore(int angle, const float *lr, const float *li) {
    if(!direct_rec) return;
    SortScore &winner=_Top[angle];
    const int n=_Num_fft, g=_parameter->_Num_grid, off=(n-g)/2;
    int x=winner.index[1], y=winner.index[2], z=winner.index[3];
    if(x>=n/2) x-=n;
    if(y>=n/2) y-=n;
    if(z>=n/2) z-=n;
    const int lo=max(0,-z), hi=g-max(0,z);
    double sum=0.;
    for(int i=max(0,-x);i<g-max(0,x);++i) {
        for(int j=max(0,-y);j<g-max(0,y);++j) {
            const int rec=((i+off)*n+j+off)*n+off;
            const int lig=((i+x)*g+j+y)*g+z;
            #pragma omp simd reduction(+:sum)
            for(int k=lo;k<hi;++k) {
                const float2 a=DeviceIn_host[rec+k];
                sum+=double(a.x)*lr[lig+k]+double(a.y)*li[lig+k];
            }
        }
    }
    winner.score=float(sum);
}

void FFTProcess::begin_rotation_results() {
    if (_parallel->num_gpu() == 1 && (_parallel->nproc2() == 1 || cpu_tail>=0) &&
        _parameter->_Num_sort == 1 && _parameter->_Num_rot_angles > 0) {
        checkCudaErrors(cudaSetDevice(0));
        checkCudaErrors(cudaMalloc((void **)&rotation_results,
                                   sizeof(RotationResult) * (_parameter->_Num_rot_angles-max(0,cpu_tail))));
        const int n = _Num_fft;
        gpu_mask=md_gpu::select(n);
        printf("MD_GPU_MASK=%u\n",gpu_mask);
        const char *reset=getenv("MD_RESET");
        // Only select kernels for which all stages have the same layout.
        if(!getenv("MEGADOCK_FFT_DIAGNOSTICS") && !getenv("MD_AUDIT_INPUT")) {
            switch(n){
                case 80: case 96: case 112: xmode=7;break;
                case 128: xmode=3;break;
                case 120: case 144: case 160: case 176: case 192: case 224: case 256: xmode=9;break;
                case 288:case 320:case 352:case 384:case 400:case 448:case 480:case 512:
                    xmode=_parameter->_Num_grid<=0 || _parameter->_Num_grid>n/2 || (getenv("MD_WIDE_X") && atoi(getenv("MD_WIDE_X"))==0)?0:20;break;
                default: xmode=0;break;
            }
        }
        tune_mode = n==80 ? 4 : 5;
        reset_on_pack=reset && atoi(reset)==1 && !getenv("MEGADOCK_FFT_DIAGNOSTICS");
        if(reset_on_pack) {
            const size_t g=_parameter->_Num_grid;
            const size_t bytes=sizeof(float)*g*g*g;
            checkCudaErrors(cudaMemsetAsync(grid_r_gpu[0],0,bytes));
            checkCudaErrors(cudaMemsetAsync(grid_i_gpu[0],0,bytes));
        }
        printf("Tuning mode=%d reset=%d\n",tune_mode,int(reset_on_pack));
        const int half_count = n * n * (n / 2 + 1);
        checkCudaErrors(cudaMalloc((void **)&packed_receptor, sizeof(float4) * half_count));
        pack_receptor<<<(half_count+255)/256,256>>>(n, half_count, _FFT_rec_r_gpu[0],
                                                    _FFT_rec_i_gpu[0], packed_receptor);
        checkCudaErrors(cudaGetLastError());
        printf("GPU receptor spectrum: packed\n");
        checkCudaErrors(cudaMalloc((void **)&inverse_input, sizeof(float2) * half_count));
        checkCudaErrors(cudaMemsetAsync(DeviceIn_gpu[0], 0, sizeof(float2) * n * n * n));
        printf("GPU forward padding: persistent\n");
        printf("Experiment prune=%d projection=%d items=%d\n", MEGADOCK_PRUNE, MEGADOCK_SPECIALIZE, MEGADOCK_ITEMS);
        use_zmax=xmode!=0 && xmode!=20;
        split_yz=use_zmax?4:0;
        fft_variant=use_zmax?md_gpu::fft_variant_for(n):0;
        if(reset_on_pack || rescore_mode!=3 || !direct_rec || _parameter->_Num_grid>n/2)
            fft_variant &= ~256u;
        if(((fft_variant>>6)&3)>=2) md_gpu::prepare_z6(n);
        printf("MD_FFT_VARIANT=%u\n",fft_variant);
        int en=int(use_zmax), major=0;
        checkCudaErrors(cudaMemcpyToSymbol(md_z_enabled,&en,sizeof(int)));
        checkCudaErrors(cudaMemcpyToSymbol(md_ymajor,&major,sizeof(int)));
        if(use_zmax){
            checkCudaErrors(cudaMalloc((void **)&planes,sizeof(float2)*n*n*n));
            checkCudaErrors(cudaMemsetAsync(planes,0,sizeof(float2)*n*n*n));
        }
        printf("MDFFT N=%d X=%d Y=%d\n",n,xmode,use_zmax?((n==80 || n==176 || n>192 || (n>=128 && (gpu_mask & md_gpu::narrow_y)))?16:32):0);
        printf("GPU rotation results: deferred\n");
    }
}

class MegadockGpuProfile {
    cudaEvent_t events[8];
    bool active;
    int angle,count;
    const char *path;
public:
    MegadockGpuProfile(int a,int c,int angles,int gpu):angle(a),count(c) {
        path=getenv("MEGADOCK_CUDA_PROFILE");
        active=path&&path[0]&&gpu==0&&(angles<128||(a>=64&&a<320));
        if(active) {
            for(int i=0;i<8;++i)checkCudaErrors(cudaEventCreate(&events[i]));
            mark(0);
        }
    }
    void mark(int i) { if(active)checkCudaErrors(cudaEventRecord(events[i],0)); }
    void finish() {
        if(!active)return;
        mark(7);checkCudaErrors(cudaEventSynchronize(events[7]));
        FILE *f=fopen(path,"a");if(!f){perror(path);exit(1);}
        fprintf(f,"%d,%d",angle,count);
        for(int i=0;i<7;++i) {
            float ms;checkCudaErrors(cudaEventElapsedTime(&ms,events[i],events[i+1]));
            fprintf(f,",%.9g",ms);
        }
        fprintf(f,"\n");fclose(f);
    }
    ~MegadockGpuProfile() { if(active)for(int i=0;i<8;++i)checkCudaErrors(cudaEventDestroy(events[i])); }
};

//============================================================================//
void FFTProcess::cuda_fft(float *grid_r,float *grid_i,float *grid_coord,float *atom_coord_rotated,float *theta, size_t myid2)
//============================================================================//
{
    const int nf1 = _Num_fft;
    const int nf2 = nf1 * nf1;
    const size_t nf3 = nf2 * nf1;

    const int num_sort = _parameter->_Num_sort;
    const int na = _ligand->num_atoms();
    const bool use_real_inverse = MEGADOCK_TUNE_C2R;
    const int diagnostic_angle = _Current_rot_angle_num[myid2];
    const bool dump_diagnostics = megadock_diagnostic_angle(diagnostic_angle);

    struct timeval et1, et2;
    struct timeval et3, et4;
    if(myid2==0) gettimeofday(&et1,NULL);

    float temp_top_score = -999999.0;
    int temp_top_index = -999999;

    const int nThreads = NUM_THREADS;
    const int nBlocks_nf3 = (nf3 + (nThreads-1)) / nThreads;
    if(nBlocks_nf3 * nThreads < nf3) {
        printf(" nf3:%zu, nBlocks_nf3:%d, nThreads:%d , nf3=nBlocks_nf3*nThreads\n",nf3,nBlocks_nf3,nThreads);
        fprintf(stderr, " [ERROR] too large FFT size. nf3:%zu, nBlocks_nf3:%d\n", nf3, nBlocks_nf3);
        exit(1);
    }

    cudaSetDevice(myid2);
    MegadockGpuProfile profile(diagnostic_angle,1,_parameter->_Num_rot_angles,myid2);

    ligand_voxelization_on_gpu(theta,myid2);
    static const bool audit=getenv("MD_AUDIT_INPUT")!=NULL;
    if(audit && diagnostic_angle<4 && myid2==0){
        char name[64];snprintf(name,sizeof(name),"audit_lig_%d.bin",diagnostic_angle);
        FILE *file=fopen(name,"wb");
        void *copy=malloc(sizeof(float2)*nf3);if(!file || !copy)abort();
        checkCudaErrors(cudaMemcpy(copy,DeviceIn_gpu[myid2],sizeof(float2)*nf3,cudaMemcpyDeviceToHost));
        if(fwrite(copy,sizeof(float2),nf3,file)!=nf3)abort();
        fclose(file);free(copy);
    }
    profile.mark(1);
    MEGADOCK_GPU_STAGE_WAIT();

    if(myid2==0) gettimeofday(&et2,NULL);
    if(myid2==0) _cputime->t3_1_ligand_voxelization += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));
    if(myid2==0) gettimeofday(&et1,NULL);

    const unsigned x6_mode=fft_variant&3u;
    const unsigned fy6=(fft_variant>>2)&3u, iy6=(fft_variant>>4)&3u;
    const unsigned iz6=(fft_variant>>6)&3u;
    const bool read_grid=(fft_variant&256u)!=0;
    const bool wide=xmode==20;
    const bool plane80=use_zmax && nf1==80 && (gpu_mask & md_gpu::plane80);
    const bool peak_wide=wide && (gpu_mask & md_gpu::wide_peak);
    const bool pair=(gpu_mask & md_gpu::paired_x);
    const bool compact=(gpu_mask & md_gpu::compact_x);
    const bool fast_y=(gpu_mask & md_gpu::forward_y);
    if(wide){
        mdfft::wide_dispatch(0,nf1,DeviceIn_gpu[0],DeviceOut_gpu[0],inverse_input,packed_receptor);
        profile.mark(2);
        mdfft::wide_dispatch(1,nf1,DeviceIn_gpu[0],DeviceOut_gpu[0],inverse_input,packed_receptor);
    } else if(use_zmax){
        const int n=nf1, m=n/2;
        float2 *tmp=planes+m*n*n;
        float2 *full=read_grid?nullptr:DeviceIn_gpu[0];
        if(n>=128 && (gpu_mask & md_gpu::forward_z))
            md_gpu::register_z_dispatch(n,tmp+(m/2)*m*n,_parameter->_Num_grid,grid_r_gpu[0],grid_i_gpu[0],full,reset_on_pack);
        else run_zf<true>(n,planes,tmp+(m/2)*m*n,_parameter->_Num_grid,grid_r_gpu[0],grid_i_gpu[0],full,reset_on_pack);
        float2 *freq=DeviceOut_gpu[0]+(m/2)*n*n;
        if(fy6) md_gpu::launch_y6<true>(n,fy6,tmp,freq);
        else if (fast_y && n==80) md_gpu::pruned_y<10,8,16><<<200,160>>>(tmp,freq);
        else if (fast_y && n==128) md_gpu::pruned_y<16,8,16><<<512,256>>>(tmp,freq);
        else if(fast_y && n==144) md_gpu::pruned_y<12,12,16><<<648,192>>>(tmp,freq);
        else if(fast_y && n==160) md_gpu::pruned_y<16,10,16><<<800,256>>>(tmp,freq);
        else if(fast_y && n==176) md_gpu::pruned_y<16,11,16><<<968,256>>>(tmp,freq);
        else if(fast_y && n==192) md_gpu::pruned_y<16,12,16><<<1152,256>>>(tmp,freq);
        else if(fast_y && n==224) md_gpu::pruned_y<16,14,16><<<1568,256>>>(tmp,freq);
        else if(fast_y && n==256) md_gpu::pruned_y<16,16,16><<<2048,256>>>(tmp,freq);
        else md_forward_launch(n,tmp,freq);
        checkCudaErrors(cudaGetLastError());
        profile.mark(2);
        float2 *xs=DeviceOut_gpu[0];
        // X transform, receptor product and inverse X share a single launch.
        if (x6_mode==1 && n==128) md_gpu::x6_launch<16,8>(xs,packed_receptor,inverse_input);
        else if (x6_mode==1 && n==144) md_gpu::x6_launch<12,12>(xs,packed_receptor,inverse_input);
        else if (x6_mode==2 && n==144) md_gpu::x6_launch<12,12,true>(xs,packed_receptor,inverse_input);
        else if (x6_mode==1 && n==160) md_gpu::x6_launch<16,10>(xs,packed_receptor,inverse_input);
        else if (x6_mode==2 && n==160) md_gpu::x6_launch<16,10,true>(xs,packed_receptor,inverse_input);
        else if (x6_mode==1 && n==176) md_gpu::x6_launch<16,11>(xs,packed_receptor,inverse_input);
        else if (x6_mode==1 && n==192) md_gpu::x6_launch<16,12>(xs,packed_receptor,inverse_input);
        else if (x6_mode==2 && n==192) md_gpu::x6_launch<16,12,true>(xs,packed_receptor,inverse_input);
        else if (x6_mode==1 && n==224) md_gpu::x6_launch<16,14>(xs,packed_receptor,inverse_input);
        else if (x6_mode==1 && n==256) md_gpu::x6_launch<16,16>(xs,packed_receptor,inverse_input);
        else if (x6_mode==2 && n==256) md_gpu::x6_launch<16,16,true>(xs,packed_receptor,inverse_input);
        else if(pair && n==80) md_gpu::paired_launch<10,8>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==128) md_gpu::paired_launch<16,8>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==144) md_gpu::paired_launch<12,12>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==160) md_gpu::paired_launch<16,10>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==176) md_gpu::paired_launch<16,11>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==192) md_gpu::paired_launch<16,12>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==224) md_gpu::paired_launch<16,14>(compact,xs,packed_receptor,inverse_input);
        else if(pair && n==256) md_gpu::paired_launch<16,16>(compact,xs,packed_receptor,inverse_input);
        else if(xmode==9) run_mixed(n,xs,inverse_input,packed_receptor);
        else if(xmode==7) run_rx16(n,xs,inverse_input,packed_receptor);
        else full128<<<1040,256>>>(xs,inverse_input,packed_receptor);
        checkCudaErrors(cudaGetLastError());
    } else {
        mdfft::complex3<false>(nf1,DeviceIn_gpu[myid2],DeviceOut_gpu[myid2]);
        profile.mark(2);
    }
    MEGADOCK_GPU_STAGE_WAIT();

    if(myid2==0) gettimeofday(&et2,NULL);
    if(myid2==0) _cputime->t3_2_fftprocess_ligand_fft += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));
    profile.mark(3);
    if(dump_diagnostics) {
        if (inverse_input)
            megadock_dump_device("post_forward_input", diagnostic_angle, myid2, DeviceIn_gpu[myid2], sizeof(float2)*nf3);
        megadock_dump_device("rec_r", diagnostic_angle, myid2, _FFT_rec_r_gpu[myid2], sizeof(float)*nf3);
        megadock_dump_device("rec_i", diagnostic_angle, myid2, _FFT_rec_i_gpu[myid2], sizeof(float)*nf3);
        megadock_dump_device("ligand", diagnostic_angle, myid2, DeviceOut_gpu[myid2], sizeof(float2)*nf3);
    }

    if(myid2==0) gettimeofday(&et1,NULL);
    float2 *half_input = inverse_input ? inverse_input : DeviceIn_gpu[myid2];
    {
        const int half_count = nf1 * nf1 * (nf1 / 2 + 1);
        const int half_blocks = (half_count + nThreads - 1) / nThreads;
        // Build only the Hermitian half-spectrum of the desired real score.
        if (packed_receptor) {
            if(!use_zmax && !wide) project_packed_receptor<0><<<half_blocks,nThreads>>>(nf1,half_count,packed_receptor,
                                                                    DeviceOut_gpu[myid2],half_input);
        } else
        convolution_hermitian_half<<<half_blocks, nThreads>>>(
            nf1, _FFT_rec_r_gpu[myid2], _FFT_rec_i_gpu[myid2],
            DeviceOut_gpu[myid2], half_input);
    }

    MEGADOCK_GPU_STAGE_WAIT();

    if(myid2==0) gettimeofday(&et2,NULL);
    if(myid2==0) _cputime->t3_3_fftprocess_convolution += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));
    if(myid2==0) gettimeofday(&et1,NULL);

    profile.mark(4);
    if(wide){
        mdfft::wide_dispatch(2,nf1,DeviceIn_gpu[0],DeviceOut_gpu[0],inverse_input,packed_receptor,
                             peak_wide?top_score_gpu[0]:nullptr,peak_wide?top_index_gpu[0]:nullptr);
    } else if(plane80){
        z80_fused<<<80,640>>>(half_input,top_score_gpu[0],top_index_gpu[0]);
    }else if(use_zmax){
        if(iy6) md_gpu::launch_y6<false>(nf1,iy6,half_input,DeviceOut_gpu[myid2]);
        else if(nf1==176)iy_stage<16,11,16><<<979,256>>>(half_input,DeviceOut_gpu[myid2]);
        else if(nf1==224)iy_stage<16,14,16><<<1582,256>>>(half_input,DeviceOut_gpu[myid2]);
        else if(nf1==256)iy_stage<16,16,16><<<2064,256>>>(half_input,DeviceOut_gpu[myid2]);
        else if(nf1==80 || (nf1>=128 && (gpu_mask & md_gpu::narrow_y)))iy_dispatch<16>(nf1,half_input,DeviceOut_gpu[myid2]);
        else iy_dispatch<32>(nf1,half_input,DeviceOut_gpu[myid2]);
        checkCudaErrors(cudaGetLastError());
    } else if(use_real_inverse) {
        mdfft::real3(nf1,half_input,DeviceOut_gpu[myid2]);
    } else {
        mdfft::complex3<true>(nf1,DeviceIn_gpu[myid2],DeviceOut_gpu[myid2]);
    }
    //*
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et2,NULL);
    if(myid2==0) _cputime->t3_4_fftprocess_fft_inverse += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));
    profile.mark(5);
    if(dump_diagnostics) {
        megadock_dump_device(use_real_inverse ? "inverse_real" : "inverse_complex",
            diagnostic_angle, myid2, DeviceOut_gpu[myid2],
            (use_real_inverse ? sizeof(float) : sizeof(float2))*nf3);
    }
    if(myid2==0) gettimeofday(&et1,NULL);

    // Search max score translation position from DeviceOut_gpu[nf3]

    //printf(" t=%d per angle\n",num_sort);

    for( int i = 0 ; i < num_sort ; i++ ) {
        _Select[myid2][i].score = -99999.0;
    }

    int num_candidates = nBlocks_nf3;
    int result_offset = 0;
    if(num_sort == 1) {
        // One extra device slot holds the final pair; never overwrite inputs
        // while another block could still read them.
        int reduction_blocks=nBlocks_nf3;
        if(use_real_inverse) {
            if(peak_wide) reduction_blocks=nf2/(nf1>320?8:16);
            else if(plane80) reduction_blocks=80;
            else if(use_zmax && iz6) reduction_blocks=md_gpu::z6_launch(nf1,iz6,DeviceOut_gpu[myid2],
                top_score_gpu[myid2],top_index_gpu[myid2]);
            else if(use_zmax) reduction_blocks=zlaunch(nf1,DeviceOut_gpu[myid2],
                top_score_gpu[myid2],top_index_gpu[myid2],gpu_mask & md_gpu::radix_z);
            else reduction_blocks=tuned_launch(tune_mode,
                nf3,reinterpret_cast<const float*>(DeviceOut_gpu[myid2]),
                top_score_gpu[myid2],top_index_gpu[myid2]);
        } else {
            max_pos_block_stable<<<nBlocks_nf3, nThreads>>>(
                nf3, DeviceOut_gpu[myid2], top_score_gpu[myid2], top_index_gpu[myid2]);
        }
        checkCudaErrors(cudaGetLastError());
        float *score_out = top_score_gpu[myid2] + nBlocks_nf3;
        int *index_out = top_index_gpu[myid2] + nBlocks_nf3;
        if (rotation_results) {
            score_out = &rotation_results[diagnostic_angle].score;
            index_out = &rotation_results[diagnostic_angle].index;
        }
        max_pos_finalize_shuffle<<<1,nThreads>>>(
            reduction_blocks,top_score_gpu[myid2],top_index_gpu[myid2],
            score_out,index_out);
        num_candidates = 1;
        result_offset = nBlocks_nf3;
        if(direct_rec){
          if(!rotation_results || !inverse_input)abort();
          if(read_grid) md_grid_direct<<<256,256>>>(nf1,_parameter->_Num_grid,index_out,direct_rec,grid_r_gpu[0],grid_i_gpu[0],direct_partial);
          else if(rescore_mode==2)md_sparse<<<256,256>>>(nf1,sparse_count,index_out,(const float4*)direct_rec,DeviceIn_gpu[myid2],direct_partial);
          else if(rescore_mode==3) md_direct<true><<<256,256>>>(nf1,_parameter->_Num_grid,index_out,direct_rec,DeviceIn_gpu[myid2],direct_partial);
          else md_direct<false><<<256,256>>>(nf1,_parameter->_Num_grid,index_out,direct_rec,DeviceIn_gpu[myid2],direct_partial);
          md_finish<<<1,256>>>(direct_partial,score_out);
          checkCudaErrors(cudaGetLastError());
          if(diagnostic_angle==0)printf("DIRECT FP64 OK\n");
        }
    } else
    {
        // Preserve the legacy policy: one maximum per block, followed by
        // the existing host top-t insertion. Both tuned FFT paths now use the
        // same deterministic smallest-index tie rule within each block.
        if(use_real_inverse) {
            max_pos_real_block_stable<<<nBlocks_nf3, nThreads>>>(
                nf3, reinterpret_cast<const float *>(DeviceOut_gpu[myid2]),
                top_score_gpu[myid2], top_index_gpu[myid2]);
        } else {
            max_pos_block_stable<<<nBlocks_nf3, nThreads>>>(
                nf3, DeviceOut_gpu[myid2], top_score_gpu[myid2], top_index_gpu[myid2]);
        }
    }
    MEGADOCK_GPU_STAGE_WAIT();

    profile.mark(6);
    if (rotation_results) {
        profile.finish();
        return;
    }
    if(myid2==0) gettimeofday(&et3,NULL);
    checkCudaErrors( cudaMemcpy(top_score_host[myid2],top_score_gpu[myid2] + result_offset,sizeof(float)*num_candidates,cudaMemcpyDeviceToHost) );
    checkCudaErrors( cudaMemcpy(top_index_host[myid2],top_index_gpu[myid2] + result_offset,sizeof(int)*num_candidates,cudaMemcpyDeviceToHost) );
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t6_data_transfer_in_loop += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));
    MEGADOCK_GPU_STAGE_WAIT();

    profile.finish();
    if(num_sort!=1) {
        for(int i=0; i<num_candidates; i++) {
            if(top_index_host[myid2][i]<0 || top_index_host[myid2][i]/nf2>=nf1) continue;
            const float raw = top_score_host[myid2][i];
            if( raw < _Select[myid2][num_sort-1].score) continue;
            for( int j = 0 ; j < num_sort ; j++ ) {
                if( raw > _Select[myid2][j].score ) {
                    for( int k = num_sort-1 ; k > j ; k-- ) {
                        _Select[myid2][k] = _Select[myid2][k-1];
                    }
                    const int index = top_index_host[myid2][i];
                    _Select[myid2][j].score    = raw;
                    _Select[myid2][j].index[1] = index / nf2;
                    _Select[myid2][j].index[2] = (index / _Num_fft) % _Num_fft;
                    _Select[myid2][j].index[3] = index % _Num_fft;
                    break;
                }
            }
        }

    } else { // num_sort = 1, select only 1 score per 1 ligand angle
        for(int i=0; i<num_candidates; i++) {
            if(top_index_host[myid2][i]<0 || top_index_host[myid2][i]/nf2>=nf1) continue;
            if(temp_top_score < top_score_host[myid2][i]) {
                temp_top_score = top_score_host[myid2][i];
                temp_top_index = top_index_host[myid2][i];
            }
        }

        //printf("  m:%f\n\n",temp_top_score);
        //printf("%g (%d) [%d %d %d]\n", temp_top_score, _p, temp_top_index/(n*n),(temp_top_index/n)%n, temp_top_index%n );
        //printf("<%d> %g (%d/%d) %d\n", nBlocks,temp_top_score, temp_top_index, nf3, temp_top_index/nf2);

        _Select[myid2][0].score    = temp_top_score;
        _Select[myid2][0].index[1] = temp_top_index / nf2;
        _Select[myid2][0].index[2] = (temp_top_index / nf1) % nf1;
        _Select[myid2][0].index[3] = temp_top_index % nf1;
        /* / DEBUG
        printf("TEST,  %d\n", _Select[myid2][0].index[1]);
        if ( _Select[myid2][0].index[1] > nf1 ){
            printf(" error, %d\n", _Select[myid2][0].index[1]);
            }*/

    }

    //*** score_sort ***********************************************************

    for( int i = 0 ; i < num_sort ; i++ ) {
        _Select[myid2][i].index[0] = _Current_rot_angle_num[myid2];
        _Top[_Current_rot_angle_num[myid2]*num_sort+i] = _Select[myid2][i];
    }

    //size_t devmem_use, devmem_free, devmem_total;
    //cudaMemGetInfo(&devmem_free, &devmem_total);
    //devmem_use = devmem_total - devmem_free;
    //printf(" [GPU (%d) memory] Use : %10u (%4.1f%%), Free : %10u (%4.1f%%), Total : %10u\n",myid2,devmem_use,(float)(100*devmem_use/devmem_total), devmem_free, (float)(100*devmem_free/devmem_total), devmem_total);


    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et2,NULL);
    if(myid2==0) _cputime->t3_5_fftprocess_score_sort += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));

    return;
}


//============================================================================//
void FFTProcess::ligand_voxelization_on_gpu(float *theta, size_t myid2)
//============================================================================//
{
    const int ng1 = _parameter->_Num_grid;
    const int ng3 = ng1 * ng1 * ng1;
    const int nf1 = _Num_fft;
    const int nf2 = nf1 * nf1;
    const size_t nf3 = nf2 * nf1;

    const float delta = 1.0;
    const float surface = 1.0;
    const float grid_width = _parameter->grid_width;

    const int na = _ligand->num_atoms();
    const int distance_span=MEGADOCK_LOCAL_DISTANCE?megadock_local_span(ng1,_parameter->grid_width):ng1;


    struct timeval et3, et4;

    const int nThreads = NUM_THREADS;
    const int nBlocks_na = (na + (nThreads-1)) / nThreads;

    const int nBlocks_ng3 = (ng3 + (nThreads-1)) / nThreads;
    const int nBlocks_nf3 = (nf3 + (nThreads-1)) / nThreads;
    const int nBlocks_atoms = nBlocks_na;
    if(nBlocks_nf3 * nThreads < nf3) {
        printf(" nf3:%zu, nBlocks_nf3:%d, nThreads:%d , nf3=nBlocks_nf3*nThreads\n",nf3,nBlocks_nf3,nThreads);
        fprintf(stderr, " [ERROR] too large FFT size. nf3:%zu, nBlocks_nf3:%d\n", nf3, nBlocks_nf3);
        exit(1);
    }

    //*
    //transfer ligand angle & calc xd,yd,zd,atom_coord_rotated
    if(myid2==0) gettimeofday(&et3,NULL);

    lig_prepare_local_warp<<<(na*32+255)/256,256>>>(na,ng1,distance_span,grid_width,
        theta[0],theta[1],theta[2],atom_coord_orig_gpu[myid2],mole_center_coord_gpu[myid2],
        atom_coord_rotated_gpu[myid2],grid_coord_gpu[myid2],xd_gpu[myid2],yd_gpu[myid2],zd_gpu[myid2]);
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_1_ligvoxgpu_copy_htod += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    //grid[] initialize
    if(myid2==0) gettimeofday(&et3,NULL);
    if(!reset_on_pack) lig_vox_init_grid<<<nBlocks_ng3, nThreads>>>(ng3,grid_r_gpu[myid2],grid_i_gpu[myid2]);
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_2_ligvoxgpu_kernel_init += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    //atom fill(core)
    if(myid2==0) gettimeofday(&et3,NULL);
    lig_vox_fill_local<<<(na*(MEGADOCK_WARP_FILL?32:1)+255)/256,256>>>(
        ng1,na,distance_span,delta,radius_core2_gpu[myid2],xd_gpu[myid2],yd_gpu[myid2],zd_gpu[myid2],
        atom_coord_rotated_gpu[myid2],grid_r_gpu[myid2],grid_width,MEGADOCK_WARP_FILL);
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_3_ligvoxgpu_kernel_fill_core += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    //surface cutting
    if(myid2==0) gettimeofday(&et3,NULL);
    lig_vox_surface_cut_CtoT<<<nBlocks_ng3, nThreads>>>(ng1,delta,grid_r_gpu[myid2]);
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_4_ligvoxgpu_kernel_cut_surf += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    //atom fill(surf)
    if(myid2==0) gettimeofday(&et3,NULL);
    lig_vox_fill_local<<<(na*(MEGADOCK_WARP_FILL?32:1)+255)/256,256>>>(
        ng1,na,distance_span,surface,radius_surf2_gpu[myid2],xd_gpu[myid2],yd_gpu[myid2],zd_gpu[myid2],
        atom_coord_rotated_gpu[myid2],grid_r_gpu[myid2],grid_width,MEGADOCK_WARP_FILL);
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_5_ligvoxgpu_kernel_fill_surf += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    //electro
    if(myid2==0) gettimeofday(&et3,NULL);

    if(_parameter->lig_elec_serial_flag == 0) {
        lig_vox_elec<<<nBlocks_atoms, nThreads>>>(ng1, na, grid_width, _Charge_gpu[myid2], atom_coord_rotated_gpu[myid2], grid_i_gpu[myid2]);
    } else {
        lig_vox_elec_serial<<<nBlocks_ng3, nThreads>>>(ng1, na, grid_width, _Charge_gpu[myid2], atom_coord_rotated_gpu[myid2], grid_i_gpu[myid2]);
    }

    /*
    float *tem_grid;
    const int ng2=ng1*ng1;
    tem_grid = new float[ng3];
    checkCudaErrors( cudaMemcpy(tem_grid, grid_i_gpu[myid2], sizeof(float)*ng3, cudaMemcpyDeviceToHost) );
    //for(int i=0;i<ng3;i++) if(tem_grid[i]!=0.0) printf(" [%03d,%03d,%03d] :  %6.3f\n",i/ng2,(i/ng1)%ng1,i%ng1,tem_grid[i]);
    //*/

    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_6_ligvoxgpu_kernel_elec += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    //set Voxel grid[ng3] into center of FFT grid[nf3]
    if(myid2==0) gettimeofday(&et3,NULL);
    if (inverse_input) {
        if(split_yz!=4) ligand_voxel_set<<<nBlocks_ng3,nThreads>>>(ng1, DeviceIn_gpu[myid2], grid_r_gpu[myid2], grid_i_gpu[myid2], reset_on_pack,nf1,split_yz?planes:nullptr);
    } else
    ligand_voxel_pack_full<<<nBlocks_nf3,nThreads>>>(ng1,nf1,DeviceIn_gpu[myid2],grid_r_gpu[myid2],grid_i_gpu[myid2]);
    MEGADOCK_GPU_STAGE_WAIT();
    if(myid2==0) gettimeofday(&et4,NULL);
    if(myid2==0) _cputime->t3_1_7_ligvoxgpu_kernel_set_array += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    if(megadock_diagnostic_angle(_Current_rot_angle_num[myid2])) {
        megadock_dump_device("fft_input",_Current_rot_angle_num[myid2],myid2,DeviceIn_gpu[myid2],sizeof(float2)*nf3);
        megadock_dump_device("voxel_r",_Current_rot_angle_num[myid2],myid2,grid_r_gpu[myid2],sizeof(float)*ng3);
        megadock_dump_device("voxel_i",_Current_rot_angle_num[myid2],myid2,grid_i_gpu[myid2],sizeof(float)*ng3);
    }
    //*/
}


//============================================================================//
void FFTProcess::ligand_data_transfer_gpu(float *grid_coord)
//============================================================================//
{
    const int ng1 = _parameter->_Num_grid;
    const int na = _ligand->num_atoms();
    const int num_gpu = _parallel->num_gpu();
    const float   rcore2 = 1.5;           // ZDOCK parameter
    const float   rsurf2 = 1.0;           // ZDOCK parameter
    struct timeval et1, et2;

    float *radius_core2;
    float *radius_surf2;
    radius_core2 = new float[na];
    radius_surf2 = new float[na];

    for(int i = 0; i < na; i++) {
        radius_core2[i] = _ligand->_Radius[i] * _ligand->_Radius[i] * rcore2;
        radius_surf2[i] = _ligand->_Radius[i] * _ligand->_Radius[i] * rsurf2;
    }

    gettimeofday(&et1,NULL);
    for(int gpu_id = 0; gpu_id < num_gpu; gpu_id++) {
        cudaSetDevice(gpu_id);
        checkCudaErrors( cudaMemcpy(radius_core2_gpu[gpu_id], radius_core2, sizeof(float)*na, cudaMemcpyHostToDevice) );
        checkCudaErrors( cudaMemcpy(radius_surf2_gpu[gpu_id], radius_surf2, sizeof(float)*na, cudaMemcpyHostToDevice) );
        checkCudaErrors( cudaMemcpy(_Charge_gpu[gpu_id], _ligand->_Charge, sizeof(float)*na, cudaMemcpyHostToDevice) );
        checkCudaErrors( cudaMemcpy(grid_coord_gpu[gpu_id], grid_coord, sizeof(float)*ng1, cudaMemcpyHostToDevice) );
        checkCudaErrors( cudaMemcpy(atom_coord_orig_gpu[gpu_id], _ligand->_Coordinate.data(), sizeof(float)*na*3, cudaMemcpyHostToDevice) );
        checkCudaErrors( cudaMemcpy(mole_center_coord_gpu[gpu_id], _ligand->_Center, sizeof(float)*3, cudaMemcpyHostToDevice) );
    }

    gettimeofday(&et2,NULL);
    _cputime->t6_data_transfer_lig += (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));

    delete[] radius_core2;
    delete[] radius_surf2;

    return;
}

#endif /* MD_GPU_FFT */



//============================================================================//
void FFTProcess::fft_memory_free()
//============================================================================//
{
    const size_t nproc2    = _parallel->nproc2();
    const int num_gpu = _parallel->num_gpu();
    const size_t nf3 = _Num_fft * _Num_fft * _Num_fft;


#ifdef MD_GPU_FFT

    //const int num_sort = _parameter->_Num_sort;
    const int nThreads = NUM_THREADS;
    const int nBlocks_nf3 = (nf3 + (nThreads-1)) / nThreads;

    for(int gpu_id = 0; gpu_id < num_gpu; gpu_id++) {
        cudaSetDevice(gpu_id);


        checkCudaErrors( cudaFree(DeviceIn_gpu[gpu_id]));
        checkCudaErrors( cudaFree(DeviceOut_gpu[gpu_id]));
        checkCudaErrors( cudaFree(_FFT_rec_r_gpu[gpu_id]));
        checkCudaErrors( cudaFree(_FFT_rec_i_gpu[gpu_id]));

        checkCudaErrors( cudaFree(grid_r_gpu[gpu_id]));
        checkCudaErrors( cudaFree(grid_i_gpu[gpu_id]));
        checkCudaErrors( cudaFree(grid_coord_gpu[gpu_id]));

        checkCudaErrors( cudaFree(radius_core2_gpu[gpu_id]));
        checkCudaErrors( cudaFree(radius_surf2_gpu[gpu_id]));
        checkCudaErrors( cudaFree(_Charge_gpu[gpu_id]));

        checkCudaErrors( cudaFree(xd_gpu[gpu_id]));
        checkCudaErrors( cudaFree(yd_gpu[gpu_id]));

        checkCudaErrors( cudaFree(zd_gpu[gpu_id]));

        checkCudaErrors( cudaFree(atom_coord_rotated_gpu[gpu_id]));
        checkCudaErrors( cudaFree(atom_coord_orig_gpu[gpu_id]));
        checkCudaErrors( cudaFree(mole_center_coord_gpu[gpu_id]));
        checkCudaErrors( cudaFree(ligand_rotation_angle_gpu[gpu_id]));

        checkCudaErrors( cudaFree(top_score_gpu[gpu_id]));
        checkCudaErrors( cudaFree(top_index_gpu[gpu_id]));

        delete [] top_score_host[gpu_id];
        delete [] top_index_host[gpu_id];

    }

    _cputime->record_free( sizeof(float)*nBlocks_nf3*num_gpu + sizeof(int)*nBlocks_nf3*num_gpu );

#endif

    return;
}
