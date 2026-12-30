/*
 * Copyright (C) 2020 Tokyo Institute of Technology
 */

//============================================================================//
//
//  Software Name : MEGADOCK
//
//  Class Name : FFTProcess
//
//  Contact address : Tokyo Institute of Technology, AKIYAMA Lab.
//
//============================================================================//

#ifndef FFTProcess_h
#define FFTProcess_h 1

#include <algorithm>
#include <functional>

#include "cpu_time.h"
#include "parallel.h"
#include "parameter.h"
#include "protein.h"
#include "ligand.h"
#include "receptor.h"

#ifdef MD_GPU_FFT
#include "md_cuda_check.h"
#include <cuComplex.h>
//#include <thrust/device_vector.h>
//#include <thrust/device_ptr.h>

#endif

#include "md_host.h"

using namespace std;

typedef struct {
    float score;
    int   index[4];
} SortScore;

class FFTProcess
{
private:
    FFTProcess(FFTProcess &c) {}
    const FFTProcess & operator=(const FFTProcess &c);
#ifdef MD_GPU_FFT
    //host side
    float2 *DeviceIn_host;
    float2 *DeviceOut_host;
    float **top_score_host;
    int   **top_index_host;

    //device side
    float2 **DeviceIn_gpu;
    float2 **DeviceOut_gpu;
    float **_FFT_rec_r_gpu;
    float **_FFT_rec_i_gpu;
    struct RotationResult {
        float score;
        int index;
    };
    int split_yz=0;
    bool use_zmax=false;
    int xmode = 0; int rescore_mode=0, sparse_count=0; float2 *direct_rec=nullptr; double *direct_partial=nullptr;
    unsigned gpu_mask = 0;
    unsigned fft_variant = 0;
    int tune_mode = 0;
    bool reset_on_pack = false;
    // Negative selects the original OpenMP work distribution.
    int cpu_tail = -1;
    RotationResult *rotation_results;
    float2 *planes=nullptr;
    float4 *packed_receptor;
    float2 *inverse_input;
    float **top_score_gpu;
    int   **top_index_gpu;

    float **radius_core2_gpu;
    float **radius_surf2_gpu;
    float **_Charge_gpu;
    float **xd_gpu;
    float **yd_gpu;
    float **zd_gpu;
    float **grid_coord_gpu;
    float **atom_coord_rotated_gpu;
    float **grid_r_gpu;
    float **grid_i_gpu;
    float **atom_coord_orig_gpu;
    float **mole_center_coord_gpu;
    float **ligand_rotation_angle_gpu;


#endif /* MD_GPU_FFT */


    HostComplex         *_HostOut;

    CPUTime           *_cputime;
    Parallel          *_parallel;
    Parameter         *_parameter;
    Ligand            *_ligand;
    Receptor          *_receptor;
    vector<SortScore>     _Top;
    vector< vector<SortScore> >   _Select;
    int               _Num_fft;
    float             *_FFT_rec_r;
    float             *_FFT_rec_i;
    int               *_Current_rot_angle_num;
protected:
    virtual void              alloc_fft();
public:
    bool                  cpu_correlation(size_t myid2);
    virtual void          fft3d(const float &theta, size_t myid2);
    FFTProcess(CPUTime *pcputime,Parallel *pparallel,Parameter *pparameter, Receptor *preceptor, Ligand *pligand)
        : _cputime(pcputime),_parallel(pparallel),_parameter(pparameter),_receptor(preceptor),_ligand(pligand) {

#ifdef MD_GPU_FFT
        rotation_results = NULL;
        packed_receptor = NULL;
        inverse_input = NULL;
#endif
#ifdef DEBUG
        cout << "Constructing FFTProcess.\n";
#endif
        //cout << "FFTP const "<< _parameter->_Num_sort <<endl; cout.flush();
    }
    virtual ~FFTProcess() {
#ifdef DEBUG
        cout << "Destructing FFTProcess.\n";
#endif
        delete [] _Current_rot_angle_num;
        delete [] _FFT_rec_r;
        delete [] _FFT_rec_i;

#ifdef MD_GPU_FFT
        //host side
        delete [] DeviceIn_host;
        delete [] DeviceOut_host;
        delete [] top_score_host;
        delete [] top_index_host;

        //device side
        delete [] DeviceIn_gpu;
        delete [] DeviceOut_gpu;
        delete [] _FFT_rec_r_gpu;
        delete [] _FFT_rec_i_gpu;
        delete [] top_score_gpu;
        delete [] top_index_gpu;

        delete [] radius_core2_gpu;
        delete [] radius_surf2_gpu;
        delete [] _Charge_gpu;
        delete [] xd_gpu;
        delete [] yd_gpu;
        delete [] zd_gpu;
        delete [] grid_coord_gpu;
        delete [] atom_coord_rotated_gpu;
        delete [] grid_r_gpu;
        delete [] grid_i_gpu;

        delete [] atom_coord_orig_gpu;
        delete [] mole_center_coord_gpu;
        delete [] ligand_rotation_angle_gpu;


#endif

        delete [] _HostOut;

        vector< vector<SortScore> > tmp1;
        vector<SortScore> tmp2;
        _Select.swap(tmp1);
        _Top.swap(tmp2);
    }
    virtual void      alloc_array(const int &num_fft);
    virtual void      receptor_fft(float *grid_r,float *grid_i);
#ifdef MD_GPU_FFT
    int hybrid_cpu_count() const { return cpu_tail; }
    void hybrid_rescore(int angle, const float *lr, const float *li);
    void begin_rotation_results();
    virtual void      cuda_fft(float *grid_r,float *grid_i,float *grid_coord,float *atom_coord_rotated,float *theta, size_t myid2);
    virtual void      ligand_voxelization_on_gpu(float *theta, size_t myid2);
    virtual void      ligand_data_transfer_gpu(float *grid_coord);
#endif
    virtual void      ligand_preparation(float *grid_r,float *grid_i, size_t myid2);
    virtual void      convolution(size_t myid2);
    virtual void      score_sort(size_t myid2);
    virtual void      fft_memory_free();
    virtual void      top_score_clean();
    virtual int       num_fft() {
        return _Num_fft;
    }
    virtual void      num_fft(const int &i) {
        _Num_fft = i;
    }
    virtual void      rotation_index(int i,const int &j) {
        _Current_rot_angle_num[i] = j;
    }
    virtual float     top_score(const int &j) {
        return _Top[j].score;
    }
    virtual int       top_index(const int &j,int k) {
        return _Top[j].index[k];
    }
    virtual void      sort_index(float *fwork,int *iwork);
};

#endif
