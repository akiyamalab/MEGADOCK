/*
 * Copyright (C) 2020 Tokyo Institute of Technology
 */

//============================================================================//
//
//  Software Name : MEGADOCK
//
//  Class Name : (main)
//
//  Contact address : Tokyo Institute of Technology, AKIYAMA Lab.
//
//============================================================================//

#include <algorithm>
#include "cpu_time.h"
#include "control.h"
#include "version.h"

#ifdef MD_GPU_FFT
static constexpr char backend[] = "GPU";
#else
static constexpr char backend[] = "CPU";
#endif

#ifdef MPI_DP
static constexpr char execution[] = "multiple nodes";
#else
static constexpr char execution[] = "single node";
#endif


//============================================================================//
#ifdef MPI_DP
int application(int argc,char *argv[])
#else
int main(int argc, char *argv[])
#endif
//============================================================================//
{
#ifndef MPI_DP
    if (megadock_version_requested(argc, argv)) {
        cout << "MEGADOCK " << MEGADOCK_VERSION << endl;
        return 0;
    }
#endif
    Parallel  *_parallel;
    CPUTime   *_cputime;
    Control   *_control;

    struct timeval et1, et2;
    struct timeval et3, et4;
    int nproc2 = 0;

    gettimeofday(&et1,NULL);
    gettimeofday(&et3,NULL);


    cout << " MEGADOCK ver. " << MEGADOCK_VERSION << " for " << backend
         << " & " << execution << " (native FFT)" << endl;
    cout << endl;

    _cputime = new CPUTime();
    _cputime->initialize();

#ifdef _OPENMP
    // Avoid a racy shared store and starting the entire team before -T is parsed.
    nproc2 = std::min(omp_get_max_threads(), omp_get_thread_limit());
    cout << "# OpenMP worker limit: " << nproc2 << endl;
#else
    nproc2 = 1;
#endif //#ifdef _OPENMP

    _parallel = new Parallel(nproc2);
    _parallel->num_gpu(0);

    gettimeofday(&et4,NULL);
    _cputime->t1_initialize += (et4.tv_sec-et3.tv_sec + (float)((et4.tv_usec-et3.tv_usec)*1e-6));

    _control = new Control(_cputime,_parallel);
    _control->initialize(argc,argv);
    _control->execute();

    delete _control;
    delete _parallel;

    _cputime->output();

    delete _cputime;

    gettimeofday(&et2,NULL);

    const float elapsed_time = (et2.tv_sec-et1.tv_sec + (float)((et2.tv_usec-et1.tv_usec)*1e-6));
    printf("\n");
    printf("Elapsed time                  = %8.2f sec.\n",elapsed_time);

    return 0;
}
