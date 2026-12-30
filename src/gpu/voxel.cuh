#pragma once
// MEGADOCK GPU kernels. Derived from Tokyo Institute of Technology, 2020.

/*
 * Copyright (C) 2020 Tokyo Institute of Technology
 */

//============================================================================//
//
//  Software Name : MEGADOCK
//
//  voxel.cuh
//
//  Contact address : Tokyo Institute of Technology, AKIYAMA Lab.
//
//============================================================================//

#include <stdio.h>
#include <math.h>
#include <math_constants.h>
#define   FMAX(a,b)  ( ((a)>(b) ) ? (a) : (b) )
#define   FMIN(a,b)  ( ((a)>(b) ) ? (b) : (a) )

__global__ void lig_vox_fill(int ng1
                             ,int na
                             ,float delta
                             ,float *radius2
                             ,float *xd
                             ,float *yd
                             ,float *zd
                             ,float *grid_coord
                             ,float *atom_coord_rotated
                             ,float *grid_r
    						 ,float grid_width)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    const int ng2 = ng1 * ng1;
    //const int ng3 = ng2 * ng1;

    if(id < na) {
        //const int search_range = 2;
        const int search_range = (2.4 + grid_width -0.01) / grid_width;
        const int lc = ng1 * id;
        const int id3 = id * 3;
        const int i2 = atom_coord_rotated[id3  ] / grid_width + ng1 / 2;
        const int j2 = atom_coord_rotated[id3+1] / grid_width + ng1 / 2;
        const int k2 = atom_coord_rotated[id3+2] / grid_width + ng1 / 2;
        const int ia = FMAX(i2 - search_range, 0);
        const int ja = FMAX(j2 - search_range, 0);
        const int ka = FMAX(k2 - search_range, 0);
        const int ib = FMIN(i2 + search_range+1, ng1);
        const int jb = FMIN(j2 + search_range+1, ng1);
        const int kb = FMIN(k2 + search_range+1, ng1);

        for( int i = ia ; i < ib ; i++ ) {// grid around atom[l]
            if(xd[lc+i] > radius2[id]) continue;
            for( int j = ja ; j < jb ; j++ ) {
                const float d2 = xd[lc+i]+yd[lc+j];
                if(d2 > radius2[id]) continue;
                const int ij = ng2*i+ng1*j;
                for( int k = ka ; k < kb ; k++ ) {
                    const float d3 = d2 + zd[lc+k];
                    if( d3 < radius2[id] ) {// distance(grid-atom) < Van der Waals radius (* core)
                        grid_r[ij+k] = delta;    // grid[i] is filled up by atom[l]
                    }
                }
            }
        }
    }
    //*/
}


__global__ void lig_rotation(int na, float *theta, float *atom_coord_orig, float *mole_center_coord, float *atom_coord_rotated)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;

    const float r11 = cos(theta[0])*cos(theta[2])  -  sin(theta[0])*cos(theta[1])*sin(theta[2]);
    const float r21 = sin(theta[0])*cos(theta[2])  +  cos(theta[0])*cos(theta[1])*sin(theta[2]);
    const float r31 = sin(theta[1])*sin(theta[2]);
    const float r12 = -cos(theta[0])*sin(theta[2])  -  sin(theta[0])*cos(theta[1])*cos(theta[2]);
    const float r22 = -sin(theta[0])*sin(theta[2])  +  cos(theta[0])*cos(theta[1])*cos(theta[2]);
    const float r32 = sin(theta[1])*cos(theta[2]);
    const float r13 = sin(theta[0])*sin(theta[1]);
    const float r23 = -cos(theta[0])*sin(theta[1]);
    const float r33 = cos(theta[1]);

    if(id < na) {
        const int id3 = id * 3;
        float     x, y, z;

        x = atom_coord_orig[id3  ] - mole_center_coord[0];
        y = atom_coord_orig[id3+1] - mole_center_coord[1];
        z = atom_coord_orig[id3+2] - mole_center_coord[2];
        atom_coord_rotated[id3  ] = r11 * x + r12 * y + r13 * z;
        atom_coord_rotated[id3+1] = r21 * x + r22 * y + r23 * z;
        atom_coord_rotated[id3+2] = r31 * x + r32 * y + r33 * z;
    }
}


__global__ void lig_calc_dis_atomgrid(int na, int ng1, float *xd, float *yd, float *zd, float *grid_coord, float *atom_coord_rotated)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    const int nag = na * ng1;
    if(id < nag) {
        const int cur_atom = (id / ng1);
        const int cur_atom3 = cur_atom * 3;
        const int cur_grid = id % ng1;
        xd[id] = atom_coord_rotated[cur_atom3  ] - grid_coord[cur_grid];
        yd[id] = atom_coord_rotated[cur_atom3+1] - grid_coord[cur_grid];
        zd[id] = atom_coord_rotated[cur_atom3+2] - grid_coord[cur_grid];
        xd[id] *= xd[id];
        yd[id] *= yd[id];
        zd[id] *= zd[id];
    }
}

__global__ void lig_vox_init_grid(int ng3,float *grid_r,float *grid_i)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    if(id < ng3) { //initialize
        grid_r[id]=0.0;
        grid_i[id]=0.0;
    }
}

__global__ void lig_vox_init_fft(int nf3,float2 *lig_in)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    if(id < nf3) { //initialize
        lig_in[id] =  make_cuComplex( 0.0, 0.0);
        //lig_in[id].x=0.0;
        //lig_in[id].y=0.0;
    }
}

__global__ void ligand_voxel_set(int ng1
                                 ,float2 *lig_in
                                 ,float *grid_r
                                 ,float *grid_i, bool clear_grid=false,int padded_n=0, float2 *compact=nullptr)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    const int ng2 = ng1 * ng1;
    const int ng3 = ng2 * ng1;
    const int nf1 = padded_n?padded_n:ng1*2;
    const int nf2 = nf1 * nf1;
    const int ng1_half = (nf1-ng1)/2;
    const float surface = 1.0;        // grid-assignment score (protein surface)

    //if(id == 0) for(int i=0;i<ng3;i++) if(grid_i[i]!=0.0) printf(" [%03d,%03d,%03d] :  %6.3f\n",i/ng2,i/ng1%ng1,i%ng1,grid_i[i]);
    //if(id == 0) for(int i=0;i<ng3;i++) printf(" [%03d,%03d,%03d] :  %6.3f\n",i/ng2,(i/ng1)%ng1,i%ng1,grid_i[i]);

    if(id < ng3) {
        const int i = id / ng2;
        const int j = (id / ng1) % ng1;
        const int k = id % ng1;
        const int idoff = (i + ng1_half) * nf2 + (j + ng1_half) * nf1 + (k + ng1_half);

        //*
        if(grid_r[id]==surface) {// this condition judges whether surface(1.0) or temporary score(-8888.0)
            lig_in[idoff] =  make_cuComplex( grid_r[id], grid_i[id]);
        } else {
            lig_in[idoff] =  make_cuComplex( 0.0, grid_i[id]);
        }
        if(compact){
            const int m=nf1/2,off=ng1_half-nf1/4;
            compact[((j+off)*m+i+off)*nf1+k+ng1_half]=lig_in[idoff];
        }
        if(clear_grid) { grid_r[id]=0.f; grid_i[id]=0.f; }
    }
}


__global__ void lig_vox_surface_cut_CtoT(int ng1, float delta, float *grid_r)
{
    // Core score to Temporary score
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    const float swollen_surface = -8888.0;
    const int ng2 = ng1 * ng1;
    const int ng3 = ng2 * ng1;
    if(id < ng3) {
        const int i = id / ng2;
        const int j = (id / ng1) % ng1;
        const int k = id % ng1;
        if(i==0||i==ng1-1||j==0||j==ng1-1||k==0||k==ng1-1) { // skip border
        } else {
            if(grid_r[id]==delta) {
                if(grid_r[id-1]==0 ||
                        grid_r[id+1]==0 ||
                        grid_r[id-ng1]==0 ||
                        grid_r[id+ng1]==0 ||
                        grid_r[id-ng2]==0 ||
                        grid_r[id+ng2]==0) {
                    grid_r[id]=swollen_surface; 
                }
            }
        }
    }
}

__global__ void lig_vox_elec(int ng1,int na,float grid_width,float *_Charge,float *atom_coord_rotated,float *grid_i)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    const int ng2 = ng1 * ng1;
    const float pad = (ng1 * grid_width / 2);

    //*
    if(id < na) {
        //if(!fabs(_Charge[id]) < 0.0001) continue;
        const int id3 = id * 3;
        //const int   i = (atom_coord_rotated[id3  ] + pad) / grid_width;
        //const int   j = (atom_coord_rotated[id3+1] + pad) / grid_width;
        //const int   k = (atom_coord_rotated[id3+2] + pad) / grid_width;
        const int   i = FMAX(0, FMIN((atom_coord_rotated[id3  ] + pad) / grid_width, ng1 - 1));
        const int   j = FMAX(0, FMIN((atom_coord_rotated[id3+1] + pad) / grid_width, ng1 - 1));
        const int   k = FMAX(0, FMIN((atom_coord_rotated[id3+2] + pad) / grid_width, ng1 - 1));

        //grid_i[i*ng2+j*ng1+k] += _Charge[id];
        //printf(" %08d-1 :  %.2f, %.2f\n",i*ng2+j*ng1+k,grid_i[i*ng2+j*ng1+k],_Charge[id]);
        atomicAdd(&grid_i[i*ng2+j*ng1+k],_Charge[id]);

        //printf(" %08d-2 :  %.2f, %.2f\n",i*ng2+j*ng1+k,grid_i[i*ng2+j*ng1+k],_Charge[id]);
    }
    //*/
}

__global__ void lig_vox_elec_serial(int ng1,int na,float grid_width,float *_Charge,float *atom_coord_rotated,float *grid_i)
{
    const int id  = blockIdx.x * blockDim.x + threadIdx.x;
    const int ng2 = ng1 * ng1;
    const float pad = (ng1 * grid_width / 2);

    if(id==0) {
        for( int l = 0 ; l < na ; l++ ) {
            const int l3 = l*3;
            const int i =FMAX(0,FMIN((atom_coord_rotated[l3  ] + pad) / grid_width,ng1-1));
            const int j =FMAX(0,FMIN((atom_coord_rotated[l3+1] + pad) / grid_width,ng1-1));
            const int k =FMAX(0,FMIN((atom_coord_rotated[l3+2] + pad) / grid_width,ng1-1));
            //printf(" [%5d] [x:%12.8f,y:%12.8f,z:%12.8f] [pad:%6.3f], [%3d,%3d,%3d] \n",l,atom_coord_rotated[l3  ],atom_coord_rotated[l3+1],atom_coord_rotated[l3+2],pad,i,j,k);
            //printf(" [%5d] [x:%8.0f,y:%8.0f,z:%8.0f] [pad:%6.3f], [%3d,%3d,%3d] \n",l,atom_coord_rotated[l3  ],atom_coord_rotated[l3+1],atom_coord_rotated[l3+2],pad,i,j,k);

            //if(grid_i[i*ng2+j*ng1+k]!=0)printf(" Pos : %d, current : %f, new : %f\n",i*ng2+j*ng1+k, grid_i[i*ng2+j*ng1+k], _Charge[l]);

            grid_i[i*ng2+j*ng1+k] += _Charge[l];
        }
    }
}


__global__ void lig_calc_dis_local(int na,int ng,int span,float width,
    float *xd,float *yd,float *zd,const float *grid,const float *atoms)
{
    const int id=blockIdx.x*blockDim.x+threadIdx.x;
    if(id>=na*span)return;
    const int atom=id/span, offset=id%span;
    const int radius=(2.4+width-0.01)/width;
    float *tables[3]={xd,yd,zd};
    for(int axis=0;axis<3;++axis) {
        const int center=atoms[3*atom+axis]/width+ng/2;
        const int lo=FMAX(center-radius,0),hi=FMIN(center+radius+1,ng);
        float d=0.0f;
        if(lo+offset<hi) { d=atoms[3*atom+axis]-grid[lo+offset];d*=d; }
        tables[axis][id]=d;
    }
}

__global__ void lig_vox_fill_local(int ng,int na,int span,float delta,
    const float *radius2,const float *xd,const float *yd,const float *zd,
    const float *atoms,float *grid,float width,int warp_mode)
{
    const int thread=blockIdx.x*blockDim.x+threadIdx.x;
    const int atom=warp_mode?thread/32:thread;
    if(atom>=na)return;
    const int lane=warp_mode?thread%32:0;
    const int radius=(2.4+width-0.01)/width;
    const int cx=atoms[3*atom]/width+ng/2;
    const int cy=atoms[3*atom+1]/width+ng/2;
    const int cz=atoms[3*atom+2]/width+ng/2;
    const int ia=FMAX(cx-radius,0),ib=FMIN(cx+radius+1,ng);
    const int ja=FMAX(cy-radius,0),jb=FMIN(cy+radius+1,ng);
    const int ka=FMAX(cz-radius,0),kb=FMIN(cz+radius+1,ng);
    const int lc=atom*span;
    if(warp_mode) {
        const int ny=jb-ja,nz=kb-ka;
        if(ib<=ia||ny<=0||nz<=0)return;
        for(int q=lane;q<(ib-ia)*ny*nz;q+=32) {
            int i=q/(ny*nz),j=(q/nz)%ny,k=q%nz;
            if(xd[lc+i]>radius2[atom])continue;
            const float d2=xd[lc+i]+yd[lc+j];
            if(d2>radius2[atom])continue;
            const float d3=d2+zd[lc+k];
            if(d3<radius2[atom])grid[((ia+i)*ng+ja+j)*ng+ka+k]=delta;
        }
    } else {
        for(int i=ia;i<ib;++i) {
            if(xd[lc+i-ia]>radius2[atom])continue;
            for(int j=ja;j<jb;++j) {
                const float d2=xd[lc+i-ia]+yd[lc+j-ja];
                if(d2>radius2[atom])continue;
                for(int k=ka;k<kb;++k) {
                    const float d3=d2+zd[lc+k-ka];
                    if(d3<radius2[atom])grid[(i*ng+j)*ng+k]=delta;
                }
            }
        }
    }
}

// One warp prepares one atom. Rotation is computed once and broadcast; each
// lane writes one or more offsets of the packed distance tables.
__global__ void lig_prepare_local_warp(int na,int ng,int span,float width,
    float a,float b,float c,const float *original,const float *center,
    float *rotated,const float *grid,float *xd,float *yd,float *zd)
{
    const int thread=blockIdx.x*blockDim.x+threadIdx.x;
    const int atom=thread/32,lane=thread%32;
    if(atom>=na)return;
    float rx=0.0f,ry=0.0f,rz=0.0f;
    if(lane==0) {
        const float r11 = cos(a)*cos(c)  -  sin(a)*cos(b)*sin(c);
        const float r21 = sin(a)*cos(c)  +  cos(a)*cos(b)*sin(c);
        const float r31 = sin(b)*sin(c);
        const float r12 = -cos(a)*sin(c)  -  sin(a)*cos(b)*cos(c);
        const float r22 = -sin(a)*sin(c)  +  cos(a)*cos(b)*cos(c);
        const float r32 = sin(b)*cos(c);
        const float r13 = sin(a)*sin(b);
        const float r23 = -cos(a)*sin(b);
        const float r33 = cos(b);
        const float x=original[3*atom]-center[0];
        const float y=original[3*atom+1]-center[1];
        const float z=original[3*atom+2]-center[2];
        rx=r11*x+r12*y+r13*z;
        ry=r21*x+r22*y+r23*z;
        rz=r31*x+r32*y+r33*z;
        rotated[3*atom]=rx;rotated[3*atom+1]=ry;rotated[3*atom+2]=rz;
    }
    rx=__shfl_sync(0xffffffffu,rx,0);
    ry=__shfl_sync(0xffffffffu,ry,0);
    rz=__shfl_sync(0xffffffffu,rz,0);
    const float coords[3]={rx,ry,rz};
    float *tables[3]={xd,yd,zd};
    const int radius=(2.4+width-0.01)/width;
    for(int axis=0;axis<3;++axis) {
        const int cell=coords[axis]/width+ng/2;
        const int lo=FMAX(cell-radius,0),hi=FMIN(cell+radius+1,ng);
        for(int offset=lane;offset<span;offset+=32) {
            float d=0.0f;
            if(lo+offset<hi){d=coords[axis]-grid[lo+offset];d*=d;}
            tables[axis][atom*span+offset]=d;
        }
    }
}

// Write every FFT input element exactly once, including the zero padding.
__global__ void ligand_voxel_pack_full(int ng,int n,float2 *output,
    const float *real,const float *imag)
{
    const int id=blockIdx.x*blockDim.x+threadIdx.x;
    const int off=(n-ng)/2,volume=n*n*n;
    if(id>=volume)return;
    const int x=id/(n*n)-off,y=(id/n)%n-off,z=id%n-off;
    float2 value=make_cuComplex(0.0f,0.0f);
    if(x>=0&&x<ng&&y>=0&&y<ng&&z>=0&&z<ng) {
        const int src=(x*ng+y)*ng+z;
        value=make_cuComplex(real[src]==1.0f?real[src]:0.0f,imag[src]);
    }
    output[id]=value;
}
