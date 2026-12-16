#include "wr_grscience.h"
#include <math.h>
#include <string.h>
#ifdef WR_HAVE_HDF5
#include <hdf5.h>
#include <stdlib.h>
int wr_plasma_load_hdf5(wr_plasma_grid *g,const char *path){
 if(!g||!path)return 0;
 g->n=0;hid_t f=H5Fopen(path,H5F_ACC_RDONLY,H5P_DEFAULT);if(f<0)return 0;
 hid_t d=H5Dopen2(f,"/primitives",H5P_DEFAULT),s=-1,e=-1,es=-1;int ok=0;double *p=NULL,extent=0;hsize_t dim[4];
 if(d<0)goto end;s=H5Dget_space(d);if(s<0||H5Sget_simple_extent_ndims(s)!=4||H5Sget_simple_extent_dims(s,dim,NULL)<0)goto end;
 if(dim[0]<2||dim[0]>WR_PLASMA_N||dim[1]!=dim[0]||dim[2]!=dim[0]||dim[3]!=8)goto end;
 e=H5Aopen(f,"extent",H5P_DEFAULT);if(e<0)goto end;es=H5Aget_space(e);if(es<0||H5Sget_simple_extent_npoints(es)!=1||H5Aread(e,H5T_NATIVE_DOUBLE,&extent)<0||!isfinite(extent)||extent<=0)goto end;
 size_t n=dim[0]*dim[1]*dim[2];p=malloc(n*8*sizeof(double));if(!p||H5Dread(d,H5T_NATIVE_DOUBLE,H5S_ALL,H5S_ALL,H5P_DEFAULT,p)<0)goto end;
 for(size_t i=0;i<n;i++){double *v=p+8*i;for(int k=0;k<8;k++)if(!isfinite(v[k]))goto end;if(v[0]<0||v[1]<=0)goto end;g->cell[i]=(wr_plasma_cell){v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7]};}
 g->extent=extent;g->has_velocity=1;g->n=(int)dim[0];ok=1;
 end:free(p);if(es>=0)H5Sclose(es);if(e>=0)H5Aclose(e);if(s>=0)H5Sclose(s);if(d>=0)H5Dclose(d);H5Fclose(f);return ok;
}
#else
int wr_plasma_load_hdf5(wr_plasma_grid *g,const char *path){(void)g;(void)path;return 0;}
#endif
