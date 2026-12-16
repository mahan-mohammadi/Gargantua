/* flat host/kernel parameters */
#define WR_KERR_PARAM_COUNT 554
static void pack_kerr(double *p,const wr_blackhole *b,const wr_camera *cam,wr_vec3 sky){
p[0]=b->mass;
p[1]=b->spin;
p[2]=b->horizon;
p[3]=b->disk_inner;
p[4]=b->disk_outer;
p[5]=b->disk_temp;
p[6]=b->disk_intensity;
p[7]=b->doppler;
p[8]=b->max_dist;
p[9]=b->step_scale;
p[10]=b->max_steps;
p[11]=b->optical_depth;
p[12]=b->color_factor;
p[13]=b->nt_peak;
p[14]=b->time;
p[15]=b->turbulence;
p[16]=b->filaments;
p[17]=b->corona;
p[18]=b->ring_refine;
p[19]=b->cinematic_atmosphere;
p[20]=b->cinematic_grazing;
p[21]=b->cinematic_streams;
p[22]=b->cinematic_bands;
p[23]=b->thickness;
p[24]=b->hotspot;
for(int i=0;i<512;i++)p[25+i]=b->nt_table[i];
    double *c=p+25+512;wr_vec3 vectors[4]={wr_v3_sub(cam->pos,b->center),cam->forward,cam->right,cam->up};
    for(int i=0;i<4;i++){c[3*i]=wr_v3_dot(vectors[i],b->basis_u);c[3*i+1]=wr_v3_dot(vectors[i],b->axis);c[3*i+2]=wr_v3_dot(vectors[i],b->basis_v);}
    c[12]=cam->tan_half_h;c[13]=cam->tan_half_v;c[14]=sky.x;c[15]=sky.y;c[16]=sky.z;
}
