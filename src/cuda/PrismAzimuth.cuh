// Included after accumulate_paired_range_gpu. Keep the existing uniform
// kernels independent of the extra geometry and azimuth register pressure.
template<bool Generic>
__global__ void prism_azimuth_kernel(
    const GpuBeam4* __restrict__ beams4,const int* __restrict__ offsets4,
    const GpuBeam8* __restrict__ beams8,const int* __restrict__ offsets8,
    const GpuBeam* __restrict__ beams,const int* __restrict__ offsets,
    const PrismAzimuth::Frame* __restrict__ frames,
    const GpuReal* __restrict__ sinTheta,const GpuReal* __restrict__ cosTheta,
    const GpuReal* __restrict__ sinPhi,const GpuReal* __restrict__ cosPhi,
    const GpuReal* __restrict__ vf,const GpuReal* __restrict__ weights,
    int phiCount,int rows,int nOrient,GpuReal k,GpuReal k2,GpuReal eps1,GpuReal eps2,
    GpuReal cr,GpuReal ci,GpuReal ir,GpuReal ii,int legacySign,GpuReal* __restrict__ mueller)
{
    const int size=phiCount*rows;
    const long long i=(long long)blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=(long long)nOrient*size)return;
    const int j=int(i/size),cell=int(i-(long long)j*size);
    const int p=cell/rows,t=cell-p*rows;
    const GpuReal st=sinTheta[t],ct=cosTheta[t];
    const auto v=frames[j].draw(ct,st,double(p)/phiCount,cosPhi[p],sinPhi[p]);
    const GpuReal cp=v.c,sp=v.s,dx=st*cp,dy=st*sp,dz=-ct;
    const bool plain=v.rc==1. && v.rs==0. && v.densityInv==1.;
    const GpuReal fx=plain?vf[3*cell]:-sp,fy=plain?vf[3*cell+1]:cp,fz=plain?vf[3*cell+2]:0;
    GpuReal tx,ty,tz;
    transverse_basis_gpu(fx,fy,fz,dx,dy,dz,tx,ty,tz);
    GpuReal ar=0,ai=0,br=0,bi=0,dr=0,di=0,er=0,ei=0;
    accumulate_paired_range_gpu<false,Generic>(
        beams4,offsets4?offsets4[j]:0,0,offsets4?offsets4[j+1]:0,
        beams8,offsets8?offsets8[j]:0,offsets8?offsets8[j+1]:0,
        beams,Generic?offsets[j]:0,Generic?offsets[j+1]:0,
        cp,sp,st,ct,dx,dy,dz,fx,fy,fz,tx,ty,tz,k,k2,eps1,eps2,cr,ci,ir,ii,legacySign,
        ar,ai,br,bi,dr,di,er,ei);
    v.rotate(ar,br);v.rotate(ai,bi);v.rotate(dr,er);v.rotate(di,ei);
    mueller_accum_from_jones(ar,ai,br,bi,dr,di,er,ei,
                             GpuReal(.25*v.densityInv)*weights[j],&mueller[16*cell]);
}
