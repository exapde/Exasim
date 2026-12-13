// Included in namespace fieldsplit after Context. Same pivoted HIP BLAS LU
// and inverse as native Inverse, with per-rank reusable pointer/pivot buffers.
// Sequential assembly owns these views; the next call uses the same stream.
inline void inverse(Context& ctx,cublasHandle_t handle,double* a,double* c,int* ipiv,int n,int batch,int backend){
#ifdef HAVE_HIP
 if(ctx.cached_inverse && backend==3){
  static_assert(sizeof(uintptr_t)==sizeof(double*));
  if(size_t(n)*batch>ctx.pivots.extent(0) || size_t(batch)>ctx.info.extent(0))throw std::runtime_error("FS inverse workspace capacity exceeded");
  auto ap=ctx.aPointers.data(),cp=ctx.cPointers.data();
  Kokkos::parallel_for("FS cached inverse pointer tables",batch,KOKKOS_LAMBDA(int k){ap[k]=reinterpret_cast<uintptr_t>(a+size_t(k)*n*n);cp[k]=reinterpret_cast<uintptr_t>(c+size_t(k)*n*n);});
  // At most min(ctx.batch, kInverseGroup) matrices per hipBLAS call. On ROCm 6.3.1 (MI300A),
  // single calls over ~8.5k 270x270 matrices intermittently returned wrong trailing LU blocks
  // with correct pivots (about one call in 10^4); calls of 2,830 matrices showed none in runs
  // that expected 7.5 events. The flow branch already passes at most ctx.batch matrices, so
  // the cap is what keeps a large compositebatchsize out of the affected range; the species
  // branch passes up to 4*ctx.batch smaller matrices. The unit fixture (37 matrices) checks
  // the pointer/pivot offsets and the remainder group, not the ROCm failure itself.
  constexpr int kInverseGroup=2048;
  const int group=std::min(ctx.batch>0?ctx.batch:batch,kInverseGroup);
  for(int g=0;g<batch;g+=group)
   CHECK_HIPBLAS(hipblasDgetrfBatched(handle,n,reinterpret_cast<double**>(ap+g),n,ctx.pivots.data()+size_t(g)*n,ctx.info.data()+g,std::min(group,batch-g)));
  if(ctx.validate){std::vector<int> status(batch);TemplateCopytoHost(status.data(),ctx.info.data(),batch,backend);for(int v:status)if(v)throw std::runtime_error("3D device LU failed with info="+std::to_string(v));}
  for(int g=0;g<batch;g+=group)
   CHECK_HIPBLAS(hipblasDgetriBatched(handle,n,reinterpret_cast<double**>(ap+g),n,ctx.pivots.data()+size_t(g)*n,reinterpret_cast<double**>(cp+g),n,ctx.info.data()+g,std::min(group,batch-g)));
  if(ctx.validate){std::vector<int> status(batch);TemplateCopytoHost(status.data(),ctx.info.data(),batch,backend);for(int v:status)if(v)throw std::runtime_error("3D device inverse failed with info="+std::to_string(v));}
  ArrayCopy(a,c,n*n*batch);
  return;
 }
#endif
 Inverse(handle,a,c,ipiv,n,batch,backend);
}
