/* gpu_stub.cpp - used when stem3 is built without OpenCL: everything runs on the CPU */
#include <cstdio>

#include "gpu_opencl.h"

GpuSettings gpuSettings;

int gpuListDevices() {
  std::printf("This stem3 was built without OpenCL (GPU) support.\n");
  return 0;
}
bool gpuInit(MULS *) { return false; }
bool gpuActive() { return false; }
std::string gpuDeviceName() { return ""; }
void gpuShutdown() {}
bool gpuUploadSlices(MULS *) { return false; }
bool gpuRunSTEMBatch(MULS *, fftwf_complex *, int, const int *, const int *, const int *, const int *, double *,
                     float *) {
  return false;
}
int gpuBatchSize(MULS *) { return 1; }
bool gpuRunMulsSingle(MULS *, WavePtr) { return false; }
