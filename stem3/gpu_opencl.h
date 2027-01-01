/*
 * gpu_opencl.h - multislice propagation on a GPU with OpenCL and VkFFT.
 *
 * The potential slices (transmission functions), the propagator and the
 * detector definitions are kept on the device.  In STEM mode many probe
 * positions are propagated at the same time (a batch); in TEM and CBED mode
 * a single wave function is propagated.  Results are identical to the CPU
 * code within single precision rounding.
 *
 * Compiled only if CMake finds OpenCL (QSTEM_HAVE_OPENCL).  Without it the
 * functions below report that no GPU is available and stem3 uses the CPU.
 */
#ifndef QSTEM_GPU_OPENCL_H
#define QSTEM_GPU_OPENCL_H

#include <string>
#include <vector>

#include "stemtypes_fftw3.h"
#include "data_containers.h"

struct GpuSettings {
  int use = -1;          // -1: auto (use a GPU if one is found), 0: CPU only, 1: GPU required
  int platform = -1;     // -1: choose automatically
  int device = -1;       // -1: choose automatically (prefer GPUs over CPUs)
  int batch = 0;         // probe positions per batch (0: automatic)
  bool allowCpuDevice = false;  // accept OpenCL CPU devices (e.g. pocl) - for testing
};

extern GpuSettings gpuSettings;

/* list the OpenCL devices; returns the number found */
int gpuListDevices();

/* try to open a device according to gpuSettings; returns true if stem3 should use it */
bool gpuInit(MULS *muls);
bool gpuActive();
std::string gpuDeviceName();
void gpuShutdown();

/* upload the transmission functions muls->trans (after initSTEMSlices) and the propagator */
bool gpuUploadSlices(MULS *muls);

/* STEM: propagate nb probe positions at once through all slices of this slab.
   probe: incident probe (nx*ny, same for all positions), posx/posy: offsets in the potential,
   detPosX/detPosY: pixel in the STEM images. Detector signals are stored in muls->detectors;
   intensity[i] receives the integrated intensity, diffpat (nb*nx*ny, may be null) the
   diffraction pattern at the exit surface (fft-shifted, like wave->diffpat). */
bool gpuRunSTEMBatch(MULS *muls, fftwf_complex *probe, int nb, const int *posx, const int *posy,
                     const int *detPosX, const int *detPosY, double *intensity, float *diffpat);

/* number of probe positions per batch the device can hold */
int gpuBatchSize(MULS *muls);

/* TEM/CBED: propagate one wave function (replaces the CPU loop in runMulsSTEM) */
bool gpuRunMulsSingle(MULS *muls, WavePtr wave);

#endif
