/*
 * gpu_opencl.cpp - multislice propagation with OpenCL and VkFFT (see gpu_opencl.h)
 */
#include "gpu_opencl.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "stemlib.h"
#include "stemutil.h"
#include "vkFFT.h"

GpuSettings gpuSettings;

namespace {

const char *kKernels = R"CLC(
inline float2 cmul(float2 a, float2 b) { return (float2)(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x); }

/* copy the incident probe into every wave of the batch */
__kernel void init_waves(__global float2 *w, __global const float2 *probe, int n) {
  int i = get_global_id(0), b = get_global_id(1);
  if (i < n) w[(size_t)b*n + i] = probe[i];
}

/* multiply each wave by the transmission function, shifted by the probe position */
__kernel void transmit(__global float2 *w, __global const float2 *trans, int nx, int ny, int potNy,
                       __global const int *posx, __global const int *posy, ulong sliceOffset) {
  int i = get_global_id(0), b = get_global_id(1);
  if (i >= nx*ny) return;
  int ix = i / ny, iy = i % ny;
  size_t t = sliceOffset + (size_t)(ix + posx[b])*potNy + (iy + posy[b]);
  size_t k = (size_t)b*nx*ny + i;
  w[k] = cmul(w[k], trans[t]);
}

/* Fresnel propagator with the 2/3 band limit (as propagate_slow) */
__kernel void propagate(__global float2 *w, __global const float2 *px, __global const float2 *py,
                        __global const float *kx2, __global const float *ky2, float k2max, int nx, int ny) {
  int i = get_global_id(0), b = get_global_id(1);
  if (i >= nx*ny) return;
  int ix = i / ny, iy = i % ny;
  size_t k = (size_t)b*nx*ny + i;
  if (kx2[ix] < k2max && kx2[ix] + ky2[iy] < k2max)
    w[k] = cmul(cmul(w[k], py[iy]), px[ix]);
  else
    w[k] = (float2)(0.0f, 0.0f);
}

/* detector signals: one work group per wave; sums[b*(nd+1)+d], the last entry is the total intensity */
__kernel void detect(__global const float2 *w, __global const float *kx2, __global const float *ky2,
                     __global const float *k2in, __global const float *k2out,
                     __global const int *shx, __global const int *shy, int nd, int nx, int ny,
                     float scale, __global float *sums, __local float *acc) {
  int b = get_group_id(0), lid = get_local_id(0), ls = get_local_size(0);
  int n = nx*ny;
  __global const float2 *wb = w + (size_t)b*n;
  float s[17], c[17];  /* up to 16 detectors + total, Kahan summation */
  for (int d = 0; d <= nd; d++) { s[d] = 0.0f; c[d] = 0.0f; }
  for (int i = lid; i < n; i += ls) {
    int ix = i / ny, iy = i % ny;
    float2 v = wb[i];
    float inten = (v.x*v.x + v.y*v.y)*scale;
    float k2 = kx2[ix] + ky2[iy];
    float y, t;
    for (int d = 0; d < nd; d++) {
      if (k2 >= k2in[d] && k2 <= k2out[d]) {
        float val = inten;
        if (shx[d] != 0 || shy[d] != 0) {
          int jx = (ix + shx[d] + nx) % nx, jy = (iy + shy[d] + ny) % ny;
          float2 u = wb[jx*ny + jy];
          val = (u.x*u.x + u.y*u.y)*scale;
        }
        y = val - c[d]; t = s[d] + y; c[d] = (t - s[d]) - y; s[d] = t;
      }
    }
    float raw = v.x*v.x + v.y*v.y;  /* total intensity, unscaled */
    y = raw - c[nd]; t = s[nd] + y; c[nd] = (t - s[nd]) - y; s[nd] = t;
  }
  for (int d = 0; d <= nd; d++) {
    acc[lid] = s[d];
    barrier(CLK_LOCAL_MEM_FENCE);
    for (int o = ls/2; o > 0; o >>= 1) {
      if (lid < o) acc[lid] += acc[lid + o];
      barrier(CLK_LOCAL_MEM_FENCE);
    }
    if (lid == 0) sums[b*(nd+1) + d] = acc[0];
    barrier(CLK_LOCAL_MEM_FENCE);
  }
}

/* diffraction pattern |psi(k)|^2, fft-shifted (as collectIntensity) */
__kernel void diffpat(__global const float2 *w, __global float *out, int nx, int ny, float scale) {
  int i = get_global_id(0), b = get_global_id(1);
  if (i >= nx*ny) return;
  int ix = i / ny, iy = i % ny;
  float2 v = w[(size_t)b*nx*ny + i];
  out[(size_t)b*nx*ny + ((ix + nx/2) % nx)*ny + (iy + ny/2) % ny] = (v.x*v.x + v.y*v.y)*scale;
}
)CLC";

struct Device {
  cl_platform_id platform = nullptr;
  cl_device_id device = nullptr;
  cl_context ctx = nullptr;
  cl_command_queue queue = nullptr;
  cl_program program = nullptr;
  cl_kernel kInit = nullptr, kTransmit = nullptr, kPropagate = nullptr, kDetect = nullptr, kDiff = nullptr;
  std::string name;
  cl_ulong globalMem = 0, maxAlloc = 0;
  size_t maxWorkGroup = 256;
  bool active = false;

  // data on the device
  cl_mem trans = nullptr, probe = nullptr, waves = nullptr, px = nullptr, py = nullptr, kx2 = nullptr, ky2 = nullptr;
  cl_mem k2in = nullptr, k2out = nullptr, shx = nullptr, shy = nullptr, posx = nullptr, posy = nullptr;
  cl_mem sums = nullptr, diff = nullptr;
  int nx = 0, ny = 0, potNx = 0, potNy = 0, slices = 0, batch = 0, nd = 0;
  float k2max = 0;
  VkFFTApplication fft = {};
  bool fftReady = false;
  int fftBatch = 0;
} dev;

void release(cl_mem &m) {
  if (m) clReleaseMemObject(m);
  m = nullptr;
}

bool check(cl_int err, const char *what) {
  if (err == CL_SUCCESS) return true;
  std::printf("OpenCL error %d in %s\n", err, what);
  return false;
}

std::string deviceString(cl_device_id d, cl_device_info what) {
  size_t n = 0;
  clGetDeviceInfo(d, what, 0, nullptr, &n);
  std::string s(n, '\0');
  clGetDeviceInfo(d, what, n, &s[0], nullptr);
  while (!s.empty() && s.back() == '\0') s.pop_back();
  return s;
}

struct DevEntry {
  cl_platform_id p;
  cl_device_id d;
  int ip, id;
  bool gpu;
};

std::vector<DevEntry> allDevices() {
  std::vector<DevEntry> out;
  cl_uint np = 0;
  if (clGetPlatformIDs(0, nullptr, &np) != CL_SUCCESS || np == 0) return out;
  std::vector<cl_platform_id> ps(np);
  clGetPlatformIDs(np, ps.data(), nullptr);
  for (cl_uint ip = 0; ip < np; ip++) {
    cl_uint nd = 0;
    if (clGetDeviceIDs(ps[ip], CL_DEVICE_TYPE_ALL, 0, nullptr, &nd) != CL_SUCCESS || nd == 0) continue;
    std::vector<cl_device_id> ds(nd);
    clGetDeviceIDs(ps[ip], CL_DEVICE_TYPE_ALL, nd, ds.data(), nullptr);
    for (cl_uint id = 0; id < nd; id++) {
      cl_device_type t;
      clGetDeviceInfo(ds[id], CL_DEVICE_TYPE, sizeof(t), &t, nullptr);
      out.push_back({ps[ip], ds[id], (int)ip, (int)id, (t & (CL_DEVICE_TYPE_GPU | CL_DEVICE_TYPE_ACCELERATOR)) != 0});
    }
  }
  return out;
}

void destroyFFT() {
  if (dev.fftReady) deleteVkFFT(&dev.fft);
  dev.fftReady = false;
  dev.fft = {};
}

bool makeFFT(int batch) {
  if (dev.fftReady && dev.fftBatch == batch) return true;
  destroyFFT();
  VkFFTConfiguration cfg = {};
  cfg.FFTdim = 2;
  cfg.size[0] = (pfUINT)dev.ny;  // fastest index (iy)
  cfg.size[1] = (pfUINT)dev.nx;
  cfg.numberBatches = (pfUINT)batch;
  cfg.normalize = 1;  // the inverse transform is divided by nx*ny, like fft_normalize
  cfg.device = &dev.device;
  cfg.context = &dev.ctx;
  cfg.platform = &dev.platform;
  pfUINT bytes = (pfUINT)dev.nx * dev.ny * batch * sizeof(cl_float2);
  cfg.bufferSize = &bytes;
  VkFFTResult r = initializeVkFFT(&dev.fft, cfg);
  if (r != VKFFT_SUCCESS) {
    std::printf("VkFFT initialization failed (error %d)\n", (int)r);
    return false;
  }
  dev.fftReady = true;
  dev.fftBatch = batch;
  return true;
}

bool runFFT(int inverse) {
  VkFFTLaunchParams lp = {};
  lp.commandQueue = &dev.queue;
  lp.buffer = &dev.waves;
  VkFFTResult r = VkFFTAppend(&dev.fft, inverse ? 1 : -1, &lp);
  if (r != VKFFT_SUCCESS) {
    std::printf("VkFFT failed (error %d)\n", (int)r);
    return false;
  }
  return true;
}

cl_mem upload(const void *data, size_t bytes, cl_mem_flags flags = CL_MEM_READ_ONLY) {
  cl_int err;
  cl_mem m = clCreateBuffer(dev.ctx, flags | (data ? CL_MEM_COPY_HOST_PTR : 0), bytes, const_cast<void *>(data), &err);
  if (err != CL_SUCCESS) {
    std::printf("OpenCL: could not allocate %.1f MB on the device (error %d)\n", bytes / 1048576.0, err);
    return nullptr;
  }
  return m;
}

/* propagator and detectors, computed exactly as in propagate_slow / readFile */
bool setupPropagatorAndDetectors(MULS *muls) {
  const int nx = muls->nx, ny = muls->ny;
  const double ax = muls->resolutionX * nx, by = muls->resolutionY * ny;
  const double dz = muls->cz[0];
  const double scale = dz * 3.14159265358979;
  const double wavlen = wavelength(muls->v0);
  std::vector<cl_float2> px(nx), py(ny);
  std::vector<float> kx2(nx), ky2(ny);
  for (int i = 0; i < nx; i++) {
    float kx = (i > nx / 2) ? (float)(i - nx) / (float)ax : (float)i / (float)ax;
    kx2[i] = kx * kx;
    float t = (float)(scale * (kx2[i] * wavlen));
    px[i].s[0] = (float)cos(t);
    px[i].s[1] = (float)-sin(t);
  }
  for (int i = 0; i < ny; i++) {
    float ky = (i > ny / 2) ? (float)(i - ny) / (float)by : (float)i / (float)by;
    ky2[i] = ky * ky;
    float t = (float)(scale * (ky2[i] * wavlen));
    py[i].s[0] = (float)cos(t);
    py[i].s[1] = (float)-sin(t);
  }
  float k2max = (float)(nx / (2.0F * ax));
  if (ny / (2.0F * by) < k2max) k2max = (float)(ny / (2.0F * by));
  k2max = (float)(2.0 / 3.0 * k2max);
  dev.k2max = k2max * k2max;

  release(dev.px); release(dev.py); release(dev.kx2); release(dev.ky2);
  dev.px = upload(px.data(), nx * sizeof(cl_float2));
  dev.py = upload(py.data(), ny * sizeof(cl_float2));
  dev.kx2 = upload(kx2.data(), nx * sizeof(float));
  dev.ky2 = upload(ky2.data(), ny * sizeof(float));

  dev.nd = (muls->mode == STEM && !muls->detectors.empty()) ? muls->detectorNum : 0;
  if (dev.nd > 16) {
    std::printf("GPU: at most 16 detectors are supported, using the CPU\n");
    return false;
  }
  std::vector<float> kin(dev.nd + 1, 0.f), kout(dev.nd + 1, 0.f);
  std::vector<int> sx(dev.nd + 1, 0), sy(dev.nd + 1, 0);
  for (int i = 0; i < dev.nd; i++) {
    DetectorPtr d = muls->detectors[0][i];
    kin[i] = d->k2Inside;
    kout[i] = d->k2Outside;
    sx[i] = (int)d->shiftX;
    sy[i] = (int)d->shiftY;
  }
  release(dev.k2in); release(dev.k2out); release(dev.shx); release(dev.shy);
  dev.k2in = upload(kin.data(), kin.size() * sizeof(float));
  dev.k2out = upload(kout.data(), kout.size() * sizeof(float));
  dev.shx = upload(sx.data(), sx.size() * sizeof(int));
  dev.shy = upload(sy.data(), sy.size() * sizeof(int));
  return dev.px && dev.py && dev.kx2 && dev.ky2 && dev.k2in && dev.k2out && dev.shx && dev.shy;
}

bool allocateBatch(int batch) {
  if (batch <= dev.batch && dev.waves) return makeFFT(batch);
  release(dev.waves); release(dev.posx); release(dev.posy); release(dev.sums); release(dev.diff);
  size_t n = (size_t)dev.nx * dev.ny;
  dev.waves = upload(nullptr, n * batch * sizeof(cl_float2), CL_MEM_READ_WRITE);
  dev.posx = upload(nullptr, batch * sizeof(int));
  dev.posy = upload(nullptr, batch * sizeof(int));
  dev.sums = upload(nullptr, (size_t)batch * 17 * sizeof(float), CL_MEM_READ_WRITE);
  dev.diff = upload(nullptr, n * batch * sizeof(float), CL_MEM_READ_WRITE);
  if (!(dev.waves && dev.posx && dev.posy && dev.sums && dev.diff)) return false;
  dev.batch = batch;
  return makeFFT(batch);
}

size_t roundUp(size_t a, size_t b) { return (a + b - 1) / b * b; }

bool enqueue2D(cl_kernel k, int nb) {
  size_t n = (size_t)dev.nx * dev.ny;
  size_t local[2] = {64, 1};
  size_t global[2] = {roundUp(n, 64), (size_t)nb};
  return check(clEnqueueNDRangeKernel(dev.queue, k, 2, nullptr, global, local, 0, nullptr, nullptr), "kernel");
}

bool kTransmit(int slice, int nb) {
  cl_ulong offset = (cl_ulong)slice * dev.potNx * dev.potNy;
  clSetKernelArg(dev.kTransmit, 0, sizeof(cl_mem), &dev.waves);
  clSetKernelArg(dev.kTransmit, 1, sizeof(cl_mem), &dev.trans);
  clSetKernelArg(dev.kTransmit, 2, sizeof(int), &dev.nx);
  clSetKernelArg(dev.kTransmit, 3, sizeof(int), &dev.ny);
  clSetKernelArg(dev.kTransmit, 4, sizeof(int), &dev.potNy);
  clSetKernelArg(dev.kTransmit, 5, sizeof(cl_mem), &dev.posx);
  clSetKernelArg(dev.kTransmit, 6, sizeof(cl_mem), &dev.posy);
  clSetKernelArg(dev.kTransmit, 7, sizeof(cl_ulong), &offset);
  return enqueue2D(dev.kTransmit, nb);
}

bool kPropagate(int nb) {
  clSetKernelArg(dev.kPropagate, 0, sizeof(cl_mem), &dev.waves);
  clSetKernelArg(dev.kPropagate, 1, sizeof(cl_mem), &dev.px);
  clSetKernelArg(dev.kPropagate, 2, sizeof(cl_mem), &dev.py);
  clSetKernelArg(dev.kPropagate, 3, sizeof(cl_mem), &dev.kx2);
  clSetKernelArg(dev.kPropagate, 4, sizeof(cl_mem), &dev.ky2);
  clSetKernelArg(dev.kPropagate, 5, sizeof(float), &dev.k2max);
  clSetKernelArg(dev.kPropagate, 6, sizeof(int), &dev.nx);
  clSetKernelArg(dev.kPropagate, 7, sizeof(int), &dev.ny);
  return enqueue2D(dev.kPropagate, nb);
}

bool kDetect(int nb, float scale, std::vector<float> &out) {
  size_t ls = 256;
  while (ls > dev.maxWorkGroup) ls /= 2;
  clSetKernelArg(dev.kDetect, 0, sizeof(cl_mem), &dev.waves);
  clSetKernelArg(dev.kDetect, 1, sizeof(cl_mem), &dev.kx2);
  clSetKernelArg(dev.kDetect, 2, sizeof(cl_mem), &dev.ky2);
  clSetKernelArg(dev.kDetect, 3, sizeof(cl_mem), &dev.k2in);
  clSetKernelArg(dev.kDetect, 4, sizeof(cl_mem), &dev.k2out);
  clSetKernelArg(dev.kDetect, 5, sizeof(cl_mem), &dev.shx);
  clSetKernelArg(dev.kDetect, 6, sizeof(cl_mem), &dev.shy);
  clSetKernelArg(dev.kDetect, 7, sizeof(int), &dev.nd);
  clSetKernelArg(dev.kDetect, 8, sizeof(int), &dev.nx);
  clSetKernelArg(dev.kDetect, 9, sizeof(int), &dev.ny);
  clSetKernelArg(dev.kDetect, 10, sizeof(float), &scale);
  clSetKernelArg(dev.kDetect, 11, sizeof(cl_mem), &dev.sums);
  clSetKernelArg(dev.kDetect, 12, ls * sizeof(float), nullptr);
  size_t global = ls * nb;
  if (!check(clEnqueueNDRangeKernel(dev.queue, dev.kDetect, 1, nullptr, &global, &ls, 0, nullptr, nullptr), "detect"))
    return false;
  out.resize((size_t)nb * (dev.nd + 1));
  return check(clEnqueueReadBuffer(dev.queue, dev.sums, CL_TRUE, 0, out.size() * sizeof(float), out.data(), 0,
                                   nullptr, nullptr), "read detector signals");
}

bool kDiff(int nb, float scale, float *host) {
  clSetKernelArg(dev.kDiff, 0, sizeof(cl_mem), &dev.waves);
  clSetKernelArg(dev.kDiff, 1, sizeof(cl_mem), &dev.diff);
  clSetKernelArg(dev.kDiff, 2, sizeof(int), &dev.nx);
  clSetKernelArg(dev.kDiff, 3, sizeof(int), &dev.ny);
  clSetKernelArg(dev.kDiff, 4, sizeof(float), &scale);
  if (!enqueue2D(dev.kDiff, nb)) return false;
  return check(clEnqueueReadBuffer(dev.queue, dev.diff, CL_TRUE, 0, (size_t)nb * dev.nx * dev.ny * sizeof(float), host,
                                   0, nullptr, nullptr), "read diffraction patterns");
}

/* output index/indices of a slice, as in collectIntensity */
int outputTargets(MULS *muls, int slice, int *targets) {
  int tCount = (int)(ceil((double)((muls->slices * muls->cellDiv) / muls->outputInterval)));
  int last = muls->slices * muls->cellDiv - 1, n = 0;
  if (muls->outputInterval <= 0) {
    if (slice == last) targets[n++] = 0;
    return n;
  }
  if (((slice + 1) % muls->outputInterval == 0) && ((slice + 1) / muls->outputInterval - 1 < tCount))
    targets[n++] = (slice + 1) / muls->outputInterval - 1;
  else if (slice == last) targets[n++] = tCount;  /* final thickness, not an intermediate one */
  return n;
}

}  // namespace

int gpuListDevices() {
  std::vector<DevEntry> ds = allDevices();
  if (ds.empty()) {
    std::printf("No OpenCL devices found.\n");
    return 0;
  }
  for (const DevEntry &e : ds) {
    cl_ulong mem = 0;
    clGetDeviceInfo(e.d, CL_DEVICE_GLOBAL_MEM_SIZE, sizeof(mem), &mem, nullptr);
    std::printf("platform %d, device %d: %s (%s, %.1f GB, %s)\n", e.ip, e.id,
                deviceString(e.d, CL_DEVICE_NAME).c_str(), deviceString(e.d, CL_DEVICE_VERSION).c_str(),
                mem / 1073741824.0, e.gpu ? "GPU" : "CPU");
  }
  return (int)ds.size();
}

bool gpuActive() { return dev.active; }
std::string gpuDeviceName() { return dev.name; }

bool gpuInit(MULS *muls) {
  if (dev.active) return true;
  if (gpuSettings.use == 0) return false;
  std::vector<DevEntry> ds = allDevices();
  const DevEntry *pick = nullptr;
  for (const DevEntry &e : ds) {
    if (gpuSettings.platform >= 0 && e.ip != gpuSettings.platform) continue;
    if (gpuSettings.device >= 0 && e.id != gpuSettings.device) continue;
    bool explicitChoice = gpuSettings.device >= 0;
    if (!e.gpu && !gpuSettings.allowCpuDevice && !explicitChoice) continue;
    if (!pick || (e.gpu && !pick->gpu)) pick = &e;
  }
  if (!pick) {
    if (gpuSettings.use == 1) std::printf("GPU requested, but no suitable OpenCL device was found.\n");
    else if (muls->printLevel > 0) std::printf("* GPU:                  none found, using the CPU\n");
    return false;
  }
  cl_int err;
  dev.platform = pick->p;
  dev.device = pick->d;
  dev.name = deviceString(dev.device, CL_DEVICE_NAME);
  clGetDeviceInfo(dev.device, CL_DEVICE_GLOBAL_MEM_SIZE, sizeof(dev.globalMem), &dev.globalMem, nullptr);
  clGetDeviceInfo(dev.device, CL_DEVICE_MAX_MEM_ALLOC_SIZE, sizeof(dev.maxAlloc), &dev.maxAlloc, nullptr);
  clGetDeviceInfo(dev.device, CL_DEVICE_MAX_WORK_GROUP_SIZE, sizeof(dev.maxWorkGroup), &dev.maxWorkGroup, nullptr);
  dev.ctx = clCreateContext(nullptr, 1, &dev.device, nullptr, nullptr, &err);
  if (!check(err, "clCreateContext")) return false;
  dev.queue = clCreateCommandQueue(dev.ctx, dev.device, 0, &err);
  if (!check(err, "clCreateCommandQueue")) return false;
  const char *src = kKernels;
  dev.program = clCreateProgramWithSource(dev.ctx, 1, &src, nullptr, &err);
  if (!check(err, "clCreateProgramWithSource")) return false;
  err = clBuildProgram(dev.program, 1, &dev.device, "-cl-mad-enable", nullptr, nullptr);
  if (err != CL_SUCCESS) {
    size_t n = 0;
    clGetProgramBuildInfo(dev.program, dev.device, CL_PROGRAM_BUILD_LOG, 0, nullptr, &n);
    std::string log(n, '\0');
    clGetProgramBuildInfo(dev.program, dev.device, CL_PROGRAM_BUILD_LOG, n, &log[0], nullptr);
    std::printf("OpenCL kernels did not compile:\n%s\n", log.c_str());
    return false;
  }
  dev.kInit = clCreateKernel(dev.program, "init_waves", &err);
  dev.kTransmit = clCreateKernel(dev.program, "transmit", &err);
  dev.kPropagate = clCreateKernel(dev.program, "propagate", &err);
  dev.kDetect = clCreateKernel(dev.program, "detect", &err);
  dev.kDiff = clCreateKernel(dev.program, "diffpat", &err);
  if (!check(err, "clCreateKernel")) return false;
  dev.active = true;
  if (muls->printLevel > 0)
    std::printf("* GPU:                  %s (%.1f GB, OpenCL + VkFFT)\n", dev.name.c_str(), dev.globalMem / 1073741824.0);
  return true;
}

void gpuShutdown() {
  destroyFFT();
  for (cl_mem *m : {&dev.trans, &dev.probe, &dev.waves, &dev.px, &dev.py, &dev.kx2, &dev.ky2, &dev.k2in, &dev.k2out,
                    &dev.shx, &dev.shy, &dev.posx, &dev.posy, &dev.sums, &dev.diff})
    release(*m);
  for (cl_kernel k : {dev.kInit, dev.kTransmit, dev.kPropagate, dev.kDetect, dev.kDiff})
    if (k) clReleaseKernel(k);
  if (dev.program) clReleaseProgram(dev.program);
  if (dev.queue) clReleaseCommandQueue(dev.queue);
  if (dev.ctx) clReleaseContext(dev.ctx);
  dev = Device();
}

bool gpuUploadSlices(MULS *muls) {
  if (!dev.active) return false;
  dev.nx = muls->nx;
  dev.ny = muls->ny;
  dev.potNx = muls->potNx;
  dev.potNy = muls->potNy;
  dev.slices = muls->slices;
  size_t bytes = (size_t)muls->slices * muls->potNx * muls->potNy * sizeof(cl_float2);
  release(dev.trans);
  dev.trans = upload(muls->trans[0][0], bytes);
  if (!dev.trans) return false;
  return setupPropagatorAndDetectors(muls);
}

int gpuBatchSize(MULS *muls) {
  if (gpuSettings.batch > 0) return gpuSettings.batch;
  size_t perWave = (size_t)muls->nx * muls->ny * (sizeof(cl_float2) * 2 + sizeof(float));  // wave, FFT scratch, diffpat
  size_t potential = (size_t)muls->slices * muls->potNx * muls->potNy * sizeof(cl_float2);
  size_t avail = dev.globalMem > potential ? (size_t)((dev.globalMem - potential) * 0.6) : 0;
  size_t byAlloc = dev.maxAlloc / ((size_t)muls->nx * muls->ny * sizeof(cl_float2));
  size_t b = avail / perWave;
  if (b > byAlloc) b = byAlloc;
  if (b > 256) b = 256;
  if (b < 1) b = 1;
  return (int)b;
}

bool gpuRunSTEMBatch(MULS *muls, fftwf_complex *probe, int nb, const int *posx, const int *posy,
                     const int *detPosX, const int *detPosY, double *intensity, float *diffpat) {
  if (!dev.active || !allocateBatch(nb)) return false;
  const int n = dev.nx * dev.ny;
  // probe and positions
  if (!dev.probe) dev.probe = upload(nullptr, n * sizeof(cl_float2));
  clEnqueueWriteBuffer(dev.queue, dev.probe, CL_FALSE, 0, n * sizeof(cl_float2), probe, 0, nullptr, nullptr);
  clEnqueueWriteBuffer(dev.queue, dev.posx, CL_FALSE, 0, nb * sizeof(int), posx, 0, nullptr, nullptr);
  clEnqueueWriteBuffer(dev.queue, dev.posy, CL_FALSE, 0, nb * sizeof(int), posy, 0, nullptr, nullptr);
  clSetKernelArg(dev.kInit, 0, sizeof(cl_mem), &dev.waves);
  clSetKernelArg(dev.kInit, 1, sizeof(cl_mem), &dev.probe);
  clSetKernelArg(dev.kInit, 2, sizeof(int), &n);
  if (!enqueue2D(dev.kInit, nb)) return false;

  const float detScale = (float)(muls->electronScale / ((double)n * n));
  const float diffScale = (float)(1.0 / sqrt((double)n));
  std::vector<float> sums;
  for (int i = 0; i < nb; i++) intensity[i] = 0;
  for (int mRepeat = 0; mRepeat < muls->mulsRepeat1; mRepeat++) {
    for (int islice = 0; islice < muls->slices; islice++) {
      const int sliceIndex = muls->totalSliceCount + mRepeat * muls->slices + islice;
      if (!kTransmit(islice, nb) || !runFFT(0) || !kPropagate(nb)) return false;
      int targets[2];
      int nt = outputTargets(muls, sliceIndex, targets);
      const bool lastOfCall = (mRepeat == muls->mulsRepeat1 - 1) && (islice == muls->slices - 1);
      if (nt > 0 || lastOfCall) {
        if (!kDetect(nb, detScale, sums)) return false;
        for (int k = 0; k < nt; k++) {
          if (targets[k] >= (int)muls->detectors.size()) continue;
          std::vector<double> s(dev.nd);
          for (int b = 0; b < nb; b++) {
            for (int d = 0; d < dev.nd; d++) s[d] = sums[(size_t)b * (dev.nd + 1) + d];
            storeDetectorSums(muls, targets[k], detPosX[b], detPosY[b], s.data());
          }
        }
        if (lastOfCall) {
          // integrated intensity (Parseval): sum |psi(r)|^2 / N = sum |Psi(k)|^2 / N^2
          for (int b = 0; b < nb; b++) intensity[b] = sums[(size_t)b * (dev.nd + 1) + dev.nd] / ((double)n * n);
          if (diffpat && !kDiff(nb, diffScale, diffpat)) return false;
        }
      }
      if (!runFFT(1)) return false;
    }
  }
  return check(clFinish(dev.queue), "clFinish");
}

bool gpuRunMulsSingle(MULS *muls, WavePtr wave) {
  if (!dev.active || !allocateBatch(1)) return false;
  const int n = dev.nx * dev.ny;
  clEnqueueWriteBuffer(dev.queue, dev.posx, CL_FALSE, 0, sizeof(int), &wave->iPosX, 0, nullptr, nullptr);
  clEnqueueWriteBuffer(dev.queue, dev.posy, CL_FALSE, 0, sizeof(int), &wave->iPosY, 0, nullptr, nullptr);
  clEnqueueWriteBuffer(dev.queue, dev.waves, CL_TRUE, 0, n * sizeof(cl_float2), wave->wave[0], 0, nullptr, nullptr);
  for (int mRepeat = 0; mRepeat < muls->mulsRepeat1; mRepeat++) {
    for (int islice = 0; islice < muls->slices; islice++) {
      const int sliceIndex = muls->totalSliceCount + mRepeat * muls->slices + islice;
      const int absolute_slice = muls->totalSliceCount + islice;
      if (!kTransmit(islice, 1) || !runFFT(0) || !kPropagate(1)) return false;
      int targets[2];
      bool output = outputTargets(muls, sliceIndex, targets) > 0;
      wave->thickness = (absolute_slice + 1) * muls->sliceThickness;
      if (output || muls->lbeams) {
        clEnqueueReadBuffer(dev.queue, dev.waves, CL_TRUE, 0, n * sizeof(cl_float2), wave->wave[0], 0, nullptr, nullptr);
        collectIntensity(muls, wave, sliceIndex);
        if (muls->mode != STEM) writeBeams(muls, wave, islice, absolute_slice);
      }
      if (!runFFT(1)) return false;
      if (output && ((muls->mode == TEM) || ((muls->mode == CBED) && (muls->saveLevel > 1)))) {
        clEnqueueReadBuffer(dev.queue, dev.waves, CL_TRUE, 0, n * sizeof(cl_float2), wave->wave[0], 0, nullptr, nullptr);
        interimWave(muls, wave, sliceIndex);
      }
    }
  }
  return check(clEnqueueReadBuffer(dev.queue, dev.waves, CL_TRUE, 0, n * sizeof(cl_float2), wave->wave[0], 0, nullptr,
                                   nullptr), "read wave");
}
