/* fft_compat.cpp - pocketfft implementation of the FFTW subset used by stem3 */
#include "fft_compat.h"

#ifndef QSTEM_USE_FFTW
#include <complex>
#include <cstring>
#include <new>
#ifdef _WIN32
#include <malloc.h>
#endif

#include "../third_party/pocketfft/pocketfft_hdronly.h"

void *fftw_malloc(std::size_t n) {
  // 64 byte alignment for SIMD; std::aligned_alloc needs a multiple of the alignment
  std::size_t m = (n + 63) / 64 * 64;
  if (m == 0) m = 64;
#if defined(_WIN32)
  return _aligned_malloc(m, 64);
#else
  void *p = nullptr;
  if (posix_memalign(&p, 64, m) != 0) return nullptr;
  return p;
#endif
}

void fftw_free(void *p) {
#if defined(_WIN32)
  _aligned_free(p);
#else
  std::free(p);
#endif
}

static qstem_fft_plan_s *make_plan(int rank, const int *n, int howmany, int dist, void *in, void *out, int sign,
                                   bool single) {
  qstem_fft_plan_s *p = new qstem_fft_plan_s;
  std::ptrdiff_t total = 1;
  for (int i = 0; i < rank; i++) {
    p->shape.push_back(static_cast<std::size_t>(n[i]));
    total *= n[i];
  }
  p->howmany = howmany;
  p->dist = dist > 0 ? dist : total;
  p->sign = sign;
  p->single = single;
  p->in = in;
  p->out = out;
  return p;
}

template <typename T>
static void run(const qstem_fft_plan_s *p, void *in, void *out) {
  const std::size_t rank = p->shape.size();
  pocketfft::shape_t shape(p->shape.begin(), p->shape.end());
  pocketfft::stride_t stride(rank);
  std::ptrdiff_t s = sizeof(std::complex<T>);
  for (std::size_t i = rank; i-- > 0;) {
    stride[i] = s;
    s *= static_cast<std::ptrdiff_t>(shape[i]);
  }
  pocketfft::shape_t axes(rank);
  for (std::size_t i = 0; i < rank; i++) axes[i] = i;
  std::complex<T> *a = reinterpret_cast<std::complex<T> *>(in);
  std::complex<T> *b = reinterpret_cast<std::complex<T> *>(out);
  for (int k = 0; k < p->howmany; k++) {
    pocketfft::c2c(shape, stride, stride, axes, p->sign == FFTW_FORWARD, a + k * p->dist, b + k * p->dist, T(1), 1);
  }
}

fftw_plan fftw_plan_dft_2d(int n0, int n1, fftw_complex *in, fftw_complex *out, int sign, unsigned) {
  int n[2] = {n0, n1};
  return make_plan(2, n, 1, 0, in, out, sign, false);
}
fftw_plan fftw_plan_dft_3d(int n0, int n1, int n2, fftw_complex *in, fftw_complex *out, int sign, unsigned) {
  int n[3] = {n0, n1, n2};
  return make_plan(3, n, 1, 0, in, out, sign, false);
}
fftw_plan fftw_plan_many_dft(int rank, const int *n, int howmany, fftw_complex *in, const int *, int, int idist,
                             fftw_complex *out, const int *, int, int, int sign, unsigned) {
  return make_plan(rank, n, howmany, idist, in, out, sign, false);
}
fftwf_plan fftwf_plan_dft_2d(int n0, int n1, fftwf_complex *in, fftwf_complex *out, int sign, unsigned) {
  int n[2] = {n0, n1};
  return make_plan(2, n, 1, 0, in, out, sign, true);
}
fftwf_plan fftwf_plan_dft_3d(int n0, int n1, int n2, fftwf_complex *in, fftwf_complex *out, int sign, unsigned) {
  int n[3] = {n0, n1, n2};
  return make_plan(3, n, 1, 0, in, out, sign, true);
}
fftwf_plan fftwf_plan_many_dft(int rank, const int *n, int howmany, fftwf_complex *in, const int *, int, int idist,
                               fftwf_complex *out, const int *, int, int, int sign, unsigned) {
  return make_plan(rank, n, howmany, idist, in, out, sign, true);
}

void fftw_execute(const fftw_plan p) {
  if (p->single)
    run<float>(p, p->in, p->out);
  else
    run<double>(p, p->in, p->out);
}
void fftw_execute_dft(const fftw_plan p, fftw_complex *in, fftw_complex *out) { run<double>(p, in, out); }
void fftwf_execute_dft(const fftwf_plan p, fftwf_complex *in, fftwf_complex *out) { run<float>(p, in, out); }
void fftw_destroy_plan(fftw_plan p) { delete p; }
#endif
