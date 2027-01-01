/*
 * fft_compat.h - FFT backend for stem3.
 *
 * stem3 was written against the FFTW3 API.  If QSTEM_USE_FFTW is defined,
 * FFTW3 is used directly.  Otherwise this header provides the small part
 * of the FFTW3 API that stem3 uses, implemented with the header-only
 * pocketfft library (third_party/pocketfft, BSD licence), so that stem3
 * builds on any platform without external libraries.
 *
 * Conventions follow FFTW: row-major arrays, unnormalized transforms,
 * FFTW_FORWARD = exp(-i...), FFTW_BACKWARD = exp(+i...).
 */
#ifndef FFT_COMPAT_H
#define FFT_COMPAT_H

#ifdef QSTEM_USE_FFTW
#include <fftw3.h>
#else

#include <cstddef>
#include <cstdlib>
#include <vector>

typedef double fftw_complex[2];
typedef float fftwf_complex[2];

#define FFTW_FORWARD (-1)
#define FFTW_BACKWARD (+1)
#define FFTW_MEASURE (0U)
#define FFTW_ESTIMATE (1U << 6)
#define FFTW_PATIENT (1U << 5)

struct qstem_fft_plan_s {
  std::vector<std::size_t> shape;  // dimensions of one transform
  int howmany;                     // number of transforms
  std::ptrdiff_t dist;             // elements between transforms
  int sign;
  bool single;
  void *in, *out;
};
typedef qstem_fft_plan_s *fftw_plan;
typedef qstem_fft_plan_s *fftwf_plan;

void *fftw_malloc(std::size_t n);
void fftw_free(void *p);
inline void *fftwf_malloc(std::size_t n) { return fftw_malloc(n); }
inline void fftwf_free(void *p) { fftw_free(p); }

fftw_plan fftw_plan_dft_2d(int n0, int n1, fftw_complex *in, fftw_complex *out, int sign, unsigned flags);
fftw_plan fftw_plan_dft_3d(int n0, int n1, int n2, fftw_complex *in, fftw_complex *out, int sign, unsigned flags);
fftw_plan fftw_plan_many_dft(int rank, const int *n, int howmany, fftw_complex *in, const int *inembed,
                             int istride, int idist, fftw_complex *out, const int *onembed, int ostride,
                             int odist, int sign, unsigned flags);
fftwf_plan fftwf_plan_dft_2d(int n0, int n1, fftwf_complex *in, fftwf_complex *out, int sign, unsigned flags);
fftwf_plan fftwf_plan_dft_3d(int n0, int n1, int n2, fftwf_complex *in, fftwf_complex *out, int sign, unsigned flags);
fftwf_plan fftwf_plan_many_dft(int rank, const int *n, int howmany, fftwf_complex *in, const int *inembed,
                               int istride, int idist, fftwf_complex *out, const int *onembed, int ostride,
                               int odist, int sign, unsigned flags);
void fftw_execute(const fftw_plan p);
void fftw_execute_dft(const fftw_plan p, fftw_complex *in, fftw_complex *out);
void fftwf_execute_dft(const fftwf_plan p, fftwf_complex *in, fftwf_complex *out);
inline void fftwf_execute(const fftwf_plan p) { fftw_execute(p); }
void fftw_destroy_plan(fftw_plan p);
inline void fftwf_destroy_plan(fftwf_plan p) { fftw_destroy_plan(p); }
inline void fftw_cleanup() {}
inline void fftwf_cleanup() {}
inline int fftw_init_threads() { return 1; }
inline void fftw_plan_with_nthreads(int) {}

#endif  // QSTEM_USE_FFTW
#endif  // FFT_COMPAT_H
