/* Shared by the translation units of the core; not part of the interface of hht_core.h. */
#ifndef HHT_INTERNAL_H
#define HHT_INTERNAL_H

#include <stddef.h>

#include "hht_core.h"

/* Slack for the knots added by the boundary extension (at most 2 on each side). */
#define HHT_KNOT_SLACK 8

/*
 * The scratch buffer is one allocation cut into arrays, so an overrun from one array into the next stays inside
 * the allocation and a memory checker cannot see it. Built with AddressSanitizer, every array is followed by a
 * poisoned gap, which turns such an overrun into a report. Otherwise the gap is empty and costs nothing.
 */
#if defined(__SANITIZE_ADDRESS__)
#include <sanitizer/asan_interface.h>
#define HHT_GAP 8 /* doubles or int64_t; a multiple of the 8-byte shadow granule */
#define HHT_POISON(p, count) ASAN_POISON_MEMORY_REGION((p), (size_t)(count) * sizeof(*(p)))
#define HHT_UNPOISON(p, count) ASAN_UNPOISON_MEMORY_REGION((p), (size_t)(count) * sizeof(*(p)))
#else
#define HHT_GAP 0
#define HHT_POISON(p, count) ((void)(p), (void)(count))
#define HHT_UNPOISON(p, count) ((void)(p), (void)(count))
#endif

/* A complex number; an array of them has the layout of interleaved (real, imaginary) doubles. */
typedef struct hht_cplx {
    double re, im;
} hht_cplx;

/* Hands out `length` elements of *cursor and advances it past them and the guard gap that follows (poisoned). */
double *hht_take_doubles(double **cursor, int64_t length);
int64_t *hht_take_ints(int64_t **cursor, int64_t length);

/* The pointers into the caller's scratch buffers that one sifting needs. */
typedef struct hht_scratch {
    double *kx, *ky, *h, *m, *cp, *dp; /* knots, spacings, second derivatives, Thomas coefficients: n + slack each */
    double *upper, *lower, *mean;      /* the two envelopes and their mean: n each */
    int64_t *maxima, *minima;          /* extrema indices: n + slack each */
} hht_scratch;

hht_scratch hht_scratch_bind(int64_t n, double *doubles, int64_t *ints);
/* Makes the gaps of a bound scratch ordinary memory again, before the caller frees or reuses it. */
void hht_scratch_unbind(const hht_scratch *w, int64_t n);

/* Interpolation of the knots (xk, yk) at xq. nk >= 2 unless noted. Scratch: 4 * nk doubles for the cubic. */
int hht_cubic(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out,
              double *h, double *m, double *cp, double *dp);
int hht_linear(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out);

/* The envelope through the extrema idx[0..count) of x, over the sample times t[0..n), into out[0..n). */
int hht_envelope(const hht_scratch *w, const double *t, const double *x, int64_t n, const int64_t *idx,
                 int64_t count, const hht_options *opts, double *out);

/* One IMF of x into h (n values); *done receives the number of sifting iterations. */
int hht_sift(const hht_scratch *w, const double *t, const double *x, int64_t n, const hht_options *opts, double *h,
             int64_t *done);

double hht_sum_squares(const double *a, int64_t n);

/* fft.c: DFT of any length n >= 1 in place, from a plan built by hht_plan_build; work has hht_fft_work_doubles(n)
 * doubles. The inverse includes the factor 1 / n. */
int64_t hht_fft_work_doubles(int64_t n);
void hht_fft_forward(const double *plan, int64_t n, hht_cplx *x, hht_cplx *work);
void hht_fft_inverse(const double *plan, int64_t n, hht_cplx *x, hht_cplx *work);

/* analytic.c: the analytic signal of x[0..n) into z, with a work buffer for the FFT. */
void hht_analytic_row(const double *plan, int64_t n, const double *x, hht_cplx *z, hht_cplx *work);

/* phase.c: the phase of a signal and what is read from it. */
void hht_unwrapped_phase(const hht_cplx *z, int64_t n, double *phase);              /* unwrap(angle(z)) */
void hht_frequency(const double *phase, int64_t n, double inv_dt, double *freq);   /* central differences */
void hht_phase_rate(const double *phase, int64_t n, double dt, int64_t lag, double *freq);
double hht_median(double *a, int64_t n); /* n >= 1; reorders a */

#endif
