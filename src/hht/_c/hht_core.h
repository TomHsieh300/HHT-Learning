/*
 * Compiled core of the hht package: the numerical kernels behind hht.emd, hht.eemd, hht.ceemdan and friends.
 *
 * Contract of every function in this header:
 *
 *  - The core never allocates, never frees and never returns a pointer. Every buffer is allocated by the
 *    caller, who also owns it afterwards; the core only reads the "const" ones and writes the others, inside
 *    the sizes documented below. There is no global or static mutable state, so any number of calls may run
 *    at once on different buffers (the Python side runs them from several threads).
 *  - Every function returns a status: HHT_OK, or a negative HHT_E_* code. A status other than HHT_OK leaves
 *    the output buffers in an unspecified (but initialised-by-the-caller) state; nothing leaks, because
 *    nothing was acquired.
 *  - Sizes and indices are int64_t. Signals are rows of n doubles in row-major order.
 *  - The scratch buffers are sized by hht_scratch_doubles(n) and hht_scratch_ints(n); a scratch buffer must
 *    not be shared by calls that run at the same time.
 *  - Preconditions that the caller guarantees (the Python layer validates them once, where data enters):
 *    n >= 0, rows >= 0, all samples finite, t has n entries. t being strictly increasing is NOT assumed:
 *    a spline through knots that are not increasing returns HHT_E_KNOT_ORDER.
 */
#ifndef HHT_CORE_H
#define HHT_CORE_H

#include <stdint.h>

#ifdef _WIN32
#define HHT_API __declspec(dllexport)
#else
#define HHT_API __attribute__((visibility("default")))
#endif

#define HHT_ABI_VERSION 1

enum hht_status {
    HHT_OK = 0,
    HHT_E_FEW_KNOTS = -1,   /* an envelope or spline needs at least 2 knots */
    HHT_E_KNOT_ORDER = -2   /* knot positions are not strictly increasing */
};

enum hht_stopping { HHT_STOP_SD = 0, HHT_STOP_RILLING = 1 };
enum hht_boundary { HHT_BOUNDARY_MIRROR = 0, HHT_BOUNDARY_NONE = 1 };
enum hht_interpolation { HHT_INTERP_CUBIC = 0, HHT_INTERP_LINEAR = 1 };

/* How one IMF is sifted: the fields of hht.EMDOptions plus sd_threshold and max_sifts. */
typedef struct hht_options {
    int32_t stopping;       /* enum hht_stopping */
    int32_t boundary;       /* enum hht_boundary */
    int32_t interpolation;  /* enum hht_interpolation */
    int32_t max_sifts;      /* hard cap on sifting iterations per IMF */
    double sd_threshold;    /* stopping == HHT_STOP_SD */
    double theta1, theta2, alpha; /* stopping == HHT_STOP_RILLING */
} hht_options;

/* ABI version of the library, compared by the loader with HHT_ABI_VERSION of the header it was written for. */
HHT_API int32_t hht_abi_version(void);

/* Number of doubles / int64_t that a scratch buffer must hold for signals of n samples. */
HHT_API int64_t hht_scratch_doubles(int64_t n);
HHT_API int64_t hht_scratch_ints(int64_t n);

/*
 * Interior strict local extrema of x[0..n). A plateau is one extremum at its last sample.
 * mx and mn each have room for n indices; counts[0] receives the number of maxima, counts[1] of minima.
 */
HHT_API int hht_find_extrema(const double *x, int64_t n, int64_t *mx, int64_t *mn, int64_t *counts);

/*
 * Natural cubic spline through (xk, yk), nk >= 2 knots, evaluated at xq[0..nq) into out[0..nq).
 * scratch has room for 4 * nk doubles. Returns HHT_E_FEW_KNOTS or HHT_E_KNOT_ORDER for bad knots.
 */
HHT_API int hht_spline(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out,
                       double *scratch);

/*
 * The first IMF of every row of Y (rows x n): h[r] = sift(Y[r]) into H (rows x n), the number of sifting
 * iterations into n_sifts[rows]. t holds the n sample times.
 */
HHT_API int hht_sift_rows(const double *Y, int64_t rows, int64_t n, const double *t, const hht_options *opts,
                          double *H, int64_t *n_sifts, double *scratch, int64_t *iscratch);

/*
 * EMD of every row of Y, at most k_max IMFs each.
 *   imfs     rows x k_max x n   IMFs of row r at imfs[r][0..counts[r]); the remaining slots are set to zero
 *   residue  rows x n           what is left of the row
 *   counts   rows               number of IMFs found
 *   n_sifts  rows x k_max       sifting iterations of each IMF found (unused slots set to zero)
 *   energy   rows               in: sum of squares of the ORIGINAL signal of that row, or a negative value
 *                               to take it from Y[r]; out: the value used. It lets a caller that found
 *                               counts[r] == k_max call again on the residue to get the following IMFs.
 */
HHT_API int hht_emd_rows(const double *Y, int64_t rows, int64_t n, const double *t, int64_t k_max,
                         const hht_options *opts, double *energy, double *imfs, double *residue, int64_t *counts,
                         int64_t *n_sifts, double *scratch, int64_t *iscratch);

#endif
