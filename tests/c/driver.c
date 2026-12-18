/*
 * Standalone driver of the compiled core, for the memory checkers (AddressSanitizer, UBSan, LeakSanitizer,
 * valgrind). CPython is not involved, so every report is about the core. Every buffer is allocated with exactly
 * the size the interface documents, so an overrun of even one element is out of bounds for the checker; every
 * buffer is freed before the driver exits, so anything the checker reports as leaked is the core's.
 *
 * Build and run: tests/c/run_sanitizers.sh   Exit status 0 and the line "driver: ok" mean no check failed.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hht_core.h"

static int failures;

#define CHECK(cond)                                                                   \
    do {                                                                              \
        if (!(cond)) {                                                                \
            fprintf(stderr, "driver: check failed at line %d: %s\n", __LINE__, #cond); \
            failures++;                                                               \
        }                                                                             \
    } while (0)

/* malloc of exactly `count` elements (never a null pointer, so that zero-size buffers are still distinct). */
static void *exact(size_t count, size_t size) {
    size_t bytes = count * size;
    return malloc(bytes > 0 ? bytes : 1);
}

static double uniform(unsigned *state) {
    *state = *state * 1664525u + 1013904223u;
    return ((*state >> 8) & 0xFFFF) / 65535.0 - 0.5;
}

static void fill_signal(double *x, int64_t n, unsigned seed) {
    unsigned state = seed;
    for (int64_t j = 0; j < n; j++) x[j] = sin(0.31 * (double)j) + 0.5 * sin(0.9 * (double)j + 0.4) + 0.4 * uniform(&state);
}

static void fill_times(double *t, int64_t n) {
    for (int64_t j = 0; j < n; j++) t[j] = 0.01 * (double)j;
}

static hht_options options(int stopping, int boundary, int interpolation) {
    hht_options o = {stopping, boundary, interpolation, 100, 0.05, 0.05, 0.5, 0.05};
    return o;
}

/* emd_rows and sift_rows on exact-size buffers; checks the reconstruction of every row. */
static void run_emd(int64_t rows, int64_t n, int64_t k_max, hht_options opts) {
    double *Y = exact((size_t)(rows * n), sizeof(double)), *t = exact((size_t)n, sizeof(double));
    double *imfs = exact((size_t)(rows * k_max * n), sizeof(double)), *res = exact((size_t)(rows * n), sizeof(double));
    double *energy = exact((size_t)rows, sizeof(double)), *H = exact((size_t)(rows * n), sizeof(double));
    int64_t *counts = exact((size_t)rows, sizeof(int64_t)), *sifts = exact((size_t)(rows * k_max), sizeof(int64_t));
    int64_t *row_sifts = exact((size_t)rows, sizeof(int64_t));
    double *scratch = exact((size_t)hht_scratch_doubles(n), sizeof(double));
    int64_t *iscratch = exact((size_t)hht_scratch_ints(n), sizeof(int64_t));

    for (int64_t r = 0; r < rows; r++) {
        fill_signal(Y + r * n, n, (unsigned)(r + 1));
        energy[r] = -1.0;
    }
    fill_times(t, n);

    CHECK(hht_emd_rows(Y, rows, n, t, k_max, &opts, energy, imfs, res, counts, sifts, scratch, iscratch) == HHT_OK);
    for (int64_t r = 0; r < rows; r++) {
        CHECK(counts[r] >= 0 && counts[r] <= k_max);
        for (int64_t j = 0; j < n; j++) {
            double sum = res[r * n + j];
            for (int64_t k = 0; k < counts[r]; k++) sum += imfs[(r * k_max + k) * n + j];
            CHECK(fabs(sum - Y[r * n + j]) < 1e-9);
        }
    }
    /* a call leaves the scratch as ordinary memory: writing all of it must not trip over a leftover poisoned gap */
    memset(scratch, 0, (size_t)hht_scratch_doubles(n) * sizeof(double));
    memset(iscratch, 0, (size_t)hht_scratch_ints(n) * sizeof(int64_t));
    CHECK(hht_sift_rows(Y, rows, n, t, &opts, H, row_sifts, scratch, iscratch) == HHT_OK);
    memset(scratch, 0, (size_t)hht_scratch_doubles(n) * sizeof(double));
    memset(iscratch, 0, (size_t)hht_scratch_ints(n) * sizeof(int64_t));

    free(Y); free(t); free(imfs); free(res); free(energy); free(H); free(counts); free(sifts); free(row_sifts);
    free(scratch); free(iscratch);
}

/* Knots that do not increase are an error status, with nothing written beyond the buffers. */
static void run_bad_times(int64_t n) {
    double *Y = exact((size_t)n, sizeof(double)), *t = exact((size_t)n, sizeof(double));
    double *imfs = exact((size_t)(3 * n), sizeof(double)), *res = exact((size_t)n, sizeof(double));
    double energy = -1.0;
    int64_t count, sifts[3];
    double *scratch = exact((size_t)hht_scratch_doubles(n), sizeof(double));
    int64_t *iscratch = exact((size_t)hht_scratch_ints(n), sizeof(int64_t));
    hht_options opts = options(HHT_STOP_SD, HHT_BOUNDARY_MIRROR, HHT_INTERP_CUBIC);
    fill_signal(Y, n, 5);
    memset(t, 0, (size_t)n * sizeof(double));
    CHECK(hht_emd_rows(Y, 1, n, t, 3, &opts, &energy, imfs, res, &count, sifts, scratch, iscratch) == HHT_E_KNOT_ORDER);
    free(Y); free(t); free(imfs); free(res); free(scratch); free(iscratch);
}

static void run_extrema_and_spline(int64_t n) {
    double *x = exact((size_t)n, sizeof(double));
    int64_t *mx = exact((size_t)n, sizeof(int64_t)), *mn = exact((size_t)n, sizeof(int64_t)), counts[2];
    fill_signal(x, n, 9);
    CHECK(hht_find_extrema(x, n, mx, mn, counts) == HHT_OK);
    CHECK(counts[0] + counts[1] <= (n > 2 ? n - 2 : 0));
    free(x); free(mx); free(mn);

    int64_t nk = n < 2 ? 2 : n, nq = 37;
    double *xk = exact((size_t)nk, sizeof(double)), *yk = exact((size_t)nk, sizeof(double));
    double *xq = exact((size_t)nq, sizeof(double)), *out = exact((size_t)nq, sizeof(double));
    double *scratch = exact((size_t)(4 * nk), sizeof(double));
    for (int64_t i = 0; i < nk; i++) { xk[i] = (double)i; yk[i] = sin((double)i); }
    for (int64_t i = 0; i < nq; i++) xq[i] = (double)(i * 7 % 41) - 3.0; /* unsorted, and outside the knots */
    CHECK(hht_spline(xk, yk, nk, xq, nq, out, scratch) == HHT_OK);
    xk[nk / 2] = xk[nk / 2 - 1 < 0 ? 0 : nk / 2 - 1]; /* a repeated knot */
    CHECK(hht_spline(xk, yk, nk, xq, nq, out, scratch) == HHT_E_KNOT_ORDER);
    CHECK(hht_spline(xk, yk, 1, xq, nq, out, scratch) == HHT_E_FEW_KNOTS);
    free(xk); free(yk); free(xq); free(out); free(scratch);
}

int main(void) {
    const int64_t sizes[] = {0, 1, 2, 3, 4, 7, 10, 64, 250};
    const int64_t row_counts[] = {0, 1, 3};
    const int64_t k_maxes[] = {0, 1, 6};
    CHECK(hht_abi_version() == HHT_ABI_VERSION);
    for (size_t a = 0; a < sizeof sizes / sizeof *sizes; a++) {
        run_extrema_and_spline(sizes[a]);
        if (sizes[a] >= 10) run_bad_times(sizes[a]); /* shorter signals have too few extrema to build a spline */
        for (size_t b = 0; b < sizeof row_counts / sizeof *row_counts; b++)
            for (size_t c = 0; c < sizeof k_maxes / sizeof *k_maxes; c++)
                for (int s = 0; s < 2; s++)
                    for (int bd = 0; bd < 2; bd++)
                        for (int i = 0; i < 2; i++) run_emd(row_counts[b], sizes[a], k_maxes[c], options(s, bd, i));
    }
    if (failures) return 1;
    puts("driver: ok");
    return 0;
}
