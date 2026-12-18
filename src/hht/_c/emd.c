/* Row-batch entry points: sifting and EMD of many signals, each independent of the others. */
#include <string.h>

#include "internal.h"

#define EXHAUSTED_ENERGY 1e-24   /* a residue below this share of the signal's energy is rounding noise */
#define NO_PROGRESS_ENERGY 1e-20 /* an IMF below this share of the residue's energy is rounding noise */

int32_t hht_abi_version(void) { return HHT_ABI_VERSION; }

int64_t hht_scratch_doubles(int64_t n) { return 9 * n + 6 * HHT_KNOT_SLACK; }

int64_t hht_scratch_ints(int64_t n) { return 2 * (n + HHT_KNOT_SLACK); }

hht_scratch hht_scratch_bind(int64_t n, double *doubles, int64_t *ints) {
    int64_t knots = n + HHT_KNOT_SLACK;
    hht_scratch w;
    double **knot_arrays[] = {&w.kx, &w.ky, &w.h, &w.m, &w.cp, &w.dp};
    for (int i = 0; i < 6; i++) *knot_arrays[i] = doubles + i * knots;
    w.upper = doubles + 6 * knots;
    w.lower = w.upper + n;
    w.mean = w.lower + n;
    w.maxima = ints;
    w.minima = ints + knots;
    return w;
}

int hht_sift_rows(const double *Y, int64_t rows, int64_t n, const double *t, const hht_options *opts, double *H,
                  int64_t *n_sifts, double *scratch, int64_t *iscratch) {
    hht_scratch w = hht_scratch_bind(n, scratch, iscratch);
    for (int64_t r = 0; r < rows; r++) {
        int status = hht_sift(&w, t, Y + r * n, n, opts, H + r * n, n_sifts + r);
        if (status != HHT_OK) return status;
    }
    return HHT_OK;
}

static int is_exhausted(const hht_scratch *w, const double *residue, int64_t n, double energy) {
    int64_t counts[2];
    hht_find_extrema(residue, n, w->maxima, w->minima, counts);
    return counts[0] + counts[1] < 3 || hht_sum_squares(residue, n) <= EXHAUSTED_ENERGY * energy;
}

static int made_no_progress(const double *imf, const double *residue, int64_t n) {
    return hht_sum_squares(imf, n) <= NO_PROGRESS_ENERGY * hht_sum_squares(residue, n);
}

/* EMD of one row; slots of imfs / n_sifts beyond the IMFs found are zeroed. Returns a status; *found is the count. */
static int emd_row(const hht_scratch *w, const double *t, int64_t n, int64_t k_max, const hht_options *opts,
                   double energy, double *imfs, double *residue, int64_t *n_sifts, int64_t *found) {
    int64_t k = 0;
    while (k < k_max && !is_exhausted(w, residue, n, energy)) {
        double *imf = imfs + k * n;
        int status = hht_sift(w, t, residue, n, opts, imf, n_sifts + k);
        if (status != HHT_OK) return status;
        if (made_no_progress(imf, residue, n)) break;
        for (int64_t j = 0; j < n; j++) residue[j] -= imf[j];
        k++;
    }
    memset(imfs + k * n, 0, (size_t)((k_max - k) * n) * sizeof(double));
    memset(n_sifts + k, 0, (size_t)(k_max - k) * sizeof(int64_t));
    *found = k;
    return HHT_OK;
}

int hht_emd_rows(const double *Y, int64_t rows, int64_t n, const double *t, int64_t k_max, const hht_options *opts,
                 double *energy, double *imfs, double *residue, int64_t *counts, int64_t *n_sifts, double *scratch,
                 int64_t *iscratch) {
    hht_scratch w = hht_scratch_bind(n, scratch, iscratch);
    for (int64_t r = 0; r < rows; r++) {
        if (energy[r] < 0.0) energy[r] = hht_sum_squares(Y + r * n, n);
        memcpy(residue + r * n, Y + r * n, (size_t)n * sizeof(double));
        int status = emd_row(&w, t, n, k_max, opts, energy[r], imfs + r * k_max * n, residue + r * n,
                             n_sifts + r * k_max, counts + r);
        if (status != HHT_OK) return status;
    }
    return HHT_OK;
}
