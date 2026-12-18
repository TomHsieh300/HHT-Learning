/* The analytic signal by the FFT method: keep DC and Nyquist once, double the positive frequencies, drop the negative ones. */
#include "internal.h"

/* Weights the spectrum of n samples: bins 1 .. (n - 1) / 2 are doubled, the Nyquist bin of an even n stays, the rest go. */
static void weight_spectrum(hht_cplx *spectrum, int64_t n) {
    int64_t positive = (n - 1) / 2;
    for (int64_t k = 1; k <= positive; k++) {
        spectrum[k].re *= 2.0;
        spectrum[k].im *= 2.0;
    }
    for (int64_t k = positive + 1 + (n % 2 == 0); k < n; k++) spectrum[k].re = spectrum[k].im = 0.0;
}

void hht_analytic_row(const double *plan, int64_t n, const double *x, hht_cplx *z, hht_cplx *work) {
    for (int64_t j = 0; j < n; j++) {
        z[j].re = x[j];
        z[j].im = 0.0;
    }
    hht_fft_forward(plan, n, z, work);
    weight_spectrum(z, n);
    hht_fft_inverse(plan, n, z, work);
    /* Adding zero turns -0 into +0: the sign of a zero would decide whether atan2 gives 0 or pi for a silent row. */
    for (int64_t j = 0; j < n; j++) {
        z[j].re += 0.0;
        z[j].im += 0.0;
    }
}

int64_t hht_analytic_scratch_doubles(int64_t n) {
    hht_arena measure = {NULL, 0};
    hht_arena_take(&measure, hht_fft_work_doubles(n));
    return measure.used;
}

int hht_analytic_rows(const double *rows, int64_t count, int64_t n, const double *plan, double *z, double *scratch) {
    if (n < 1) return HHT_E_SIZE;
    hht_arena arena = {scratch, 0};
    hht_cplx *work = (hht_cplx *)hht_arena_take(&arena, hht_fft_work_doubles(n));
    for (int64_t r = 0; r < count; r++) hht_analytic_row(plan, n, rows + r * n, (hht_cplx *)(z + 2 * r * n), work);
    hht_arena_release(&arena);
    return HHT_OK;
}
