/*
 * The FFT, the analytic signal and hht_follow_rows on exact-size buffers, for the memory checkers, and numerically
 * against a naive O(n^2) transform: a mutated index or sign in the FFT is caught here, in C, without Python.
 */
#include <math.h>
#include <string.h>

#include "driver.h"
#include "hht_core.h"
#include "internal.h"

#define TAU 6.283185307179586476925286766559

static const int64_t LENGTHS[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 25, 30, 49, 64, 97, 121, 211, 250, 253, 500, 844};
#define N_LENGTHS (sizeof LENGTHS / sizeof *LENGTHS)

/* Naive analytic signal of real x: DFT, weights, inverse DFT, with the angles reduced modulo n so they stay exact. */
static void naive_analytic(const double *x, int64_t n, double *re, double *im) {
    double *spectrum_re = exact((size_t)n, sizeof(double)), *spectrum_im = exact((size_t)n, sizeof(double));
    for (int64_t k = 0; k < n; k++) {
        double weight = k == 0 ? 1.0 : (k <= (n - 1) / 2 ? 2.0 : (n % 2 == 0 && k == n / 2 ? 1.0 : 0.0));
        spectrum_re[k] = spectrum_im[k] = 0.0;
        for (int64_t j = 0; j < n; j++) {
            double angle = TAU * (double)((j * k) % n) / (double)n;
            spectrum_re[k] += weight * x[j] * cos(angle);
            spectrum_im[k] -= weight * x[j] * sin(angle);
        }
    }
    for (int64_t j = 0; j < n; j++) {
        re[j] = im[j] = 0.0;
        for (int64_t k = 0; k < n; k++) {
            double angle = TAU * (double)((j * k) % n) / (double)n;
            re[j] += (spectrum_re[k] * cos(angle) - spectrum_im[k] * sin(angle)) / (double)n;
            im[j] += (spectrum_re[k] * sin(angle) + spectrum_im[k] * cos(angle)) / (double)n;
        }
    }
    free(spectrum_re);
    free(spectrum_im);
}

static double *new_plan(int64_t n) {
    double *plan = exact((size_t)hht_plan_doubles(n), sizeof(double));
    CHECK(hht_plan_build(n, plan) == HHT_OK);
    return plan;
}

/* The analytic signal of a silent row is +0 everywhere: a -0 would turn atan2(0, -0) into pi and make the phase toggle. */
static void run_silent_row(int64_t n) {
    double *x = exact((size_t)n, sizeof(double)), *z = exact((size_t)(2 * n), sizeof(double));
    double *plan = new_plan(n), *scratch = exact((size_t)hht_analytic_scratch_doubles(n), sizeof(double));
    for (int64_t j = 0; j < n; j++) x[j] = 0.0;
    CHECK(hht_analytic_rows(x, 1, n, plan, z, scratch) == HHT_OK);
    for (int64_t j = 0; j < 2 * n; j++) CHECK(z[j] == 0.0 && !signbit(z[j]));
    free(x); free(z); free(plan); free(scratch);
}

static void run_analytic(int64_t n) {
    double *x = exact((size_t)n, sizeof(double)), *z = exact((size_t)(2 * n), sizeof(double));
    double *re = exact((size_t)n, sizeof(double)), *im = exact((size_t)n, sizeof(double));
    double *plan = new_plan(n), *scratch = exact((size_t)hht_analytic_scratch_doubles(n), sizeof(double));
    fill_signal(x, n, (unsigned)n);
    naive_analytic(x, n, re, im);
    CHECK(hht_analytic_rows(x, 1, n, plan, z, scratch) == HHT_OK);
    for (int64_t j = 0; j < n; j++) {
        CHECK(fabs(z[2 * j] - re[j]) < 1e-9 * (double)(n + 1));
        CHECK(fabs(z[2 * j + 1] - im[j]) < 1e-9 * (double)(n + 1));
        CHECK(fabs(z[2 * j] - x[j]) < 1e-9 * (double)(n + 1)); /* the real part of the analytic signal is the signal */
    }
    touch_doubles(scratch, (size_t)hht_analytic_scratch_doubles(n)); /* no poisoned gap left behind */
    free(x); free(z); free(re); free(im); free(plan); free(scratch);
}

/* The transform of an impulse is flat, that of a cosine on bin 3 has two lines, and the inverse undoes the forward. */
static void run_fft_identities(int64_t n) {
    double *plan = new_plan(n), *work = exact((size_t)hht_fft_work_doubles(n), sizeof(double));
    hht_cplx *x = exact((size_t)n, sizeof(hht_cplx)), *saved = exact((size_t)n, sizeof(hht_cplx));
    for (int64_t j = 0; j < n; j++) x[j].re = x[j].im = 0.0;
    x[0].re = 1.0;
    hht_fft_forward(plan, n, x, (hht_cplx *)work);
    for (int64_t k = 0; k < n; k++) CHECK(fabs(x[k].re - 1.0) < 1e-12 && fabs(x[k].im) < 1e-12);
    if (n >= 7) {
        for (int64_t j = 0; j < n; j++) {
            x[j].re = cos(TAU * (double)((3 * j) % n) / (double)n);
            x[j].im = 0.0;
        }
        hht_fft_forward(plan, n, x, (hht_cplx *)work);
        for (int64_t k = 0; k < n; k++) {
            double expected = k == 3 || k == n - 3 ? 0.5 * (double)n : 0.0;
            CHECK(fabs(x[k].re - expected) < 1e-9 * (double)n && fabs(x[k].im) < 1e-9 * (double)n);
        }
    }
    unsigned state = (unsigned)n;
    for (int64_t j = 0; j < n; j++) {
        x[j].re = uniform(&state);
        x[j].im = uniform(&state);
        saved[j] = x[j];
    }
    hht_fft_forward(plan, n, x, (hht_cplx *)work);
    hht_fft_inverse(plan, n, x, (hht_cplx *)work);
    for (int64_t j = 0; j < n; j++) CHECK(fabs(x[j].re - saved[j].re) < 1e-12 && fabs(x[j].im - saved[j].im) < 1e-12);
    free(plan); free(work); free(x); free(saved);
}

static int by_value(const void *a, const void *b) {
    double d = *(const double *)a - *(const double *)b;
    return (d > 0) - (d < 0);
}

static void run_median(int64_t n) {
    double *a = exact((size_t)n, sizeof(double)), *sorted = exact((size_t)n, sizeof(double));
    for (unsigned seed = 1; seed <= 6; seed++) {
        unsigned state = seed * 7919u + (unsigned)n;
        for (int64_t j = 0; j < n; j++) a[j] = sorted[j] = seed % 3 == 0 ? floor(4.0 * uniform(&state)) : uniform(&state); /* ties */
        if (seed == 5) for (int64_t j = 0; j < n; j++) a[j] = sorted[j] = (double)(n - j);  /* descending */
        qsort(sorted, (size_t)n, sizeof(double), by_value);
        double expected = n % 2 == 1 ? sorted[n / 2] : (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0;
        CHECK(hht_median(a, n) == expected);
    }
    free(a); free(sorted);
}

/* A phase that advances 2.9 rad a sample, wrapped by atan2, is unwrapped to the straight line; the same going down. */
static void run_unwrap(int64_t n, double step) {
    hht_cplx *z = exact((size_t)n, sizeof(hht_cplx));
    double *phase = exact((size_t)n, sizeof(double));
    for (int64_t j = 0; j < n; j++) {
        z[j].re = 2.0 * cos(step * (double)j);
        z[j].im = 2.0 * sin(step * (double)j);
    }
    hht_unwrapped_phase(z, n, phase);
    for (int64_t j = 0; j < n; j++) CHECK(fabs(phase[j] - step * (double)j) < 1e-9);
    free(z); free(phase);
}

/* Raw steps between half a turn and 3.24 rad: phases of -1.6 and 1.6 rad alternate, so each step is a jump of 3.2 rad
 * read as -3.083 rad. */
static void run_unwrap_just_over_half_a_turn(void) {
    hht_cplx z[4];
    double phase[4];
    for (int j = 0; j < 4; j++) {
        double angle = j % 2 == 0 ? -1.6 : 1.6;
        z[j].re = cos(angle);
        z[j].im = sin(angle);
    }
    hht_unwrapped_phase(z, 4, phase);
    CHECK(fabs(phase[0] + 1.6) < 1e-12 && fabs(phase[1] - (1.6 - TAU)) < 1e-12);
    CHECK(fabs(phase[2] + 1.6) < 1e-12 && fabs(phase[3] - (1.6 - TAU)) < 1e-12);
}

/* A step of exactly half a turn is not corrected, up or down (numpy.unwrap leaves |step| = pi alone). */
static void run_unwrap_half_turns(void) {
    hht_cplx z[4] = {{1.0, 0.0}, {-1.0, 0.0}, {1.0, 0.0}, {-1.0, 0.0}};
    double phase[4];
    hht_unwrapped_phase(z, 4, phase);
    CHECK(phase[0] == 0.0 && phase[1] == TAU / 2 && phase[2] == 0.0 && phase[3] == TAU / 2);
}

static hht_follow_options follow_options(int64_t rule, double low, double high) {
    hht_follow_options o = {1.0, 0.05, low, high, 8, rule};
    return o;
}

/* component c of a repeat is a tone of cycles[c] cycles per sample, with an amplitude of 1 + c. */
static void fill_repeats(double *rows, int64_t repeats, int64_t components, int64_t n, const double *cycles) {
    for (int64_t r = 0; r < repeats; r++)
        for (int64_t c = 0; c < components; c++)
            for (int64_t j = 0; j < n; j++)
                rows[(r * components + c) * n + j] = (double)(1 + c) * cos(TAU * cycles[c] * (double)j + (double)r);
}

/* Structure that holds for every repeat: a repeat that is not found is all zero, one that is found has a valid index. */
static void check_follow_structure(int64_t repeats, int64_t components, int64_t n, const int64_t *found, const int64_t *index,
                                   const double *freq, const double *amp, const double *medians) {
    for (int64_t r = 0; r < repeats; r++) {
        CHECK(found[r] == 0 || found[r] == 1);
        if (found[r]) {
            CHECK(index[r] >= 0 && index[r] < components);
        } else {
            CHECK(index[r] == 0 && medians[r] == 0.0);
            for (int64_t j = 0; j < n; j++) CHECK(freq[r * n + j] == 0.0 && amp[r * n + j] == 0.0);
        }
    }
}

/* Four components of 250 samples: tones of 0.4, 12 / 250, 20 / 250 and 0.3 cycles per sample, of amplitude 1 to 4. */
static void check_follow_choice(int64_t rule, const int64_t *found, const int64_t *index, const double *freq, const double *amp) {
    CHECK(found[0] == 1);
    CHECK(index[0] == (rule == HHT_RULE_CONTINUITY ? 1 : 2)); /* nearest to 0.05 cycles a sample, or the strongest in the band */
    double cycles = rule == HHT_RULE_CONTINUITY ? 12.0 / 250 : 20.0 / 250, strength = rule == HHT_RULE_CONTINUITY ? 2.0 : 3.0;
    CHECK(fabs(freq[100] - cycles) < 1e-9 && fabs(amp[100] - strength) < 1e-9);
}

static void run_follow(int64_t repeats, int64_t components, int64_t n, int64_t rule, double low, double high) {
    static const double cycles[] = {0.4, 12.0 / 250, 20.0 / 250, 0.3};
    double *rows = exact((size_t)(repeats * components * n), sizeof(double)), *plan = new_plan(n);
    double *freq = exact((size_t)(repeats * n), sizeof(double)), *amp = exact((size_t)(repeats * n), sizeof(double));
    double *medians = exact((size_t)repeats, sizeof(double));
    int64_t *found = exact((size_t)repeats, sizeof(int64_t)), *index = exact((size_t)repeats, sizeof(int64_t));
    double *scratch = exact((size_t)hht_follow_scratch_doubles(n), sizeof(double));
    hht_follow_options opts = follow_options(rule, low, high);
    fill_repeats(rows, repeats, components, n, cycles);
    CHECK(hht_follow_rows(rows, repeats, components, n, &opts, plan, found, index, freq, amp, medians, scratch) == HHT_OK);
    check_follow_structure(repeats, components, n, found, index, freq, amp, medians);
    if (repeats > 0 && n == 250 && components == 4) {
        if (low < 0.1) check_follow_choice(rule, found, index, freq, amp);
        else CHECK(found[0] == 0); /* a band that holds no tone */
    }
    touch_doubles(scratch, (size_t)hht_follow_scratch_doubles(n)); /* no poisoned gap left behind */
    free(rows); free(plan); free(freq); free(amp); free(medians); free(found); free(index); free(scratch);
}

static void run_refusals(void) {
    double x[8] = {0}, plan[16], out[8], medians[1], scratch[1024], z[16];
    int64_t found[1], index[1];
    hht_follow_options opts = follow_options(HHT_RULE_CONTINUITY, 0.0, 1.0);
    CHECK(hht_plan_doubles(0) == 0 && hht_plan_build(0, plan) == HHT_E_SIZE);
    CHECK(hht_analytic_scratch_doubles(0) == HHT_GAP && hht_follow_scratch_doubles(0) == 5 * HHT_GAP + 0);
    /* the sizes of the plans: a table of n for a smooth length, else the tables of the convolution (m = 432, 512, 1728, and 225 = 2 n - 1 for n = 113) */
    CHECK(hht_plan_doubles(250) == 2 * 250 && hht_plan_doubles(1) == 2);
    CHECK(hht_plan_doubles(211) == 2 * (432 + 211 + 432 + 432) && hht_plan_doubles(253) == 2 * (512 + 253 + 512 + 512));
    CHECK(hht_plan_doubles(844) == 2 * (1728 + 844 + 1728 + 1728) && hht_plan_doubles(113) == 2 * (225 + 113 + 225 + 225));
    CHECK(hht_fft_work_doubles(0) == 0 && hht_fft_work_doubles(1) == 2 && hht_fft_work_doubles(250) == 2 * 250);
    CHECK(hht_fft_work_doubles(211) == 4 * 432);
    CHECK(hht_plan_build(8, plan) == HHT_OK);
    CHECK(hht_analytic_rows(x, 1, 0, plan, z, scratch) == HHT_E_SIZE);
    CHECK(hht_follow_rows(x, 1, 1, 1, &opts, plan, found, index, out, out, medians, scratch) == HHT_E_SIZE);
    CHECK(hht_follow_rows(x, 1, 0, 8, &opts, plan, found, index, out, out, medians, scratch) == HHT_E_SIZE);
    opts.lag = 1;
    CHECK(hht_follow_rows(x, 1, 1, 8, &opts, plan, found, index, out, out, medians, scratch) == HHT_E_SIZE);
}

void run_hilbert_checks(void) {
    for (size_t a = 0; a < N_LENGTHS; a++) {
        run_analytic(LENGTHS[a]);
        run_silent_row(LENGTHS[a]);
        run_fft_identities(LENGTHS[a]);
        run_median(LENGTHS[a]);
    }
    run_unwrap(20, 2.9);
    run_unwrap(20, -2.9);
    run_unwrap(2, 3.0);
    run_unwrap_half_turns();
    run_unwrap_just_over_half_a_turn();
    const int64_t sizes[] = {2, 3, 4, 7, 10, 64, 250, 253};
    for (size_t a = 0; a < sizeof sizes / sizeof *sizes; a++)
        for (int64_t repeats = 0; repeats <= 3; repeats += 3)
            for (int64_t components = 1; components <= 4; components += 3)
                for (int64_t rule = 0; rule < 2; rule++) {
                    run_follow(repeats, components, sizes[a], rule, 0.03, 0.1);
                    run_follow(repeats, components, sizes[a], rule, 0.2, 0.25);
                }
    run_refusals();
}
