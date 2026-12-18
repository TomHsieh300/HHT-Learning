/* Which IMF of a repeat to follow, and its frequency and amplitude (follow_rows of hht/_follow.py). */
#include <math.h>
#include <string.h>

#include "internal.h"

/* The arrays one repeat needs, cut from the caller's scratch. */
typedef struct follow_scratch {
    hht_cplx *z;                 /* analytic signal of the component being looked at: n values */
    hht_cplx *fft_work;          /* hht_fft_work_doubles(n) doubles */
    double *phase, *best_phase;  /* unwrapped phase of that component, and of the best one so far: n each */
    double *selection;           /* frequencies being sorted for a median: n */
} follow_scratch;

/* The best candidate so far in one repeat. */
typedef struct candidate {
    int found;
    int64_t index;
    double score; /* smaller is better */
} candidate;

/* The one place that says which arrays a repeat needs and how long each is. */
static follow_scratch follow_layout(int64_t n, hht_arena *arena) {
    follow_scratch w;
    w.z = (hht_cplx *)hht_arena_take(arena, 2 * n);
    w.fft_work = (hht_cplx *)hht_arena_take(arena, hht_fft_work_doubles(n));
    w.phase = hht_arena_take(arena, n);
    w.best_phase = hht_arena_take(arena, n);
    w.selection = hht_arena_take(arena, n);
    return w;
}

int64_t hht_follow_scratch_doubles(int64_t n) {
    hht_arena measure = {NULL, 0};
    follow_layout(n, &measure);
    return measure.used;
}

/* Leaves the analytic signal of x in w->z and its unwrapped phase in w->phase; returns the median frequency. */
static double analyse(const double *x, int64_t n, const hht_follow_options *opts, const double *plan,
                      const follow_scratch *w) {
    hht_analytic_row(plan, n, x, w->z, w->fft_work);
    hht_unwrapped_phase(w->z, n, w->phase);
    hht_frequency(w->phase, n, 1.0 / opts->dt, w->selection);
    return hht_median(w->selection, n);
}

static double score_of(const double *x, int64_t n, double median, const hht_follow_options *opts) {
    return opts->rule == HHT_RULE_CONTINUITY ? fabs(median - opts->reference) : -hht_sum_squares(x, n);
}

static int in_band(double median, const hht_follow_options *opts) {
    return opts->band_low <= median && median <= opts->band_high;
}

static void keep_amplitude(const hht_cplx *z, int64_t n, double *amp) {
    for (int64_t j = 0; j < n; j++) amp[j] = hypot(z[j].re, z[j].im);
}

/* The best component of one repeat; its phase is left in w->best_phase and its amplitude in amp. */
static candidate choose_component(const double *rows, int64_t components, int64_t n, const hht_follow_options *opts,
                                  const double *plan, const follow_scratch *w, double *amp) {
    candidate best = {0, 0, 0.0};
    for (int64_t c = 0; c < components; c++) {
        const double *x = rows + c * n;
        double median = analyse(x, n, opts, plan, w), score = score_of(x, n, median, opts);
        if (!in_band(median, opts) || (best.found && !(score < best.score))) continue;
        best.found = 1;
        best.index = c;
        best.score = score;
        memcpy(w->best_phase, w->phase, (size_t)n * sizeof(double));
        keep_amplitude(w->z, n, amp);
    }
    return best;
}

static void follow_repeat(const double *rows, int64_t components, int64_t n, const hht_follow_options *opts,
                          const double *plan, const follow_scratch *w, int64_t *found, int64_t *index, double *freq,
                          double *amp, double *median) {
    memset(amp, 0, (size_t)n * sizeof(double));
    candidate best = choose_component(rows, components, n, opts, plan, w, amp);
    *found = best.found;
    *index = best.index;
    if (!best.found) {
        memset(freq, 0, (size_t)n * sizeof(double));
        *median = 0.0;
        return;
    }
    hht_phase_rate(w->best_phase, n, opts->dt, opts->lag, freq);
    memcpy(w->selection, freq, (size_t)n * sizeof(double));
    *median = hht_median(w->selection, n);
}

int hht_follow_rows(const double *rows, int64_t repeats, int64_t components, int64_t n, const hht_follow_options *opts,
                    const double *plan, int64_t *found, int64_t *index, double *freq, double *amp, double *medians,
                    double *scratch) {
    if (n < 2 || components < 1 || opts->lag < 2) return HHT_E_SIZE;
    hht_arena arena = {scratch, 0};
    follow_scratch w = follow_layout(n, &arena);
    for (int64_t r = 0; r < repeats; r++)
        follow_repeat(rows + r * components * n, components, n, opts, plan, &w, found + r, index + r, freq + r * n,
                      amp + r * n, medians + r);
    hht_arena_release(&arena);
    return HHT_OK;
}
