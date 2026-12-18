/* Layout of the scratch buffers the caller provides: one allocation cut into arrays, each followed by a guard gap. */
#include "internal.h"

#define KNOT_ARRAYS 6    /* kx, ky, h, m, cp, dp */
#define SAMPLE_ARRAYS 3  /* upper, lower, mean */

int64_t hht_scratch_doubles(int64_t n) {
    return KNOT_ARRAYS * (n + HHT_KNOT_SLACK + HHT_GAP) + SAMPLE_ARRAYS * (n + HHT_GAP);
}

int64_t hht_scratch_ints(int64_t n) { return 2 * (n + HHT_KNOT_SLACK + HHT_GAP); }

/* Hands out `length` elements of *cursor and advances it past them and the guard gap that follows. */
double *hht_take_doubles(double **cursor, int64_t length) {
    double *array = *cursor;
    HHT_POISON(array + length, HHT_GAP);
    *cursor += length + HHT_GAP;
    return array;
}

int64_t *hht_take_ints(int64_t **cursor, int64_t length) {
    int64_t *array = *cursor;
    HHT_POISON(array + length, HHT_GAP);
    *cursor += length + HHT_GAP;
    return array;
}

hht_scratch hht_scratch_bind(int64_t n, double *doubles, int64_t *ints) {
    int64_t knots = n + HHT_KNOT_SLACK;
    hht_scratch w;
    w.kx = hht_take_doubles(&doubles, knots);
    w.ky = hht_take_doubles(&doubles, knots);
    w.h = hht_take_doubles(&doubles, knots);
    w.m = hht_take_doubles(&doubles, knots);
    w.cp = hht_take_doubles(&doubles, knots);
    w.dp = hht_take_doubles(&doubles, knots);
    w.upper = hht_take_doubles(&doubles, n);
    w.lower = hht_take_doubles(&doubles, n);
    w.mean = hht_take_doubles(&doubles, n);
    w.maxima = hht_take_ints(&ints, knots);
    w.minima = hht_take_ints(&ints, knots);
    return w;
}

void hht_scratch_unbind(const hht_scratch *w, int64_t n) {
    int64_t knots = n + HHT_KNOT_SLACK;
    double *const knot_arrays[] = {w->kx, w->ky, w->h, w->m, w->cp, w->dp};
    double *const sample_arrays[] = {w->upper, w->lower, w->mean};
    for (int i = 0; i < KNOT_ARRAYS; i++) HHT_UNPOISON(knot_arrays[i] + knots, HHT_GAP);
    for (int i = 0; i < SAMPLE_ARRAYS; i++) HHT_UNPOISON(sample_arrays[i] + n, HHT_GAP);
    HHT_UNPOISON(w->maxima + knots, HHT_GAP);
    HHT_UNPOISON(w->minima + knots, HHT_GAP);
}
