/* Layout of the scratch buffers the caller provides: one allocation cut into arrays, each followed by a guard gap. */
#include "internal.h"

double *hht_arena_take(hht_arena *arena, int64_t length) {
    double *array = arena->base ? arena->base + arena->used : NULL;
    if (array) HHT_POISON(array + length, HHT_GAP);
    arena->used += length + HHT_GAP;
    return array;
}

int64_t *hht_iarena_take(hht_iarena *arena, int64_t length) {
    int64_t *array = arena->base ? arena->base + arena->used : NULL;
    if (array) HHT_POISON(array + length, HHT_GAP);
    arena->used += length + HHT_GAP;
    return array;
}

void hht_arena_release(const hht_arena *arena) {
    if (arena->base) HHT_UNPOISON(arena->base, arena->used);
}

void hht_iarena_release(const hht_iarena *arena) {
    if (arena->base) HHT_UNPOISON(arena->base, arena->used);
}

/* The one place that says which arrays a sifting needs and how long each is. */
static hht_scratch layout(int64_t n, hht_arena *d, hht_iarena *i) {
    int64_t knots = n + HHT_KNOT_SLACK;
    hht_scratch w;
    w.kx = hht_arena_take(d, knots);
    w.ky = hht_arena_take(d, knots);
    w.h = hht_arena_take(d, knots);
    w.m = hht_arena_take(d, knots);
    w.cp = hht_arena_take(d, knots);
    w.dp = hht_arena_take(d, knots);
    w.upper = hht_arena_take(d, n);
    w.lower = hht_arena_take(d, n);
    w.mean = hht_arena_take(d, n);
    w.maxima = hht_iarena_take(i, knots);
    w.minima = hht_iarena_take(i, knots);
    return w;
}

int64_t hht_scratch_doubles(int64_t n) {
    hht_arena d = {NULL, 0};
    hht_iarena i = {NULL, 0};
    layout(n, &d, &i);
    return d.used;
}

int64_t hht_scratch_ints(int64_t n) {
    hht_arena d = {NULL, 0};
    hht_iarena i = {NULL, 0};
    layout(n, &d, &i);
    return i.used;
}

hht_scratch hht_scratch_bind(int64_t n, double *doubles, int64_t *ints) {
    hht_arena d = {doubles, 0};
    hht_iarena i = {ints, 0};
    hht_scratch w = layout(n, &d, &i);
    w.doubles = d;
    w.ints = i;
    return w;
}

void hht_scratch_unbind(const hht_scratch *w) {
    hht_arena_release(&w->doubles);
    hht_iarena_release(&w->ints);
}
