#ifndef HHT_DRIVER_H
#define HHT_DRIVER_H
/* Shared by the parts of the sanitizer driver: the failure counter, the check macro, and exact-size allocation. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

extern int failures;

#define CHECK(cond)                                                                   \
    do {                                                                              \
        if (!(cond)) {                                                                \
            fprintf(stderr, "driver: check failed at line %d: %s\n", __LINE__, #cond); \
            failures++;                                                               \
        }                                                                             \
    } while (0)

/* malloc of exactly `count` elements (never a null pointer, so that zero-size buffers are still distinct). */
void *exact(size_t count, size_t size);

/* Writes every element of a scratch buffer through volatile pointers: a gap that a call left poisoned is reported, and the
 * compiler cannot drop the writes as dead stores before the free. */
void touch_doubles(double *p, size_t count);
void touch_ints(int64_t *p, size_t count);

/* A pseudo-random number in [-0.5, 0.5], and a test signal of n samples (two sines and noise), from a seed. */
double uniform(unsigned *state);
void fill_signal(double *x, int64_t n, unsigned seed);

/* driver_hilbert.c: the FFT, the analytic signal and hht_follow_rows on exact-size buffers. */
void run_hilbert_checks(void);

#endif
