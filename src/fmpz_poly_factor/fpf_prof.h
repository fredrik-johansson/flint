/*
    Experimental: phase timers for fmpz_poly_factor (compile with -DFPF_PROF)
*/
#ifndef FPF_PROF_H
#define FPF_PROF_H

#define FPF_NUM 32
extern double fpf_t[FPF_NUM];
extern long fpf_n[FPF_NUM];

#ifdef FPF_PROF
#include <time.h>
static inline double fpf_now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}
#define FPF_BEGIN(k) double fpf_s_##k = fpf_now()
#define FPF_END(k) do { fpf_t[k] += fpf_now() - fpf_s_##k; fpf_n[k]++; } while (0)
#else
#define FPF_BEGIN(k)
#define FPF_END(k) do { } while (0)
#endif

enum {
    FPF_TOTAL = 0, FPF_CHOOSE, FPF_RADSUM, FPF_SQFREE, FPF_SYMM, FPF_START_LIFT,
    FPF_CONT_LIFT, FPF_SINGLES, FPF_TRACE, FPF_KNAPSACK, FPF_VH, FPF_VH_LLL,
    FPF_ZAS_RECOMB, FPF_REPRIME, FPF_LADDER, FPF_KN_WORD, FPF_KN_CLASSES, FPF_KN_CHECK, FPF_KN_RECURSE, FPF_LIFT_ONCE
};

#endif
