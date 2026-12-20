// Optional single-thread phase accounting for ydm_profile only.
#ifdef YD_PROFILE
#include <time.h>
enum { FORWARD, PRODUCT, INVERSE, COPY, NORMALIZE, MATRIX, EXT_CARRY,
       COMBINE, SUM, SUM_CARRY, OTHER, PHASES };
typedef struct {
    double start, elapsed[PHASES];
    int active;
} yd_profile_t;
extern yd_profile_t yd_prof;
static inline void yd_mark(int phase)
{
    if (!yd_prof.active) return;
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    double t = ts.tv_sec + 1e-9 * ts.tv_nsec;
    yd_prof.elapsed[phase] += t - yd_prof.start;
    yd_prof.start = t;
}
#else
#define yd_mark(phase) ((void)0)
#endif
