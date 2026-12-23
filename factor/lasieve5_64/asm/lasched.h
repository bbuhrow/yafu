u32_t *lasched(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t,u32_t,u32_t);

#ifdef LASCHED_SKIP3
/* Mod-3 skip in the vector bucket fills (Makefile LASCHED_SKIP3, default
   on).  An entry whose cell has 3 | i and 3 | j (true lattice
   coordinates) can never give a relation, since the prefilter rejects
   cells with gcd(i,j) > 1; 1/9 of all entries are such.  The fill tests
   (ii + add_i) % 3 == 0 && (jrel + add_j) % 3 == 0 on the half
   coordinates ii = ij & (n_i-1), jrel = ij >> i_bits of the schedule
   region, and redirects the entry to the bucket of strip trash_strip,
   a scratch slot past the real strips that the fill rewinds after each
   step (so the unrolled 16 stores stay unconditional).  The caller sets
   this before each lasched call for the schedule and oddness type at
   hand (lasched_skip3_set in gnfs-lasieve4e.c). */
typedef struct { u32_t add_i, add_j, trash_strip, enable; } lasched_skip3_t;
extern lasched_skip3_t lasched_skip3;
extern u32_t lasched_trash[32];
#endif
u32_t *lasched_1(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t,u32_t);
