/* lasieve-sym.h: one algebraic sieve per orbit of special-q roots when the
   algebraic polynomial is symmetric (OPTIMIZATION_PLAN.md item 1).

   Included by gnfs-lasieve4e.c after its static variables; everything here is
   static and refers to those variables directly.

   F(a,b) = sum_k c_k a^k b^(d-k) can be
     even:        every odd c_k is 0, so F(-a,b) = F(a,b);
     reciprocal:  c_k = c_(d-k) for all k, so F(b,a) = F(a,b)  (skew 1 only,
                  see below);
     both:        e.g. Phi_24 = x^8 - x^4 + 1.
   For an affine root r of F mod q the special-q lattice L(q,r) = {(a,b): a =
   r b mod q} is mapped onto L(q,-r) by (a,b) -> (-a,b) and onto L(q,1/r) by
   (a,b) -> (b,a); the image of a root is again a root, so the roots of one q
   fall into orbits {r, -r, 1/r, -1/r} of size 1, 2 or 4 (r = 0 is alone:
   its reciprocal partner is the projective root, which is not sieved).

   The roots of a q are reordered so that each orbit is contiguous.  An orbit
   with more than one root is sieved as a unit, its MEMBERS interleaved
   strip by strip: the first root (the LEADER, member 0) gives the lattice
   in which the algebraic side is sieved; the other members (FOLLOWERS) use
   the leader's reduced basis mapped by the symmetry, (a0,b0),(a1,b1) ->
   (-a0,b0),(-a1,b1) for a -> -a and (b0,a0),(b1,a1) for the swap.  Both
   maps are isometries of the skewed norm reduce2 minimises (the swap only
   at skew 1, which is why the reciprocal symmetry is used at skew 1 only),
   so the mapped basis is as reduced as the follower's own would be, and it
   is checked to be a basis of L(q,r') (determinant +-q, a = r' b mod q for
   both vectors) before it is used.  The siever needs b0, b1 >= 0; where a
   mapped vector has b < 0 it is negated.  Negating one vector turns cell
   (i,j) of the leader into the same relation at cell (-i,j) of the
   follower (negating both vectors, or none, leaves (i,j) alone), so a
   follower's cell (i,j) carries the same algebraic value as the leader's
   cell (sigma*i, j), sigma = +-1.  The one loss: the sieve region -I/2 <=
   i < I/2 is not symmetric, so with sigma = -1 the column i = -I/2 of the
   leader has no image (its partner i = I/2 is outside) and the follower's
   own column i = -I/2 is never examined; 1 column in 2^I (even i only, so
   in one of the three oddness classes).  The even symmetry never needs a
   negation (b is unchanged), so it loses nothing.

   Per strip the work is
     A. the algebraic side as usual in the leader's lattice: medium-prime
        scheduling, line sieve, candidate search (positions and sieve values
        saved);
     B. for every member in turn, with its rational-side state loaded: the
        rational side of the strip as usual (medium-prime scheduling, line
        sieve), the saved algebraic candidates (reflected when sigma = -1)
        filtered by it, and the trial-division prefilter; the survivors are
        kept per member;
     C. the algebraic trial-division scan (bucket re-scan, medium-prime
        re-scan, small primes), once, for the union of all members'
        survivors mapped back to the leader's cells; the factor base primes
        of each cell go into a per-strip record;
     D. for every member in turn: trial division, the algebraic primes from
        the record, the rational side with its own scan as usual.
   Everything the rational side keeps per root (small-prime positions and
   their bounds, the recurrence information of the factor base primes, the
   current positions of the medium and large primes, the medium primes'
   sieve updates of the strip and the schedule buckets of the current group
   of strips, the transformed polynomials and report
   bounds of both sides, the basis and the special-q lattice data, and
   without MMX_TD the small primes' trial-division steps) lives in
   one state slot per member and is swapped into the usual global variables
   whenever a member's turn comes; member 0's slot is the siever's original
   storage, the others are allocated once (sym_members_alloc) and cost
   about as much as the rational factor base: ri and current positions, 12
   bytes per prime, plus one group of schedule buckets.  The MMX trial
   division's small-prime tables (MMX-TD.c) are rebuilt when the member
   changes.  The
   algebraic side has one state, the leader's.  The record of step C holds
   one strip's worth of cells (a few hundred), so this costs no memory that
   grows with the sieve area.

   Correctness: a follower's relations are exactly the images of the
   leader's algebraic candidates that also pass the follower's rational
   side, each with the algebraic factorization the single scan found for
   the same value.  Every prime of a recorded list is checked by division
   when the list came from a shared trial-division tag (tds_coll), as in
   trial_divide.  Without a symmetric polynomial, with -x (job file:
   sym: 0), or with the special q on the rational side, nothing here runs
   and the output is unchanged.  With it, the relations are the same apart
   from the lost column; their order in the output changes.

   Default: on below I16, off from I16 up unless the job file says sym: 1.
   The extra members' rational-side state grows with the factor base
   (50 MB at lim 40M, 221 MB at lim 250M), while what the sharing saves,
   the algebraic sieve, shrinks against the rest of the work as I grows: at
   I14 it is -15 to -17 % of wall for orbits of 2 everywhere; on a 16e job
   at lim 250M it was -10 % on a Xeon Gold 6230 and nothing on Zen 4 and
   Apple arm64 (2026-12-22). */

#define SYM_SIDE ALGEBRAIC_SIDE   /* the symmetric side; the special q must be on it */
#define SYM_OTHER (1 - SYM_SIDE)
#define SYM_EVEN 1
#define SYM_RECIP 2
/* A follower's large-prime schedules cover 2^SYM_SCHED_SHIFT times fewer
   strips per scheduling pass than the siever's own: that many times less
   bucket memory per extra member, at the cost of as many more passes over
   the large rational primes (a scheduling pass is cheap next to the sieve
   of its strips).  Build knob: EXTRA_CFLAGS=-DSYM_SCHED_SHIFT=n. */
#ifndef SYM_SCHED_SHIFT
#define SYM_SCHED_SHIFT 1
#endif

static u32_t sym_kind = 0;          /* SYM_EVEN | SYM_RECIP of the algebraic polynomial, 0: none / not used */
static int sym_enabled = -1;        /* -1 default (on below I16), 0 off (-x, "sym: 0"), 1 on ("sym: 1") */
static int sym_active = 0;          /* the orbit being sieved has more than one member */
static u32_t sym_nmem = 1;          /* members of the orbit being sieved (1 when not active) */
static u32_t sym_cur = 0;           /* the member whose state is loaded */
static u32_t sym_m;                 /* loop variable of the member loops in main_lasieve */
static int sym_sigma = 1;           /* loaded member: its cell (i,j) is the leader's cell (sigma*i, j) */
static int sym_setup_skip0 = 0;     /* root setup of a follower: leave the algebraic side alone */
static u32_t sym_td_member = 0;     /* member whose rational small-prime tables MMX_TdInit built last */
static u32_t *sym_orbit_leader = NULL;  /* per root index of the current q: the index of its orbit's leader (itself: leader or alone) */
static u32_t *sym_orbit_map = NULL;     /* per root index: the map (SYM_EVEN | SYM_RECIP bits) from the leader's lattice to its own */
static u32_t *sym_orbit_pos = NULL, *sym_orbit_tmp_map = NULL, *sym_orbit_tmp_lead = NULL;   /* sym_orbits scratch */
static u64_t *sym_orbit_tmp_r = NULL;
static i32_t sym_lead_a0, sym_lead_b0, sym_lead_a1, sym_lead_b1;  /* the leader's reduced basis, as reduce2 returned it */

/* One member's state: what the siever keeps per root for the rational side
   (the non-symmetric one), plus both sides' transformed polynomials and
   report bounds, the basis and the special-q lattice data, and its
   survivors between steps B and D.  The pointers mirror the global
   variables of the same names (index [SYM_OTHER] where those are per
   side). */
typedef struct {
    u64_t root;
    u32_t map;
    int sigma;
    i32_t a0, a1, b0, b1;
    u64_t spq_i, spq_j, spq_x;
    u16_t *smallsieve_aux, *smallsieve_auxbound[5], *smallsieve_tinybound;
    u16_t *smallsieve_aux1, *smallsieve_aux1_ub_odd, *smallsieve_aux1_ub, *smallsieve_tinybound1;
    u16_t *smallsieve_aux2, *smallsieve_aux2_ub;
    u16_t *smallpsieve_aux, *smallpsieve_aux_ub_pow1, *smallpsieve_aux_ub_odd, *smallpsieve_aux_ub;
    u16_t *x2FB, x2FBs;
#ifndef MMX_TD
    u16_t **smalltdsieve_aux;   /* the small primes' per-line steps for trial division (MMX_TD keeps its own tables) */
#endif
    u32_t *LPri, *current_ij;
    u16_t **med_sched;      /* the medium primes' sieve updates of the strip (re-scanned by trial division) */
    struct schedule_struct *schedules;
    double *tpoly_f[2];
    unsigned char **sieve_report_bounds[2];
    u16_t *cand;            /* survivors of the prefilter, this strip */
    u32_t ncand;
} sym_member_t;
static sym_member_t *sym_mem = NULL;
static u32_t sym_nmem_alloc = 0;
static size_t sym_mem_bytes = 0;    /* allocated for the members beyond the first */

/* The algebraic candidates of the strip, as the search found them in the
   leader's lattice (step A), reloaded for every member in step B. */
static u16_t *sym_cand0 = NULL;
static unsigned char *sym_sv0 = NULL;
static u32_t sym_ncand0 = 0;

/* The per-strip record of step C: the algebraic factor base primes of each
   cell of the union of survivors, by increasing position in the leader's
   lattice. */
typedef struct {
    u16_t pos;              /* position in the strip: (j << i_bits) | i, leader's lattice */
    unsigned char coll;     /* the prime list came from a shared trial-division tag: check each prime by division */
    u32_t pstart, np;       /* its primes: sym_rec_p[pstart .. pstart + np) */
} sym_rec_t;
static sym_rec_t *sym_rec = NULL;
static size_t sym_rec_n = 0, sym_rec_alloc = 0, sym_rec_max_n = 0;
static u32_t *sym_rec_p = NULL;
static size_t sym_rec_pn = 0, sym_rec_palloc = 0, sym_rec_max_pn = 0;
static u32_t *sym_sort_buf = NULL;
#define SYM_TMP_PRIMES 65536
static u32_t sym_tmp_primes[SYM_TMP_PRIMES];

/* statistics for the final report */
static u32_t n_sym_leaders = 0, n_sym_followers = 0, n_sym_plain = 0, n_sym_fallback = 0, n_sym_lost = 0;
static i64_t sym_rec_clock = 0;

/* a^-1 mod m for gcd(a, m) = 1, m < 2^63 (extended Euclid in signed 64-bit) */
static u64_t sym_modinv64(u64_t a, u64_t m)
{
    i64_t t0 = 0, t1 = 1;
    u64_t r0 = m, r1 = a % m;

    while (r1 != 0) {
        u64_t qq = r0 / r1, r2 = r0 - qq * r1;
        i64_t t2 = t0 - (i64_t)qq * t1;
        r0 = r1; r1 = r2; t0 = t1; t1 = t2;
    }
    if (r0 != 1) Schlendrian("sym_modinv64: not invertible\n");
    return t0 < 0 ? (u64_t)(t0 + (i64_t)m) : (u64_t)t0;
}

static void sym_members_alloc(u32_t k);

/* Detect the symmetry of the algebraic polynomial, from its exact integer
   coefficients, and decide whether it can be used.  Called once before the
   special-q loop, after all the siever's allocations. */
static void sym_detect(void)
{
    i32_t d = poldeg[SYM_SIDE], k;
    int even = 1, recip = 1;

    sym_kind = 0;
    if (d < 2) return;
    for (k = 1; k <= d; k += 2)
        if (mpz_sgn(poly[SYM_SIDE][k]) != 0) even = 0;
    for (k = 0; k <= d; k++)
        if (mpz_cmp(poly[SYM_SIDE][k], poly[SYM_SIDE][d - k]) != 0) recip = 0;
    /* c_k = -c_(d-k) would force f(1) = 0: reducible, never an NFS polynomial; not looked for */
    if (!even && !recip) return;
    if (sym_enabled == 0) {
        logbook(0, "Symmetric algebraic polynomial (%s%s), sharing turned off\n",
            even ? "even" : "", recip ? (even ? ", reciprocal" : "reciprocal") : "");
        return;
    }
    if (sym_enabled < 0 && I_bits >= 16) {
        logbook(0, "Symmetric algebraic polynomial (%s%s): the shared algebraic sieve is off by default at I%u "
            "(it costs about 12 bytes per rational factor base prime per extra root and gains little here); "
            "\"sym: 1\" in the job file turns it on\n",
            even ? "even" : "", recip ? (even ? ", reciprocal" : "reciprocal") : "", (unsigned)I_bits);
        return;
    }
    if (recip && fabs((double)sigma - 1.0) > 1e-3) {
        logbook(0, "Reciprocal algebraic polynomial but skew %f != 1: the swap symmetry is not used\n", (double)sigma);
        recip = 0;
        if (!even) return;
    }
    if (special_q_side != SYM_SIDE) {
        logbook(0, "Symmetric algebraic polynomial, but the special q is on the rational side: no sharing\n");
        return;
    }
    sym_kind = (even ? SYM_EVEN : 0) | (recip ? SYM_RECIP : 0);
    sym_orbit_leader = xmalloc(poldeg_max * sizeof(*sym_orbit_leader));
    sym_orbit_map = xmalloc(poldeg_max * sizeof(*sym_orbit_map));
    sym_orbit_pos = xmalloc(poldeg_max * sizeof(*sym_orbit_pos));
    sym_orbit_tmp_map = xmalloc(poldeg_max * sizeof(*sym_orbit_tmp_map));
    sym_orbit_tmp_lead = xmalloc(poldeg_max * sizeof(*sym_orbit_tmp_lead));
    sym_orbit_tmp_r = xmalloc(poldeg_max * sizeof(*sym_orbit_tmp_r));
    sym_cand0 = xmalloc(L1_SIZE * sizeof(*sym_cand0));
    sym_sv0 = xmalloc(L1_SIZE);
    sym_sort_buf = xmalloc(L1_SIZE * sizeof(*sym_sort_buf));
    sym_members_alloc(sym_kind == (SYM_EVEN | SYM_RECIP) ? 4 : 2);
    logbook(0, "Symmetric algebraic polynomial (%s): special-q root orbits of up to %u share the algebraic sieve; "
        "%.1f MB for the other members' rational-side state\n",
        sym_kind == SYM_EVEN ? "even" : sym_kind == SYM_RECIP ? "reciprocal" : "even and reciprocal",
        sym_nmem_alloc, sym_mem_bytes / 1048576.0);
}

/* The partner of root rr under map m, or q if there is none (rr = 0 under
   the swap: the projective root, not sieved). */
static u64_t sym_partner(u64_t q, u64_t rr, u32_t m)
{
    u64_t x = rr;

    if (m & SYM_RECIP) {
        if (rr == 0) return q;
        x = sym_modinv64(rr, q);
    }
    if (m & SYM_EVEN) x = x == 0 ? 0 : q - x;
    return x;
}

/* Group the roots r[0..nr) of the special q into orbits and reorder them so
   that each orbit is contiguous, leader first.  The leader of an orbit is
   its first root in ascending order that is actually sieved (r >=
   first_root, the resume point); roots below the resume point are skipped
   by value, as before, whatever their position.  Linear searches: nr <=
   poldeg_max. */
static void sym_orbits(u64_t q, u64_t *rt, u32_t nr, u64_t first_root)
{
    u32_t i, j, m, n = 0;

    for (i = 0; i < nr; i++) {
        sym_orbit_leader[i] = i;
        sym_orbit_map[i] = 0;
    }
    for (i = 0; i < nr; i++) {
        if (rt[i] < first_root) continue;
        if (sym_orbit_leader[i] != i) continue;
        for (m = 1; m <= 3; m++) {
            u64_t x;

            if (m & ~sym_kind) continue;
            x = sym_partner(q, rt[i], m);
            if (x >= q || x == rt[i]) continue;
            for (j = i + 1; j < nr; j++) {
                if (rt[j] == x && sym_orbit_leader[j] == j) {
                    sym_orbit_leader[j] = i;
                    sym_orbit_map[j] = m;
                }
            }
        }
    }
    /* the orbit order: each leader followed by its followers */
    for (i = 0; i < nr; i++) {
        if (sym_orbit_leader[i] != i) continue;
        sym_orbit_pos[i] = n;
        sym_orbit_tmp_r[n] = rt[i]; sym_orbit_tmp_map[n] = 0; sym_orbit_tmp_lead[n] = n;
        n++;
        for (j = i + 1; j < nr; j++) {
            if (sym_orbit_leader[j] != i) continue;
            sym_orbit_tmp_r[n] = rt[j]; sym_orbit_tmp_map[n] = sym_orbit_map[j];
            sym_orbit_tmp_lead[n] = sym_orbit_pos[i];
            n++;
        }
    }
    if (n != nr) Schlendrian("sym_orbits: %u of %u roots placed\n", n, nr);
    for (i = 0; i < nr; i++) {
        rt[i] = sym_orbit_tmp_r[i];
        sym_orbit_map[i] = sym_orbit_tmp_map[i];
        sym_orbit_leader[i] = sym_orbit_tmp_lead[i];
    }
}

/* a mod q in [0, q) for a signed 32-bit a */
static u64_t sym_mod_q(i64_t a, u64_t q)
{
    i64_t x = a % (i64_t)q;
    return x < 0 ? (u64_t)(x + (i64_t)q) : (u64_t)x;
}

/* The follower's basis: the leader's basis under map m, with b0, b1 >= 0.
   Returns 0 and leaves the outputs alone if the result is not a basis of
   L(q, rr) (it always should be; the check costs nothing).  The residues
   are formed with the siever's modmul64 (modulo64 = q): an unsigned
   __int128 product reduced with % gave a wrong residue in the x86-64 build
   on one machine, so that construct is avoided here. */
static int sym_follower_basis(u64_t q, u64_t rr, u32_t m,
    i32_t *a0p, i32_t *b0p, i32_t *a1p, i32_t *b1p, int *sigmap)
{
    i64_t a0 = sym_lead_a0, b0 = sym_lead_b0, a1 = sym_lead_a1, b1 = sym_lead_b1, t, det;
    u64_t m0, m1;
    int sg = 1;

    if (m & SYM_RECIP) { t = a0; a0 = b0; b0 = t; t = a1; a1 = b1; b1 = t; }  /* (a,b) -> (b,a) */
    if (m & SYM_EVEN) { a0 = -a0; a1 = -a1; }                                    /* then a -> -a */
    if (b0 < 0) { a0 = -a0; b0 = -b0; sg = -sg; }
    if (b1 < 0) { a1 = -a1; b1 = -b1; sg = -sg; }
    det = a0 * b1 - a1 * b0;
    modulo64 = q;
    m0 = modmul64(rr % q, sym_mod_q(b0, q));
    m1 = modmul64(rr % q, sym_mod_q(b1, q));
    if ((det != (i64_t)q && det != -(i64_t)q) || sym_mod_q(a0, q) != m0 || sym_mod_q(a1, q) != m1) {
        logbook(2, "sym: mapped basis (%lld,%lld),(%lld,%lld) map %u det %lld is not L(%llu,%llu)\n",
            (long long)a0, (long long)b0, (long long)a1, (long long)b1, m, (long long)det,
            (unsigned long long)q, (unsigned long long)rr);
        return 0;
    }
    *a0p = (i32_t)a0; *b0p = (i32_t)b0; *a1p = (i32_t)a1; *b1p = (i32_t)b1;
    *sigmap = sg;
    return 1;
}

/* --- member state --- */

/* The global variables of the rational side (and the per-root scalars) into
   member m's slot.  Called after the per-root and per-oddness-class setups,
   which set the bound pointers, and after each of the member's turns. */
static void sym_member_save(u32_t m)
{
    sym_member_t *e = sym_mem + m;
    u32_t s = SYM_OTHER, k;

    e->a0 = a0; e->a1 = a1; e->b0 = b0; e->b1 = b1;
    e->spq_i = spq_i; e->spq_j = spq_j; e->spq_x = spq_x;
    e->smallsieve_aux = smallsieve_aux[s];
    for (k = 0; k < 5; k++) e->smallsieve_auxbound[k] = smallsieve_auxbound[s][k];
    e->smallsieve_tinybound = smallsieve_tinybound[s];
    e->smallsieve_aux1 = smallsieve_aux1[s];
    e->smallsieve_aux1_ub_odd = smallsieve_aux1_ub_odd[s];
    e->smallsieve_aux1_ub = smallsieve_aux1_ub[s];
    e->smallsieve_tinybound1 = smallsieve_tinybound1[s];
    e->smallsieve_aux2 = smallsieve_aux2[s];
    e->smallsieve_aux2_ub = smallsieve_aux2_ub[s];
    e->smallpsieve_aux = smallpsieve_aux[s];
    e->smallpsieve_aux_ub_pow1 = smallpsieve_aux_ub_pow1[s];
    e->smallpsieve_aux_ub_odd = smallpsieve_aux_ub_odd[s];
    e->smallpsieve_aux_ub = smallpsieve_aux_ub[s];
    e->x2FB = x2FB[s];
    e->x2FBs = x2FBs[s];
#ifndef MMX_TD
    e->smalltdsieve_aux = smalltdsieve_aux[s];
#endif
    e->LPri = LPri[s];
    e->current_ij = current_ij[s];
#ifdef USE_MEDSCHED
    e->med_sched = med_sched[s];
#endif
    e->schedules = schedules[s];
    for (k = 0; k < 2; k++) {
        e->tpoly_f[k] = tpoly_f[k];
        e->sieve_report_bounds[k] = sieve_report_bounds[k];
    }
}

/* Member m's slot into the global variables; it becomes sym_cur. */
static void sym_member_load(u32_t m)
{
    sym_member_t *e = sym_mem + m;
    u32_t s = SYM_OTHER, k;

    sym_cur = m;
    sym_sigma = e->sigma;
    a0 = e->a0; a1 = e->a1; b0 = e->b0; b1 = e->b1;
    spq_i = e->spq_i; spq_j = e->spq_j; spq_x = e->spq_x;
    smallsieve_aux[s] = e->smallsieve_aux;
    for (k = 0; k < 5; k++) smallsieve_auxbound[s][k] = e->smallsieve_auxbound[k];
    smallsieve_tinybound[s] = e->smallsieve_tinybound;
    smallsieve_aux1[s] = e->smallsieve_aux1;
    smallsieve_aux1_ub_odd[s] = e->smallsieve_aux1_ub_odd;
    smallsieve_aux1_ub[s] = e->smallsieve_aux1_ub;
    smallsieve_tinybound1[s] = e->smallsieve_tinybound1;
    smallsieve_aux2[s] = e->smallsieve_aux2;
    smallsieve_aux2_ub[s] = e->smallsieve_aux2_ub;
    smallpsieve_aux[s] = e->smallpsieve_aux;
    smallpsieve_aux_ub_pow1[s] = e->smallpsieve_aux_ub_pow1;
    smallpsieve_aux_ub_odd[s] = e->smallpsieve_aux_ub_odd;
    smallpsieve_aux_ub[s] = e->smallpsieve_aux_ub;
    x2FB[s] = e->x2FB;
    x2FBs[s] = e->x2FBs;
#ifndef MMX_TD
    smalltdsieve_aux[s] = e->smalltdsieve_aux;
#endif
    LPri[s] = e->LPri;
    current_ij[s] = e->current_ij;
#ifdef USE_MEDSCHED
    med_sched[s] = e->med_sched;
#endif
    schedules[s] = e->schedules;
    for (k = 0; k < 2; k++) {
        tpoly_f[k] = e->tpoly_f[k];
        sieve_report_bounds[k] = e->sieve_report_bounds[k];
    }
}

/* Storage for members 1..k-1, sized like the siever's own (member 0's)
   rational-side arrays and schedules; the schedule pieces' bounds and logs,
   which do not depend on the root, are shared.  Member 0's slot is the
   siever's own storage, saved here once (its bound pointers are set by the
   setups later). */
static void sym_members_alloc(u32_t k)
{
    u32_t s = SYM_OTHER, m, i, n2 = 0;
    size_t bytes = 0, b_fb = 0, b_med = 0, b_sched = 0;

    sym_mem = xcalloc(k, sizeof(*sym_mem));
    sym_nmem_alloc = k;
    sym_member_save(0);
    sym_mem[0].sigma = 1;
    for (i = 0; i < xFBs[s]; i++)
        if (xFB[s][i].p == 2) n2++;
    for (m = 0; m < k; m++) {
        sym_member_t *e = sym_mem + m;

        e->cand = xmalloc(L1_SIZE * sizeof(*e->cand));
        bytes += L1_SIZE * sizeof(*e->cand);
        if (m == 0) continue;
        e->sigma = 1;
#define SYM_ALLOC(field, n) do { e->field = xmalloc((n) * sizeof(*e->field)); bytes += (n) * sizeof(*e->field); } while (0)
        SYM_ALLOC(smallsieve_aux, 4 * fbis[s]);
        SYM_ALLOC(smallsieve_aux1, 6 * xFBs[s]);
        SYM_ALLOC(smallpsieve_aux, 3 * (fbis[s] + xFBs[s]));
        SYM_ALLOC(smallsieve_aux2, 4 * n2);
        SYM_ALLOC(x2FB, 6 * n2);
#ifndef MMX_TD
        SYM_ALLOC(smalltdsieve_aux, j_per_strip);
        for (i = 0; i < j_per_strip; i++) SYM_ALLOC(smalltdsieve_aux[i], fbis[s]);
#endif
        SYM_ALLOC(LPri, (FBsize[s] + FB_RAS) * RI_SIZE);
        SYM_ALLOC(current_ij, FBsize[s] + FB_RAS);
        if (m == 1) b_fb = bytes;
#ifdef USE_MEDSCHED
        e->med_sched = NULL;
        if (n_medsched_pieces[s] > 0) {
            SYM_ALLOC(med_sched, 1 + n_medsched_pieces[s]);
            SYM_ALLOC(med_sched[0], medsched_alloc[s]);
        }
#endif
        if (m == 1) b_med = bytes - b_fb;
        for (i = 0; i < 2; i++) {
            u32_t j;

            SYM_ALLOC(tpoly_f[i], 1 + poldeg[i]);
            SYM_ALLOC(sieve_report_bounds[i], n_srb_j);
            for (j = 0; j < (u32_t)n_srb_j; j++) {
                e->sieve_report_bounds[i][j] = xmalloc(n_srb_i);
                bytes += n_srb_i;
            }
        }
        /* the schedules: the structs, the per-strip pointer rows and one
           buffer for the buckets, laid out as the siever's own */
        e->schedules = NULL;
        if (n_schedules[s] > 0) {
            size_t total = 0;
            u16_t *buf;

            e->schedules = xmalloc(n_schedules[s] * sizeof(*e->schedules));
            bytes += n_schedules[s] * sizeof(*e->schedules);
            for (i = 0; i < n_schedules[s]; i++) {
                struct schedule_struct *o = schedules[s] + i, *c = e->schedules + i;
                u32_t sl, sp;

                *c = *o;
                c->ri = e->LPri + (o->ri - LPri[s]);
                c->n_strips = o->n_strips >> SYM_SCHED_SHIFT;
                if (c->n_strips == 0) c->n_strips = 1;
                c->schedule = xmalloc((o->n_pieces + 1) * sizeof(*c->schedule));
                bytes += (o->n_pieces + 1) * sizeof(*c->schedule);
                for (sl = 0; sl <= o->n_pieces; sl++) {
                    /* one slot past the strips for the trash bucket of the mod-3 skip (lasched.h) */
                    c->schedule[sl] = xmalloc((c->n_strips + 1) * sizeof(**c->schedule));
                    bytes += (c->n_strips + 1) * sizeof(**c->schedule);
#ifdef LASCHED_SKIP3
                    c->schedule[sl][c->n_strips] = (u16_t *)lasched_trash;
#endif
                }
                c->schedule[0][0] = (u16_t *)total;
                total += o->alloc1;
                for (sp = 1; sp < c->n_strips; sp++) {
                    c->schedule[0][sp] = (u16_t *)total;
                    total += o->alloc;
                }
                if (m == 1)
                    logbook(2, "sym: schedule %u (degree %u, primes %u..%u): %u strips (member %u), %u pieces, "
                        "%llu + %u x %llu bytes\n", i, o->d, FB[s][o->fbi_bounds[0]], FB[s][o->fbi_bounds[o->n_pieces] - 1],
                        o->n_strips, c->n_strips, o->n_pieces, (unsigned long long)(o->alloc1 * sizeof(u16_t)),
                        c->n_strips - 1, (unsigned long long)(o->alloc * sizeof(u16_t)));
            }
            total += 65536 * SE_SIZE * j_per_strip;
            buf = xmalloc(total * sizeof(*buf));
            bytes += total * sizeof(*buf);
            if (m == 1) b_sched = total * sizeof(*buf);
            for (i = 0; i < n_schedules[s]; i++) {
                u32_t sp;

                for (sp = 0; sp < e->schedules[i].n_strips; sp++)
                    e->schedules[i].schedule[0][sp] = buf + (size_t)(e->schedules[i].schedule[0][sp]);
            }
        }
#undef SYM_ALLOC
    }
    sym_mem_bytes = bytes;
    logbook(0, "sym: per extra member %.1f MB: %.1f factor base and small primes, %.1f medium-prime buckets, %.1f schedule buckets\n",
        (bytes / (double)(k > 1 ? k - 1 : 1)) / 1048576.0, b_fb / 1048576.0, b_med / 1048576.0, b_sched / 1048576.0);
}

/* The special-q lattice data of the loaded basis, as the siever computes it
   for every root (block 21 of gnfs-lasieve4e.w): the cells whose (a,b) is
   divisible by q a second time. */
static void sym_compute_spq(void)
{
    i64_t x;

    if (((i64_t)b0) % ((i64_t)special_q) == 0 && ((i64_t)b1) % ((i64_t)special_q) == 0) {
        x = ((i64_t)a0) % ((i64_t)special_q);
        if (x < 0) x += (i64_t)special_q;
        spq_i = (u64_t)x;
        x = ((i64_t)a1) % ((i64_t)special_q);
        if (x < 0) x += (i64_t)special_q;
        spq_j = (u64_t)x;
    }
    else {
        x = ((i64_t)b0) % ((i64_t)special_q);
        if (x < 0) x += (i64_t)special_q;
        spq_i = (u64_t)x;
        x = ((i64_t)b1) % ((i64_t)special_q);
        if (x < 0) x += (i64_t)special_q;
        spq_j = (u64_t)x;
    }
    modulo64 = special_q;
    spq_x = modmul64(spq_i, (u64_t)i_shift);
}

/* At the leader root root_no of the current q (its reduced basis is in a0,
   a1, b0, b1): the members of its orbit.  A follower whose mapped basis
   fails its check is detached from the orbit (it is sieved on its own when
   the root loop reaches it); followers below the resume point are left
   out.  Sets sym_active, sym_nmem and the slots' bases. */
static void sym_orbit_begin(u32_t root_no, u32_t nr, u64_t *rt, u64_t first_root)
{
    u32_t k, nf = 0;

    sym_active = 0;
    sym_nmem = 1;
    sym_lead_a0 = a0; sym_lead_b0 = b0; sym_lead_a1 = a1; sym_lead_b1 = b1;
    sym_mem[0].root = rt[root_no];
    sym_mem[0].map = 0;
    sym_mem[0].sigma = 1;
    sym_mem[0].a0 = a0; sym_mem[0].a1 = a1; sym_mem[0].b0 = b0; sym_mem[0].b1 = b1;
    for (k = root_no + 1; k < nr; k++) {
        sym_member_t *e;

        if (sym_orbit_leader[k] != root_no) continue;
        if (rt[k] < first_root) { sym_orbit_leader[k] = k; continue; }   /* below the resume point: skipped by value */
        if (sym_nmem >= sym_nmem_alloc) Schlendrian("sym: orbit of more than %u roots\n", sym_nmem_alloc);
        e = sym_mem + sym_nmem;
        if (!sym_follower_basis(special_q, rt[k], sym_orbit_map[k], &e->a0, &e->b0, &e->a1, &e->b1, &e->sigma)) {
            sym_orbit_leader[k] = k;    /* detached: an ordinary root of its own */
            n_sym_fallback++;
            continue;
        }
        e->root = rt[k];
        e->map = sym_orbit_map[k];
        logbook(2, "sym: q=%llu r=%llu follows r=%llu, map %u, sigma %d, basis (%d,%d),(%d,%d)\n",
            (unsigned long long)special_q, (unsigned long long)rt[k], (unsigned long long)rt[root_no],
            e->map, e->sigma, e->a0, e->b0, e->a1, e->b1);
        sym_nmem++;
        nf++;
    }
    if (nf > 0) {
        sym_active = 1;
        n_sym_leaders++;
        n_sym_followers += nf;
        logbook(2, "sym: q=%llu r=%llu leads %u, basis (%d,%d),(%d,%d)\n",
            (unsigned long long)special_q, (unsigned long long)rt[root_no], nf, a0, b0, a1, b1);
    }
    else n_sym_plain++;
}

/* Before the per-root setup of member m: its slot and basis into the
   globals, its special-q lattice data; a follower's setup leaves the
   algebraic side alone (sym_setup_skip0). */
static void sym_member_setup_begin(u32_t m)
{
    sym_member_load(m);
    sym_compute_spq();
    sym_setup_skip0 = (m > 0);
}

static void sym_member_setup_end(u32_t m)
{
    sym_setup_skip0 = 0;
    sym_member_save(m);
}

/* --- the strip --- */

/* The position of the leader's cell that a follower with sigma = -1 sees at
   pos, and the other way round (an involution): i -> -i within the strip
   line.  0xffff: the cell has no image (i = -I/2, even i only). */
static u16_t sym_mirror(u16_t pos)
{
    u32_t ii = pos & (n_i - 1), jj = pos >> i_bits;

    if (oddness_type == 2) {        /* even i: st_i = 2 ii, image 2 n_i - 2 ii */
        if (ii == 0) return 0xffff;
        ii = n_i - ii;
    }
    else                            /* odd i: st_i = 2 ii + 1, image 2 (n_i - 1 - ii) + 1 */
        ii = n_i - 1 - ii;
    return (u16_t)((jj << i_bits) | ii);
}

/* Step A, after the algebraic candidate search: keep the candidates. */
static void sym_save_cands(void)
{
    memcpy(sym_cand0, cand, ncand * sizeof(*cand));
    memcpy(sym_sv0, fss_sv, ncand);
    sym_ncand0 = ncand;
}

/* Step B, member m's turn: its state, the medium-prime scheduling of its
   rational side for this strip, and the algebraic candidates in its frame
   (the order does not matter: the prefilter sorts). */
static void sym_member_begin_strip(u32_t m)
{
    u32_t i;

    sym_member_load(m);
    do_medsched(SYM_OTHER);
    ncand = 0;
    if (sym_sigma == 1) {
        memcpy(cand, sym_cand0, sym_ncand0 * sizeof(*cand));
        memcpy(fss_sv, sym_sv0, sym_ncand0);
        ncand = sym_ncand0;
        return;
    }
    for (i = 0; i < sym_ncand0; i++) {
        u16_t p = sym_mirror(sym_cand0[i]);

        if (p == 0xffff) { n_sym_lost++; continue; }
        cand[ncand] = p;
        fss_sv[ncand++] = sym_sv0[i];
    }
}

/* Step B, end of member m's turn: the trial-division prefilter and its
   survivors into the slot. */
static void sym_member_end_strip(u32_t m)
{
    td_prefilter();
    memcpy(sym_mem[m].cand, cand, ncand * sizeof(*cand));
    sym_mem[m].ncand = ncand;
    sym_member_save(m);
}

/* --- the record of step C --- */

static void sym_rec_add(u16_t pos, unsigned char coll, u32_t *primes, u32_t np)
{
    sym_rec_t *e;

    if (sym_rec_n == sym_rec_alloc) {
        sym_rec_alloc = sym_rec_alloc ? 2 * sym_rec_alloc : 1024;
        sym_rec = xrealloc(sym_rec, sym_rec_alloc * sizeof(*sym_rec));
    }
    while (sym_rec_pn + np > sym_rec_palloc) {
        sym_rec_palloc = sym_rec_palloc ? 2 * sym_rec_palloc : 16384;
        sym_rec_p = xrealloc(sym_rec_p, sym_rec_palloc * sizeof(*sym_rec_p));
    }
    e = sym_rec + sym_rec_n++;
    e->pos = pos;
    e->coll = coll;
    e->pstart = (u32_t)sym_rec_pn;
    e->np = np;
    memcpy(sym_rec_p + sym_rec_pn, primes, np * sizeof(*primes));
    sym_rec_pn += np;
}

static int sym_u32_cmp(const void *x, const void *y)
{
    u32_t a = *(const u32_t *)x, b = *(const u32_t *)y;
    return a < b ? -1 : a > b;
}

/* Step C: the algebraic trial-division scan of the strip for the union of
   all members' survivors, in the leader's lattice, into the record.  This
   is the strip's one algebraic scan, so it also steps the small-prime and
   bucket state of that side, as trial_divide's would. */
static void sym_union_scan(void)
{
    clock_t t0 = clock(), lt = t0;
    u32_t m, i, n = 0;
    u16_t last_j = 0;

    for (m = 0; m < sym_nmem; m++) {
        sym_member_t *e = sym_mem + m;

        for (i = 0; i < e->ncand; i++) {
            u16_t p = e->sigma == 1 ? e->cand[i] : sym_mirror(e->cand[i]);

            if (p == 0xffff) Schlendrian("sym: survivor without a leader cell\n");
            if (n >= L1_SIZE) Schlendrian("sym: union of survivors overflows\n");
            sym_sort_buf[n++] = p;
        }
    }
    qsort(sym_sort_buf, n, sizeof(*sym_sort_buf), sym_u32_cmp);
    ncand = 0;
    for (i = 0; i < n; i++)
        if (ncand == 0 || cand[ncand - 1] != (u16_t)sym_sort_buf[i]) cand[ncand++] = (u16_t)sym_sort_buf[i];
    sym_rec_n = 0;
    sym_rec_pn = 0;
    td_scan(SYM_SIDE, &lt, TD_SMALL | TD_LARGE);
    for (i = 0; i < ncand; i++) {
        u16_t strip_j = cand[i] >> i_bits, strip_i = cand[i] & (n_i - 1);
        u32_t tag = fss_sv[i], np;

        td_cand_step(SYM_SIDE, strip_j, &last_j);
        np = (u32_t)(td_cand_primes(SYM_SIDE, tag, strip_i, sym_tmp_primes) - sym_tmp_primes);
        if (np > SYM_TMP_PRIMES) Schlendrian("sym: prime list overflow\n");
        sym_rec_add(cand[i], tds_coll[tag], sym_tmp_primes, np);
    }
    td_strip_end(SYM_SIDE, last_j);
    if (sym_rec_n > sym_rec_max_n) sym_rec_max_n = sym_rec_n;
    if (sym_rec_pn > sym_rec_max_pn) sym_rec_max_pn = sym_rec_pn;
    sym_rec_clock += clock() - t0;
}

/* The recorded algebraic factor base primes of the candidate at pos (in the
   frame of the loaded member), appended at fbp_ptr; *coll says whether
   they must be checked by division. */
static u32_t *sym_rec_primes(u16_t pos, u32_t *fbp_ptr, u32_t *coll)
{
    u32_t lo = 0, hi = (u32_t)sym_rec_n;
    u16_t target = sym_sigma == -1 ? sym_mirror(pos) : pos;

    while (lo < hi) {
        u32_t mid = lo + (hi - lo) / 2;

        if (sym_rec[mid].pos < target) lo = mid + 1;
        else hi = mid;
    }
    if (lo >= sym_rec_n || sym_rec[lo].pos != target)
        Schlendrian("sym: candidate %u not in the record\n", (u32_t)pos);
    memcpy(fbp_ptr, sym_rec_p + sym_rec[lo].pstart, sym_rec[lo].np * sizeof(*fbp_ptr));
    *coll = sym_rec[lo].coll;
    return fbp_ptr + sym_rec[lo].np;
}

/* Steps C and D: in place of trial_divide() for an active orbit (the
   prefilter already ran per member in step B). */
static void sym_trial_divide(void)
{
    u32_t m;

    sym_union_scan();
    for (m = 0; m < sym_nmem; m++) {
        sym_member_load(m);
        memcpy(cand, sym_mem[m].cand, sym_mem[m].ncand * sizeof(*cand));
        ncand = sym_mem[m].ncand;
        td_sides(1);
        sym_member_save(m);
    }
}
