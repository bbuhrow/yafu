/*
 * GPU (CUDA) test, benchmark and microbenchmarks for the word-generic RNS
 * core (grns_core.h).  Phase 2 / Phase 0 of docs/gpu_ecm_rns_plan.md.
 *
 * Mapping "option A": one lane (thread) per number, numbers lane-interleaved
 * (word i of lane l at v[i*L + l]), the per-N tables in global memory read
 * with warp-uniform addresses.  The kernels call the same grns_core.h
 * functions the host reference uses, so results must match word for word.
 *
 *   grns_gpu test  [lanes]          GPU vs host reference, every word of
 *                                   every lane, small + Yao, wb 32 / 30
 *   grns_gpu bench [lanes] [ebits]  powm throughput (shared exponent)
 *   grns_gpu micro                  MAC / constant-source / barrier rates
 *   grns_gpu all                    all three (default)
 */

#include <cuda_runtime.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#include "grns.h"

#define CK(call) do {                                                       \
        cudaError_t _e = (call);                                            \
        if (_e != cudaSuccess) {                                            \
            fprintf(stderr, "CUDA error %s at %s:%d: %s\n", #call,          \
                __FILE__, __LINE__, cudaGetErrorString(_e));                \
            exit(1);                                                        \
        }                                                                   \
    } while (0)

static int g_sms = 0;
static double g_clock_ghz = 0;

// ---------------------------------------------------------------------------
// engines: one interface over both regimes (host + device)
// ---------------------------------------------------------------------------

struct SEng
{
    grns_s_t P;
    __host__ __device__ uint32_t mul(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { return grns_s_mulmod(&P, z, x, y, st); }
    __host__ __device__ void add(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_s_addmod(&P, z, x, y, st); }
    __host__ __device__ void sub(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_s_submod(&P, z, x, y, st); }
};

struct YEng
{
    grns_y_t P;
    __host__ __device__ uint32_t mul(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { return grns_y_mulmod(&P, z, x, y, st); }
    __host__ __device__ void add(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_y_addmod(&P, z, x, y, st); }
    __host__ __device__ void sub(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_y_submod(&P, z, x, y, st); }
};

// device copies of the tables a parameter block points at
struct DevTabs
{
    std::vector<void *> keep;
    const uint32_t *up(const uint32_t *h, size_t n)
    {
        void *d;
        CK(cudaMalloc(&d, (n ? n : 1) * sizeof(uint32_t)));
        CK(cudaMemcpy(d, h, n * sizeof(uint32_t), cudaMemcpyHostToDevice));
        keep.push_back(d);
        return (const uint32_t *)d;
    }
    ~DevTabs()
    {
        for (size_t i = 0; i < keep.size(); i++)
            cudaFree(keep[i]);
    }
};

static SEng dev_engine(const grns_s_t &h, DevTabs &t)
{
    SEng e;
    int nB = h.nB, nC = h.nC;
    e.P = h;
    e.P.db = t.up(h.db, nB);
    e.P.dc = t.up(h.dc, nC);
    e.P.f1 = t.up(h.f1, nB);
    e.P.cmb = t.up(h.cmb, nC);
    e.P.BtoCN = t.up(h.BtoCN, (size_t)(nC + 1) * nB);
    e.P.CtoB = t.up(h.CtoB, (size_t)(nB + 1) * nC);
    e.P.negMC = t.up(h.negMC, nB);
    e.P.subc = t.up(h.subc, (size_t)nB + nC + 1);
    return e;
}

static YEng dev_engine(const grns_y_t &h, DevTabs &t)
{
    YEng e;
    size_t n = h.n, s = h.s;
    e.P = h;
    e.P.db = t.up(h.db, n);
    e.P.dc = t.up(h.dc, n);
    e.P.zB = t.up(h.zB, n);
    e.P.zC = t.up(h.zC, n);
    e.P.Bt = t.up(h.Bt, n * n * h.cB);
    e.P.Ct = t.up(h.Ct, n * n * h.cC);
    e.P.F1 = t.up(h.F1, n * s * s);
    e.P.G1 = t.up(h.G1, n * s * s);
    e.P.G2 = t.up(h.G2, n * s * s);
    e.P.negMC = t.up(h.negMC, n * s);
    e.P.Kb = t.up(h.Kb, n * h.kw);
    e.P.Eb = t.up(h.Eb, n * (s + 1));
    e.P.Ec = t.up(h.Ec, n * (s + 1));
    e.P.BrN = t.up(h.BrN, n);
    e.P.Cr = t.up(h.Cr, n);
    return e;
}

// ---------------------------------------------------------------------------
// kernels
// ---------------------------------------------------------------------------

// The test sequence, one lane: z = xy, w = z^2 (aliased), x = z + w,
// y = z - w, x = xy (aliased).  Bounds: x < 2kN, y < 3kN entering a mul.
// Returns the largest alpha'.
template <class E>
__host__ __device__ uint32_t seq_body(const E &e, uint32_t *x, uint32_t *y, uint32_t *z,
    uint32_t *w, int st, int R)
{
    uint32_t am = 0, a;
    for (int r = 0; r < R; r++)
    {
        a = e.mul(z, x, y, st); am = a > am ? a : am;
        a = e.mul(w, z, z, st); am = a > am ? a : am;
        e.add(x, z, w, st);
        e.sub(y, z, w, st);
        a = e.mul(x, x, y, st); am = a > am ? a : am;
    }
    return am;
}

template <class E>
__global__ void k_seq(E e, uint32_t *x, uint32_t *y, uint32_t *z, uint32_t *w,
    int L, int R, uint32_t *amax)
{
    int l = blockIdx.x * blockDim.x + threadIdx.x;
    if (l >= L)
        return;
    amax[l] = seq_body(e, x + l, y + l, z + l, w + l, L, R);
}

// acc = acc^(2^nbits) * base^(bits) for one chunk of a shared exponent,
// left to right (binary method: one sqr per bit, one mul per set bit)
template <class E>
__global__ void k_powm(E e, uint32_t *acc, const uint32_t *base, const uint8_t *bits,
    int nbits, int L)
{
    int l = blockIdx.x * blockDim.x + threadIdx.x;
    if (l >= L)
        return;
    for (int i = 0; i < nbits; i++)
    {
        e.mul(acc + l, acc + l, acc + l, L);
        if (bits[i])
            e.mul(acc + l, acc + l, base + l, L);
    }
}

// ---------------------------------------------------------------------------
// host helpers
// ---------------------------------------------------------------------------

struct Cfg
{
    int yao, wb, bits, n;       // n = 0: cost-model choice
};

// one configured engine (host + device) and its context
struct Setup
{
    int yao, nw, k, maxalpha;
    grns_s_fixed_t *sfx; grns_s_ctx_t *sctx;
    grns_y_fixed_t *yfx; grns_y_ctx_t *yctx;
    char name[96];

    bool init(const Cfg &c, gmp_randstate_t rs)
    {
        mpz_t N;
        yao = c.yao;
        sfx = NULL; sctx = NULL; yfx = NULL; yctx = NULL;
        if (yao)
        {
            int n = c.n ? c.n : grns_y_choose_n(c.bits, c.wb);
            yfx = n ? grns_y_fixed_init_n(c.bits, c.wb, n) : NULL;
            if (yfx == NULL)
                return false;
            nw = yfx->nwords; k = yfx->k; maxalpha = n + 1;
            sprintf(name, "yao   wb=%d %5d bits n=%2d s=%2d c=%d/%d", c.wb, c.bits, n, yfx->s,
                yfx->cB, yfx->cC);
        }
        else
        {
            sfx = grns_s_fixed_init(c.bits, c.wb);
            if (sfx == NULL)
                return false;
            nw = sfx->nch; k = sfx->k; maxalpha = sfx->nC + 1;
            sprintf(name, "small wb=%d %5d bits K=%3d", c.wb, c.bits, sfx->nB);
        }
        mpz_init(N);
        do
        {
            mpz_urandomb(N, rs, (mp_bitcnt_t)c.bits);
            mpz_setbit(N, (mp_bitcnt_t)(c.bits - 1));
            mpz_setbit(N, 0);
            if (yao)
                yctx = grns_y_ctx_init(yfx, N);
            else
                sctx = grns_s_ctx_init(sfx, N);
        } while (yao ? yctx == NULL : sctx == NULL);
        mpz_clear(N);
        return true;
    }
    void done()
    {
        if (yctx) grns_y_ctx_free(yctx);
        if (yfx) grns_y_fixed_free(yfx);
        if (sctx) grns_s_ctx_free(sctx);
        if (sfx) grns_s_fixed_free(sfx);
    }
    mpz_srcptr N() { return yao ? yctx->N : sctx->N; }
    void to_monty(uint32_t *x, mpz_t a) { if (yao) grns_y_to_monty(yctx, x, a); else grns_s_to_monty(sctx, x, a); }
    void from_monty(mpz_t a, const uint32_t *x) { if (yao) grns_y_from_monty(yctx, a, x); else grns_s_from_monty(sctx, a, x); }
    int check(const uint32_t *x, int bm) { return yao ? grns_y_check(yctx, x, bm) : grns_s_check(sctx, x, bm); }
};

static void lane_put(uint32_t *v, int L, int l, const uint32_t *x, int nw)
{
    for (int i = 0; i < nw; i++)
        v[(size_t)i * L + l] = x[i];
}

static void lane_get(uint32_t *x, const uint32_t *v, int L, int l, int nw)
{
    for (int i = 0; i < nw; i++)
        x[i] = v[(size_t)i * L + l];
}

static uint32_t *dalloc(size_t words)
{
    void *d;
    CK(cudaMalloc(&d, words * sizeof(uint32_t)));
    return (uint32_t *)d;
}

static int blocks_for(int L, int tpb)
{
    return (L + tpb - 1) / tpb;
}

// ---------------------------------------------------------------------------
// test: GPU vs host reference
// ---------------------------------------------------------------------------

template <class E>
static int run_seq(const E &he, const E &de, Setup &S, int L, int R, gmp_randstate_t rs)
{
    int nw = S.nw, bad = 0;
    size_t words = (size_t)nw * L;
    std::vector<uint32_t> x(words), y(words), z(words, 0), w(words, 0);
    std::vector<uint32_t> gx(words), gy(words), gz(words), gw(words), one(nw);
    std::vector<uint32_t> amax(L), hmax(L);
    uint32_t *dx = dalloc(words), *dy = dalloc(words), *dz = dalloc(words), *dw = dalloc(words);
    uint32_t *da = dalloc(L);
    mpz_t a;
    cudaEvent_t t0, t1;
    float ms;

    mpz_init(a);
    for (int l = 0; l < L; l++)
    {
        mpz_urandomm(a, rs, S.N());
        S.to_monty(one.data(), a);
        lane_put(x.data(), L, l, one.data(), nw);
        mpz_urandomm(a, rs, S.N());
        S.to_monty(one.data(), a);
        lane_put(y.data(), L, l, one.data(), nw);
    }
    CK(cudaMemcpy(dx, x.data(), words * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dy, y.data(), words * 4, cudaMemcpyHostToDevice));
    CK(cudaMemset(dz, 0, words * 4));
    CK(cudaMemset(dw, 0, words * 4));

    CK(cudaEventCreate(&t0)); CK(cudaEventCreate(&t1));
    CK(cudaEventRecord(t0));
    k_seq<E><<<blocks_for(L, 128), 128>>>(de, dx, dy, dz, dw, L, R, da);
    CK(cudaGetLastError());
    CK(cudaEventRecord(t1));
    CK(cudaEventSynchronize(t1));
    CK(cudaEventElapsedTime(&ms, t0, t1));
    CK(cudaMemcpy(gx.data(), dx, words * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(gy.data(), dy, words * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(gz.data(), dz, words * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(gw.data(), dw, words * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(amax.data(), da, (size_t)L * 4, cudaMemcpyDeviceToHost));

    // host reference on the same interleaved arrays
    for (int l = 0; l < L; l++)
        hmax[l] = seq_body(he, x.data() + l, y.data() + l, z.data() + l, w.data() + l, L, R);

    if (memcmp(x.data(), gx.data(), words * 4) || memcmp(y.data(), gy.data(), words * 4) ||
        memcmp(z.data(), gz.data(), words * 4) || memcmp(w.data(), gw.data(), words * 4))
    {
        int first = -1, nl = 0;
        for (int l = 0; l < L; l++)
            for (int i = 0; i < nw; i++)
            {
                size_t o = (size_t)i * L + l;
                if (x[o] != gx[o] || y[o] != gy[o] || z[o] != gz[o] || w[o] != gw[o])
                {
                    if (first < 0) first = l;
                    nl++;
                    break;
                }
            }
        printf("  FAIL %s: %d lanes differ from the host reference (first lane %d)\n",
            S.name, nl, first);
        bad++;
    }
    if (memcmp(amax.data(), hmax.data(), (size_t)L * 4))
    {
        printf("  FAIL %s: alpha' differs from the host reference\n", S.name);
        bad++;
    }
    for (int l = 0; l < L; l++)
        if (amax[l] > (uint32_t)S.maxalpha)
        {
            printf("  FAIL %s: lane %d alpha' %u out of range\n", S.name, l, amax[l]);
            bad++;
            break;
        }
    // representation checks on a few lanes (bounds: x, z, w < kN, y < 3kN)
    for (int l = 0; l < L && l < 8; l++)
    {
        lane_get(one.data(), gx.data(), L, l, nw);
        int c1 = S.check(one.data(), S.k);
        lane_get(one.data(), gy.data(), L, l, nw);
        int c2 = S.check(one.data(), 3 * S.k);
        if (c1 || c2)
        {
            printf("  FAIL %s: lane %d representation check %d/%d\n", S.name, l, c1, c2);
            bad++;
            break;
        }
    }
    {
        cudaFuncAttributes fa;
        CK(cudaFuncGetAttributes(&fa, k_seq<E>));
        printf("%-46s %6d lanes: %s  (%.2f ms, %d regs, %d B local)\n", S.name, L,
            bad ? "FAILED" : "ok, bit-identical", ms, fa.numRegs, (int)fa.localSizeBytes);
    }

    cudaFree(dx); cudaFree(dy); cudaFree(dz); cudaFree(dw); cudaFree(da);
    CK(cudaEventDestroy(t0)); CK(cudaEventDestroy(t1));
    mpz_clear(a);
    return bad;
}

static int test_cfg(const Cfg &c, int L, int R, gmp_randstate_t rs)
{
    Setup S;
    int bad;
    if (!S.init(c, rs))
    {
        printf("%s wb=%d %d bits n=%d: no setup\n", c.yao ? "yao  " : "small", c.wb, c.bits, c.n);
        return 0;
    }
    DevTabs t;
    if (S.yao)
    {
        YEng he; he.P = S.yctx->P;
        bad = run_seq(he, dev_engine(S.yctx->P, t), S, L, R, rs);
    }
    else
    {
        SEng he; he.P = S.sctx->P;
        bad = run_seq(he, dev_engine(S.sctx->P, t), S, L, R, rs);
    }
    S.done();
    return bad;
}

static int do_test(int L)
{
    static const Cfg cfgs[] = {
        { 0, 32, 256, 0 }, { 0, 32, 1024, 0 }, { 0, 32, 2048, 0 }, { 0, 30, 1024, 0 },
        { 1, 32, 512, 0 }, { 1, 32, 1024, 0 }, { 1, 32, 2048, 0 }, { 1, 32, 2048, 7 },
        { 1, 32, 2048, 12 }, { 1, 32, 3072, 0 }, { 1, 32, 4096, 0 }, { 1, 32, 8192, 0 },
        { 1, 30, 2048, 0 }, { 1, 30, 4096, 0 },
    };
    gmp_randstate_t rs;
    int bad = 0;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, 2026);
    printf("\n== test: GPU vs host reference (word for word), %d lanes ==\n", L);
    for (size_t i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++)
        bad += test_cfg(cfgs[i], cfgs[i].bits > 4096 ? (L < 1024 ? L : 1024) : L, 3, rs);
    printf("test: %s (%d failures)\n", bad ? "FAILED" : "PASSED", bad);
    gmp_randclear(rs);
    return bad;
}

// ---------------------------------------------------------------------------
// bench: powm throughput, exponent shared by all lanes
// ---------------------------------------------------------------------------

template <class E>
static int run_powm(const E &de, Setup &S, int L, int ebits, gmp_randstate_t rs)
{
    int nw = S.nw, bad = 0, nmul = 0;
    size_t words = (size_t)nw * L;
    std::vector<uint32_t> b(words), r(words), one(nw);
    std::vector<uint8_t> bits(ebits);
    mpz_t base[4];
    uint32_t *db = dalloc(words), *dacc = dalloc(words);
    uint8_t *dbits;
    mpz_t e, a, want;
    cudaEvent_t t0, t1;
    float ms;

    mpz_init(e); mpz_init(a); mpz_init(want);
    for (int i = 0; i < 4; i++)
        mpz_init(base[i]);
    mpz_urandomb(e, rs, (mp_bitcnt_t)ebits);
    mpz_setbit(e, (mp_bitcnt_t)(ebits - 1));
    for (int i = 0; i < ebits; i++)
    {
        bits[i] = (uint8_t)mpz_tstbit(e, (mp_bitcnt_t)(ebits - 1 - i));
        nmul += 1 + bits[i];
    }
    nmul -= 2;      // the top bit: acc starts at base
    for (int l = 0; l < L; l++)
    {
        mpz_urandomm(a, rs, S.N());
        if (l < 4)
            mpz_set(base[l], a);
        S.to_monty(one.data(), a);
        lane_put(b.data(), L, l, one.data(), nw);
    }
    CK(cudaMalloc(&dbits, ebits));
    CK(cudaMemcpy(dbits, bits.data(), ebits, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(db, b.data(), words * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dacc, b.data(), words * 4, cudaMemcpyHostToDevice));

    // warm-up launch (0 bits), then chunks of bits, short enough for a
    // display watchdog
    k_powm<E><<<blocks_for(L, 128), 128>>>(de, dacc, db, dbits + 1, 0, L);
    CK(cudaDeviceSynchronize());
    CK(cudaEventCreate(&t0)); CK(cudaEventCreate(&t1));
    CK(cudaEventRecord(t0));
    const int chunk = 8;
    for (int i = 1; i < ebits; i += chunk)
    {
        int nb = (ebits - i < chunk) ? ebits - i : chunk;
        k_powm<E><<<blocks_for(L, 128), 128>>>(de, dacc, db, dbits + i, nb, L);
    }
    CK(cudaGetLastError());
    CK(cudaEventRecord(t1));
    CK(cudaEventSynchronize(t1));
    CK(cudaEventElapsedTime(&ms, t0, t1));
    CK(cudaMemcpy(r.data(), dacc, words * 4, cudaMemcpyDeviceToHost));

    for (int l = 0; l < 4 && l < L; l++)
    {
        lane_get(one.data(), r.data(), L, l, nw);
        S.from_monty(a, one.data());
        mpz_powm(want, base[l], e, S.N());
        if (mpz_cmp(a, want) != 0)
            bad++;
    }
    {
        double total = (double)nmul * L;
        printf("%-46s %6d lanes: %8.1f us/number  %7.1f ns/mulmod/number  %8.3f Gmulmod/s  %s\n",
            S.name, L, 1000.0 * ms / L, 1e6 * ms / total, total / (ms * 1e6),
            bad ? "WRONG vs mpz_powm" : "ok");
    }
    cudaFree(db); cudaFree(dacc); cudaFree(dbits);
    CK(cudaEventDestroy(t0)); CK(cudaEventDestroy(t1));
    mpz_clear(e); mpz_clear(a); mpz_clear(want);
    for (int i = 0; i < 4; i++)
        mpz_clear(base[i]);
    return bad;
}

static int do_bench(int L, int ebits_cap)
{
    static const Cfg cfgs[] = {
        { 0, 32, 1024, 0 }, { 0, 32, 2048, 0 },
        { 1, 32, 512, 0 }, { 1, 32, 1024, 0 }, { 1, 32, 1536, 0 }, { 1, 32, 2048, 0 },
        { 1, 32, 3072, 0 }, { 1, 32, 4096, 0 }, { 1, 30, 2048, 0 }, { 1, 30, 4096, 0 },
    };
    gmp_randstate_t rs;
    int bad = 0;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, 7);
    printf("\n== bench: powm, binary method, exponent = min(bits, %d) shared by all lanes ==\n",
        ebits_cap);
    printf("(compare: CPU Rocket Lake IFMA, 1 core, 2048-bit powm with a full-size exponent:\n"
        " Yao8 285 us, AVX-ECM template 344 us, mpz_powm 2005 us; rns_design.md 0d)\n");
    for (size_t i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++)
    {
        Setup S;
        if (!S.init(cfgs[i], rs))
            continue;
        int eb = cfgs[i].bits < ebits_cap ? cfgs[i].bits : ebits_cap;
        DevTabs t;
        if (S.yao)
            bad += run_powm(dev_engine(S.yctx->P, t), S, L, eb, rs);
        else
            bad += run_powm(dev_engine(S.sctx->P, t), S, L, eb, rs);
        S.done();
    }
    printf("bench: %s\n", bad ? "SOME RESULTS WRONG" : "all results checked against mpz_powm");
    gmp_randclear(rs);
    return bad;
}

// ---------------------------------------------------------------------------
// micro: Phase 0 rates
// ---------------------------------------------------------------------------

#define MTAB 1024
__constant__ uint32_t c_tab[MTAB];

// (h:m:l) += a*b, 96-bit accumulator in three 32-bit registers, PTX carry chain
#define MAC96(h, m, l, a, b)                                                \
    asm("mad.lo.cc.u32 %0, %3, %4, %0;\n\t"                                 \
        "madc.hi.cc.u32 %1, %3, %4, %1;\n\t"                                \
        "addc.u32 %2, %2, 0;"                                               \
        : "+r"(l), "+r"(m), "+r"(h) : "r"(a), "r"(b))

#define NACC 8

// SRC 0: __constant__, compile-time index (bank operand)
//     1: __constant__, runtime uniform index
//     2: shared memory, runtime uniform index (broadcast)
//     3: global __ldg, runtime uniform index
template <int SRC>
__global__ void k_mac96(const uint32_t *g_tab, uint32_t *out, int iters)
{
    __shared__ uint32_t s_tab[MTAB];
    for (int i = threadIdx.x; i < MTAB; i += blockDim.x)
        s_tab[i] = g_tab[i];
    __syncthreads();

    uint32_t a[NACC], l[NACC], m[NACC], h[NACC];
    for (int k = 0; k < NACC; k++)
    {
        a[k] = threadIdx.x * 2654435761u + k * 40503u + 1;
        l[k] = m[k] = h[k] = 0;
    }
    for (int it = 0; it < iters; it++)
    {
        int base = (it * 64) & (MTAB - 1);
#pragma unroll
        for (int j = 0; j < 64; j++)
        {
            uint32_t b;
            if (SRC == 0) b = c_tab[j];
            else if (SRC == 1) b = c_tab[base + j];
            else if (SRC == 2) b = s_tab[base + j];
            else b = __ldg(&g_tab[base + j]);
#pragma unroll
            for (int k = 0; k < NACC; k++)
                MAC96(h[k], m[k], l[k], a[k], b);
        }
#pragma unroll
        for (int k = 0; k < NACC; k++)
            a[k] ^= l[k];
    }
    uint32_t r = 0;
    for (int k = 0; k < NACC; k++)
        r ^= l[k] ^ m[k] ^ h[k];
    out[blockIdx.x * blockDim.x + threadIdx.x] = r;
}

// the portable C form (grns_core's host GRNS_ACC): 64-bit lo += p, hi += carry
#define ACC_C(hi, lo, a, b) do {                            \
        uint64_t _p = (uint64_t)(a) * (b);                  \
        (lo) += _p;                                         \
        (hi) += ((lo) < _p);                                \
    } while (0)
__global__ void k_mac96c(uint32_t *out, int iters)
{
    uint32_t a[NACC], h[NACC];
    uint64_t lo[NACC];
    for (int k = 0; k < NACC; k++)
    {
        a[k] = threadIdx.x * 2654435761u + k * 40503u + 1;
        lo[k] = 0; h[k] = 0;
    }
    for (int it = 0; it < iters; it++)
    {
#pragma unroll
        for (int j = 0; j < 64; j++)
        {
            uint32_t b = c_tab[j];
#pragma unroll
            for (int k = 0; k < NACC; k++)
                ACC_C(h[k], lo[k], a[k], b);
        }
#pragma unroll
        for (int k = 0; k < NACC; k++)
            a[k] ^= (uint32_t)lo[k];
    }
    uint32_t r = 0;
    for (int k = 0; k < NACC; k++)
        r ^= (uint32_t)lo[k] ^ (uint32_t)(lo[k] >> 32) ^ h[k];
    out[blockIdx.x * blockDim.x + threadIdx.x] = r;
}

// W30: 30-bit operands, 64-bit accumulator (IMAD.WIDE), carry-out every 16
__global__ void k_mac64w(uint32_t *out, int iters)
{
    uint32_t a[NACC], top[NACC];
    uint64_t acc[NACC];
    for (int k = 0; k < NACC; k++)
    {
        a[k] = (threadIdx.x * 2654435761u + k * 40503u + 1) & 0x3fffffffu;
        acc[k] = 0; top[k] = 0;
    }
    for (int it = 0; it < iters; it++)
    {
#pragma unroll
        for (int j = 0; j < 64; j++)
        {
            uint32_t b = c_tab[j] & 0x3fffffffu;
#pragma unroll
            for (int k = 0; k < NACC; k++)
                acc[k] += (uint64_t)a[k] * b;
            if ((j & 15) == 15)
            {
#pragma unroll
                for (int k = 0; k < NACC; k++)
                {
                    top[k] += (uint32_t)(acc[k] >> 32);
                    acc[k] &= 0xffffffffu;
                }
            }
        }
#pragma unroll
        for (int k = 0; k < NACC; k++)
            a[k] = (a[k] ^ (uint32_t)acc[k]) & 0x3fffffffu;
    }
    uint32_t r = 0;
    for (int k = 0; k < NACC; k++)
        r ^= (uint32_t)acc[k] ^ top[k];
    out[blockIdx.x * blockDim.x + threadIdx.x] = r;
}

__global__ void k_sync(uint32_t *out, int iters)
{
    uint32_t x = threadIdx.x;
    for (int i = 0; i < iters; i++)
    {
        x = x * 3 + 1;
        __syncthreads();
    }
    out[blockIdx.x * blockDim.x + threadIdx.x] = x;
}

static float time_launch(void (*launch)(void *), void *arg)
{
    cudaEvent_t t0, t1;
    float ms;
    CK(cudaEventCreate(&t0)); CK(cudaEventCreate(&t1));
    launch(arg);                    // warm-up
    CK(cudaDeviceSynchronize());
    CK(cudaEventRecord(t0));
    launch(arg);
    CK(cudaEventRecord(t1));
    CK(cudaEventSynchronize(t1));
    CK(cudaGetLastError());
    CK(cudaEventElapsedTime(&ms, t0, t1));
    CK(cudaEventDestroy(t0)); CK(cudaEventDestroy(t1));
    return ms;
}

struct MicroArg
{
    int which, blocks, tpb, iters;
    uint32_t *g_tab, *out;
};

static void launch_micro(void *p)
{
    MicroArg *m = (MicroArg *)p;
    switch (m->which)
    {
    case 0: k_mac96<0><<<m->blocks, m->tpb>>>(m->g_tab, m->out, m->iters); break;
    case 1: k_mac96<1><<<m->blocks, m->tpb>>>(m->g_tab, m->out, m->iters); break;
    case 2: k_mac96<2><<<m->blocks, m->tpb>>>(m->g_tab, m->out, m->iters); break;
    case 3: k_mac96<3><<<m->blocks, m->tpb>>>(m->g_tab, m->out, m->iters); break;
    case 4: k_mac96c<<<m->blocks, m->tpb>>>(m->out, m->iters); break;
    case 5: k_mac64w<<<m->blocks, m->tpb>>>(m->out, m->iters); break;
    case 6: k_sync<<<m->blocks, m->tpb>>>(m->out, m->iters); break;
    }
}

static int do_micro(void)
{
    static const char *names[] = {
        "W32 PTX 96-bit acc, b = __constant__ (bank operand)",
        "W32 PTX 96-bit acc, b = __constant__ runtime index",
        "W32 PTX 96-bit acc, b = shared broadcast",
        "W32 PTX 96-bit acc, b = global __ldg uniform",
        "W32 portable C 96-bit acc (64-bit add + compare)",
        "W30 64-bit acc (IMAD.WIDE), carry-out / 16",
    };
    std::vector<uint32_t> tab(MTAB);
    MicroArg m;
    for (int i = 0; i < MTAB; i++)
        tab[i] = (uint32_t)(i * 2246822519u + 3266489917u);
    CK(cudaMemcpyToSymbol(c_tab, tab.data(), MTAB * 4));
    m.g_tab = dalloc(MTAB);
    CK(cudaMemcpy(m.g_tab, tab.data(), MTAB * 4, cudaMemcpyHostToDevice));
    m.tpb = 256;
    m.blocks = g_sms * 8;
    m.out = dalloc((size_t)m.blocks * m.tpb);
    m.iters = 2000;

    printf("\n== micro: %d SMs, %.3f GHz (reported max clock) ==\n", g_sms, g_clock_ghz);
    for (int w = 0; w < 6; w++)
    {
        m.which = w;
        float ms = time_launch(launch_micro, &m);
        double macs = (double)m.blocks * m.tpb * m.iters * 64 * NACC;
        double gmac = macs / (ms * 1e6);
        printf("%-52s %8.1f GMAC/s  %6.1f MAC/clk/SM\n", names[w], gmac,
            gmac / (g_sms * g_clock_ghz));
    }
    for (int warps = 4; warps <= 32; warps *= 2)
    {
        m.which = 6;
        m.tpb = 32 * warps;
        int act = 0;
        CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&act, k_sync, m.tpb, 0));
        m.blocks = g_sms * (act > 0 ? act : 1);
        m.iters = 20000;
        float ms = time_launch(launch_micro, &m);
        // blocks per SM run concurrently: report per-block barrier time
        int per_sm = (m.blocks + g_sms - 1) / g_sms;
        printf("__syncthreads, %2d warps/block, %2d blocks/SM: %6.1f ns/barrier/block "
            "(%.0f clk)\n", warps, per_sm, 1e6 * ms / m.iters,
            1e6 * ms / m.iters * g_clock_ghz);
    }
    cudaFree(m.g_tab);
    cudaFree(m.out);
    return 0;
}

// ---------------------------------------------------------------------------

int main(int argc, char **argv)
{
    const char *mode = argc > 1 ? argv[1] : "all";
    int dev = 0, clk_khz = 0, bad = 0, L, ebits = 1024;
    cudaDeviceProp prop;

    CK(cudaGetDevice(&dev));
    CK(cudaGetDeviceProperties(&prop, dev));
    CK(cudaDeviceGetAttribute(&clk_khz, cudaDevAttrClockRate, dev));
    g_sms = prop.multiProcessorCount;
    g_clock_ghz = clk_khz / 1e6;
    printf("device: %s, cc %d.%d, %d SMs, %.3f GHz, %.1f GB\n", prop.name, prop.major,
        prop.minor, g_sms, g_clock_ghz, prop.totalGlobalMem / 1e9);
    printf("limits: GRNS_S_MAXK %d, GRNS_Y_MAXN %d, GRNS_Y_MAXS %d, GRNS_Y_MAXC %d\n",
        GRNS_S_MAXK, GRNS_Y_MAXN, GRNS_Y_MAXS, GRNS_Y_MAXC);

    if (!strcmp(mode, "test") || !strcmp(mode, "all"))
    {
        L = (argc > 2 && strcmp(mode, "all")) ? atoi(argv[2]) : 4096;
        bad += do_test(L);
    }
    if (!strcmp(mode, "bench") || !strcmp(mode, "all"))
    {
        L = (argc > 2 && strcmp(mode, "all")) ? atoi(argv[2]) : g_sms * 256;
        if (argc > 3 && strcmp(mode, "all"))
            ebits = atoi(argv[3]);
        bad += do_bench(L, ebits);
    }
    if (!strcmp(mode, "micro") || !strcmp(mode, "all"))
        bad += do_micro();
    return bad != 0;
}
