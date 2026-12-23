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
 *   grns_gpu ecm [lanes] [B1]       Edwards ECM stage 1 (Phase 3): correctness
 *                                   (GPU vs host runner vs affine oracle vs
 *                                   a planted factor), then curves/s timing
 *   grns_gpu run <N> [-b1 B1] [-c curves] [-o file] [-m0 sigma0] [-q]
 *                                   factor a given N: option-C stage 1 on a
 *                                   full wave of Edwards curves (-c default,
 *                                   or rounded up to a wave), report any
 *                                   stage-1 factor, write a GMP-ECM resume
 *                                   line per surviving curve (default
 *                                   gpu_save_b1.txt) for an FFT stage 2
 *   grns_gpu ecmc [lanes] [B1]      the same stage 1 with the warp = 32 curves
 *                                   register-resident kernels (Phase 4, "option
 *                                   C", grns_edw_ops_c.h): correctness against
 *                                   the option-A host runner word for word, the
 *                                   affine oracle and a planted factor, then
 *                                   timing at the same sizes as ecm
 *   grns_gpu all                    all five (default)
 *
 * -d N (anywhere on the line) runs on CUDA device N (CUDA's numbering, the
 * same as nvidia-smi's with CUDA_DEVICE_ORDER=PCI_BUS_ID); default 0.
 */

#include <cuda_runtime.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#include "grns_eng.h"
#include "grns_edw.h"
#include "grns_edw_ops.h"
#include "grns_edw_ops_c.h"
#include "gmont_ops_c.h"
#include "grns_edw_drv.h"

#define CK(call) do {                                                       \
        cudaError_t _e = (call);                                            \
        if (_e != cudaSuccess) {                                            \
            fprintf(stderr, "CUDA error %s at %s:%d: %s\n", #call,          \
                __FILE__, __LINE__, cudaGetErrorString(_e));                \
            exit(1);                                                        \
        }                                                                   \
    } while (0)

static int g_sms = 0;
static int g_force_rns = 0;         // -rns: use the RNS kernels even where a CIOS config exists
static int g_dpf = 0;               // -dpf: the FP64 engine (CDpf) where one is compiled
static int g_occ = 0;               // -occ K: pad dynamic smem so at most K chain blocks fit per SM (0: no cap)

// The CIOS setup for a b-bit modulus, if one is compiled and not overridden.
// This is the production path at every size the CIOS configurations cover
// (2048 bits by default): run 4 measured integer CIOS ahead of both of the
// alternatives everywhere they overlap.  The RNS Yao kernels (-rns) never won
// below 1536 bits and only tied at 1536 and 2048 (849 vs 854, 1862 vs 1880),
// and the FP64 engine (-dpf) lost at every size it was measured, by 13% at
// 256 bits rising to 36% at 1024 -- and that was on an A100 at 1:2 FP64, where
// the consumer targets are 1:32 or worse.  Both are kept as correctness
// references and for sizes past the CIOS range.
static bool cios_cfg(int bits, Cfg &c)
{
    int L, fs, tpi, n;
    if (g_force_rns)
        return false;
    if (g_dpf && gdpf_choose(bits, &n))
    {
        c.yao = 0; c.wb = 32; c.n = 0; c.mont = 2; c.bits = bits;
        return true;
    }
    if (!gmont_choose(bits, &L, &fs, &tpi))
        return false;
    c.yao = 0; c.wb = 32; c.n = 0; c.mont = 1; c.bits = bits;
    return true;
}
static double g_clock_ghz = 0;

// ---------------------------------------------------------------------------
// engines: one interface over both regimes (host + device)
// ---------------------------------------------------------------------------

// device copies of the tables a parameter block points at
// Option-C kernels read the per-modulus tables (identical for every curve) from the
// __constant__ bank (GRNS_CONST_TABS, default on): up() then stages a table and returns
// its word offset disguised as a pointer, commit() uploads the staging area, and the
// kernel prologue (ct_rebase) turns the offsets back into c_rnstab + offset so that ptxas
// sees a constant-space address and emits LDC.  Which configurations use the bank is
// R::CT (CYao: tables of at most GRNS_CT_MAXW words); -DGRNS_CONST_TABS=0 keeps every
// configuration's tables in global memory.
#ifndef GRNS_CONST_TABS
#define GRNS_CONST_TABS 1
#endif
#ifndef GRNS_CT_WORDS
#define GRNS_CT_WORDS 15360         // 60 KB of the 64 KB bank (kernel params live in bank 0)
#endif
#if GRNS_CONST_TABS
__constant__ uint32_t c_rnstab[GRNS_CT_WORDS];
#endif
// does R read its tables from the constant bank?
template <class R> struct UseCT { enum { v = GRNS_CONST_TABS && R::CT }; };

struct DevTabs
{
    std::vector<void *> keep;
    bool cmode = false;                 // stage into the constant bank instead of global memory
    std::vector<uint32_t> stage;
    void commit()
    {
#if GRNS_CONST_TABS
        if (stage.empty())
            return;
        if (stage.size() > GRNS_CT_WORDS)
        {
            fprintf(stderr, "constant tables need %d words (> %d): rebuild with -DGRNS_CONST_TABS=0\n",
                (int)stage.size(), GRNS_CT_WORDS);
            exit(1);
        }
        CK(cudaMemcpyToSymbol(c_rnstab, stage.data(), stage.size() * sizeof(uint32_t)));
#endif
    }
    const uint32_t *up(const uint32_t *h, size_t n)
    {
#if GRNS_CONST_TABS
        if (cmode)
        {
            size_t off = stage.size();
            stage.insert(stage.end(), h, h + n);
            return (const uint32_t *)(uintptr_t)off;
        }
#endif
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

// pipe throughput for the CIOS engines: MODE 0: 52 x 52 products as CDpf
// does them (2 DFMA + DADD, hi / lo added to 64-bit integers); MODE 1: 32 x 32
// products (IMAD.WIDE) added to 64-bit integers; MODE 2: both, alternating
// accumulators (do the FP64 and integer pipes overlap?).  b from a uniform
// global table (one load per j for all NACC products).
template <int MODE>
__global__ void k_pipe(const double *dtab, uint32_t *out, int iters)
{
    double ad[NACC];
    uint32_t ai[NACC];
    uint64_t acc[NACC], acc2[NACC];
    for (int k = 0; k < NACC; k++)
    {
        ai[k] = threadIdx.x * 2654435761u + k * 40503u + 1;
        ad[k] = gdpf_of(((uint64_t)ai[k] * 0x9e3779b97f4a7c15ull) & GMONT_M52);
        acc[k] = 0; acc2[k] = 0;
    }
    for (int it = 0; it < iters; it++)
    {
#pragma unroll
        for (int j = 0; j < 64; j++)
        {
            const double bd = __ldg(dtab + j);
            const uint32_t bi = c_tab[j];
#pragma unroll
            for (int k = 0; k < NACC; k++)
            {
                if (MODE == 0 || (MODE == 2 && (k & 1) == 0))
                {
                    uint64_t h, l;
                    gdpf_prod(ad[k], bd, h, l);
                    acc[k] += h;
                    acc2[k] += l;
                }
                else
                    acc[k] += (uint64_t)ai[k] * bi;
            }
        }
#pragma unroll
        for (int k = 0; k < NACC; k++)
        {
            ai[k] ^= (uint32_t)acc[k];
            ad[k] = gdpf_of((acc[k] ^ acc2[k]) & GMONT_M52);
        }
    }
    uint32_t r = 0;
    for (int k = 0; k < NACC; k++)
        r ^= (uint32_t)acc[k] ^ (uint32_t)(acc[k] >> 32) ^ (uint32_t)acc2[k];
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
    double *d_tab;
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
    case 7: k_pipe<0><<<m->blocks, m->tpb>>>(m->d_tab, m->out, m->iters); break;
    case 8: k_pipe<1><<<m->blocks, m->tpb>>>(m->d_tab, m->out, m->iters); break;
    case 9: k_pipe<2><<<m->blocks, m->tpb>>>(m->d_tab, m->out, m->iters); break;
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
    {
        // the CIOS engines' products: FP64 (52-bit) vs IMAD.WIDE (32-bit), alone and mixed
        std::vector<double> dt(64);
        for (int i = 0; i < 64; i++)
            dt[i] = (double)(((uint64_t)tab[i] * 0x9e3779b97f4a7c15ull) & GMONT_M52);
        CK(cudaMalloc(&m.d_tab, 64 * sizeof(double)));
        CK(cudaMemcpy(m.d_tab, dt.data(), 64 * sizeof(double), cudaMemcpyHostToDevice));
        static const char *pn[] = { "FP64 52x52 products (2 DFMA + DADD), int64 acc",
                                    "IMAD.WIDE 32x32 products, int64 acc",
                                    "half FP64 52x52, half IMAD.WIDE 32x32 (mixed)" };
        for (int w = 0; w < 3; w++)
        {
            m.which = 7 + w;
            m.iters = 500;
            float ms = time_launch(launch_micro, &m);
            const double prods = (double)m.blocks * m.tpb * m.iters * 64 * NACC;
            const double nf = w == 0 ? prods : w == 1 ? 0 : prods / 2;    // 52-bit products
            const double ni = prods - nf;                                   // 32-bit products
            const double clk = ms * 1e6 * g_sms * g_clock_ghz;              // SM-clocks
            printf("%-52s %6.1f products/clk/SM  %8.0f bit^2/clk/SM\n", pn[w], prods / clk,
                (nf * 2704.0 + ni * 1024.0) / clk);
        }
        cudaFree(m.d_tab);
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
// ecm: Edwards stage 1, one curve per thread (Phase 3)
// ---------------------------------------------------------------------------

template <class E>
__global__ void k_edw_table(E e, uint32_t *buf, int L, int nw, int ntab)
{
    int l = blockIdx.x * blockDim.x + threadIdx.x;
    if (l >= L)
        return;
    EdwView V;
    V.b = buf + l; V.vs = (size_t)nw * L; V.st = L;
    edw_table(e, V, ntab);
}

template <class E>
__global__ void k_edw_chain(E e, uint32_t *buf, const int16_t *dig, int L, int nw,
    int hi, int lo, int top, int mixed)
{
    int l = blockIdx.x * blockDim.x + threadIdx.x;
    if (l >= L)
        return;
    EdwView V;
    V.b = buf + l; V.vs = (size_t)nw * L; V.st = L;
    edw_chain(e, V, dig, hi, lo, top, mixed);
}

// runner for EdwJob::run: the chain is split into launches over digit
// ranges, the range length adapted from event timings to about target_ms
// GRNS_TARGET_MS=<ms> overrides the per-launch time target; >= 1e6 means one launch for the
// whole chain (compute GPUs without a display watchdog; a display GPU will hit the TDR).
static double launch_target_ms(double dflt)
{
    const char *e = getenv("GRNS_TARGET_MS");
    return (e && atof(e) > 0) ? atof(e) : dflt;
}
#define GRNS_ONE_LAUNCH(t) ((t) >= 1e6)

template <class E>
struct GpuRunner
{
    E de;
    EdwJob &job;
    uint32_t *dbuf;
    int16_t *ddig;
    int step, launches;
    double ms_total, target_ms;
    cudaEvent_t t0, t1;

    GpuRunner(const E &e, EdwJob &j) : de(e), job(j), step(8), launches(0), ms_total(0), target_ms(launch_target_ms(100))
    {
        dbuf = dalloc(job.words());
        CK(cudaMemcpy(dbuf, job.buf.data(), job.words() * 4, cudaMemcpyHostToDevice));
        CK(cudaMalloc(&ddig, job.digcap() * sizeof(int16_t)));
        CK(cudaEventCreate(&t0)); CK(cudaEventCreate(&t1));
    }
    ~GpuRunner()
    {
        cudaFree(dbuf); cudaFree(ddig);
        cudaEventDestroy(t0); cudaEventDestroy(t1);
    }
    float done_ms()
    {
        float ms;
        CK(cudaGetLastError());
        CK(cudaEventRecord(t1));
        CK(cudaEventSynchronize(t1));
        CK(cudaEventElapsedTime(&ms, t0, t1));
        ms_total += ms;
        launches++;
        return ms;
    }
    void table(int ntab)
    {
        CK(cudaEventRecord(t0));
        k_edw_table<E><<<blocks_for(job.L, 128), 128>>>(de, dbuf, job.L, job.nw, ntab);
        done_ms();
    }
    void chain(const int16_t *dig, int top)
    {
        CK(cudaMemcpy(ddig, dig, (size_t)(top + 1) * sizeof(int16_t), cudaMemcpyHostToDevice));
        if (GRNS_ONE_LAUNCH(target_ms))
            step = top + 1;
        for (int hi = top; hi >= 0;)
        {
            int lo = hi - step + 1;
            if (lo < 0) lo = 0;
            CK(cudaEventRecord(t0));
            k_edw_chain<E><<<blocks_for(job.L, 128), 128>>>(de, dbuf, ddig, job.L, job.nw, hi, lo, top, job.mixed);
            float ms = done_ms();
            // aim at target_ms per launch; grow at most 2x at a time
            double per = ms / (hi - lo + 1);
            int ns = per > 0 ? (int)(target_ms / per) : step * 2;
            if (ns > 2 * step && !GRNS_ONE_LAUNCH(target_ms)) ns = 2 * step;
            step = ns < 1 ? 1 : ns;
            hi = lo - 1;
        }
    }
    void download(std::vector<uint32_t> &out)
    {
        out.resize(job.words());
        CK(cudaMemcpy(out.data(), dbuf, job.words() * 4, cudaMemcpyDeviceToHost));
    }
};

// correctness: N = p q, B1 small, several chunks
template <class E>
static int run_ecm_check(const E &he, const E &de, Setup &S, mpz_t p, int L, uint64_t b1, int chunkbits)
{
    EdwJob job;
    int bad = 0, nhost = L < 8 ? L : 8;
    job.init(S, L, 6, b1, chunkbits, 2);
    std::vector<uint32_t> gbuf, hbuf = job.buf;
    {
        GpuRunner<E> gr(de, job);
        job.run(gr);
        gr.download(gbuf);
        HostRunner<E> hr(he, job, hbuf.data(), 0, nhost);
        job.run(hr);
        // the whole lane (all values, table included), first nhost lanes
        int nd = 0;
        for (int l = 0; l < nhost; l++)
            for (int idx = 0; idx < job.nval; idx++)
                for (int i = 0; i < job.nw; i++)
                {
                    size_t o = ((size_t)idx * job.nw + i) * L + l;
                    if (gbuf[o] != hbuf[o]) { nd++; idx = job.nval; break; }
                }
        if (nd)
        {
            printf("  FAIL %s: %d of the first %d lanes differ from the host runner\n", S.name, nd, nhost);
            bad++;
        }
        printf("  %d chunks, %d launches, final step %d digits\n", job.nchunks, gr.launches, gr.step);
    }
    // oracle mod N on 4 non-factor lanes (an inversion failure is no verdict)
    int checked = 0, nov = 0;
    for (int l = 0; l < L && checked + nov < 4; l++)
    {
        int r = job.check_oracle(gbuf.data(), l, job.N, NULL);
        if (r == 1) checked++;
        else if (r == 0) { bad++; printf("  FAIL %s: lane %d differs from the oracle mod N\n", S.name, l); checked++; }
        else if (r == -1) nov++;
    }
    // the factor test on every lane
    int nfound = 0, nok = 0, nmis = 0;
    for (int l = 0; l < L; l++)
    {
        int found = 0, r = job.check_factor(gbuf.data(), l, p, &found);
        nfound += found;
        if (r == 1) nok++;
        else if (r == 0) { nmis++; bad++; }
    }
    if (nfound == 0)
    {
        printf("  FAIL %s: no lane found p\n", S.name);
        bad++;
    }
    printf("%-46s %6d lanes B1=%llu: %s  (word-for-word %d lanes, oracle mod N %d ok/%d no verdict, "
        "p found %d, factor test ok %d disagree %d)\n", S.name, L, (unsigned long long)b1,
        bad ? "FAILED" : "ok", nhost, checked, nov, nfound, nok, nmis);
    job.done();
    return bad;
}

// ---------------------------------------------------------------------------
// The widest window whose table fits the device.  The per-curve table is the
// whole memory footprint: EDW_NVAL(1 << (w - 2)) values of nw words for every
// curve in flight, which at w = 7 and 1024 bits is 19 KB a curve and 540 MB
// over a 27648-curve wave.  (gmp-ecm's GPU stage 1 walks the scalar bit by bit
// with no table at all and ships 10.6 MB for the same wave, so this is the one
// place where the wNAF buys fewer multiplies at a large memory cost.)
//
// Measure against what the device actually has free, not a fixed cap: run 4
// sized this at a hardcoded 1.5 GB, and its 2048-bit FP64 case passed its
// correctness check and then died in cudaMalloc on a device with 2.7 GB free.
// Narrowing the window costs a few percent more point operations; w = 4 is the
// floor, and below that the caller's allocation is going to fail regardless.
// ---------------------------------------------------------------------------
static int window_cap(size_t nw, size_t ncurves, int verbose)
{
    size_t fr = 0, tot = 0;
    if (cudaMemGetInfo(&fr, &tot) != cudaSuccess)
        fr = (size_t)1500 << 20;                        // fall back to the old fixed cap
    (void)tot;
    // leave room for the point state, the digit stream and allocator slack
    const size_t keep = fr / 8 + ((size_t)64 << 20);
    const size_t budget = fr > keep ? fr - keep : fr / 2;
    int w = 7;
    while (w > 4 && (size_t)EDW_NVAL(1 << (w - 2)) * nw * ncurves * 4 > budget)
        w--;
    if (w < 7 && verbose >= 0)
        printf("  window reduced to w=%d: a w=7 table for %d curves needs %.0f MB of the %.0f MB free\n",
            w, (int)ncurves, (double)((size_t)EDW_NVAL(32) * nw * ncurves * 4) / (1 << 20),
            (double)fr / (1 << 20));
    return w;
}

// timing: random N of the full size, default chunk size
template <class E>
static void run_ecm_time(const E &de, Setup &S, int L, uint64_t b1)
{
    int wmax = window_cap(S.nw, L, 0);
    EdwJob job;
    job.init(S, L, wmax, b1, 65536, 2);
    {
        GpuRunner<E> gr(de, job);
        job.run(gr);                    // the whole run is timed: table + chain launches
        std::vector<uint32_t> out;
        gr.download(out);
        printf("%-46s %6d lanes B1=%llu w<=%d: %9.1f curves/s  %9.1f us/curve  (%.2f s, %d launches, "
            "%d chunks)\n", S.name, L, (unsigned long long)b1, wmax, L / (gr.ms_total * 1e-3),
            1000.0 * gr.ms_total / L, gr.ms_total * 1e-3, gr.launches, job.nchunks);
    }
    job.done();
}

static int do_ecm(int L, int tL, uint64_t b1)
{
    static const Cfg cfgs[] = { { 0, 32, 1024, 0 }, { 1, 32, 1024, 0 }, { 1, 32, 2048, 0 } };
    gmp_randstate_t rs;
    int bad = 0;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, 31);
    printf("\n== ecm: Edwards stage 1; correctness (%d lanes, B1=2000, 512-bit chunks) ==\n", L);
    for (size_t i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++)
    {
        Setup S;
        mpz_t N, p;
        mpz_inits(N, p, NULL);
        edw_make_pq(N, p, cfgs[i].bits, 25, rs);
        if (!S.init_n(cfgs[i], N))
        {
            printf("no setup for %d bits\n", cfgs[i].bits);
            continue;
        }
        DevTabs t;
        if (S.yao)
            bad += run_ecm_check(S.y_eng(), dev_engine(S.yctx->P, t), S, p, L, 2000, 512);
        else
            bad += run_ecm_check(S.s_eng(), dev_engine(S.sctx->P, t), S, p, L, 2000, 512);
        S.done();
        mpz_clears(N, p, NULL);
    }
    printf("ecm correctness: %s (%d failures)\n", bad ? "FAILED" : "PASSED", bad);

    printf("\n== ecm: timing, %d lanes, B1=%llu, chunk 65536 bits ==\n", tL, (unsigned long long)b1);
    for (size_t i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++)
    {
        Setup S;
        if (!S.init(cfgs[i], rs))
            continue;
        DevTabs t;
        if (S.yao)
            run_ecm_time(dev_engine(S.yctx->P, t), S, tL, b1);
        else
            run_ecm_time(dev_engine(S.sctx->P, t), S, tL, b1);
        S.done();
    }
    gmp_randclear(rs);
    return bad;
}


// ---------------------------------------------------------------------------
// ecmc: Edwards stage 1, warp = 32 curves, register-resident (Phase 4, option C)
// ---------------------------------------------------------------------------

#if GRNS_CONST_TABS
#define CT_FIX(p, f) (p).f = c_rnstab + (size_t)(uintptr_t)(p).f
__device__ __forceinline__ void ct_rebase(grns_s_t &p)
{
    CT_FIX(p, db); CT_FIX(p, dc); CT_FIX(p, f1); CT_FIX(p, cmb); CT_FIX(p, BtoCN);
    CT_FIX(p, CtoB); CT_FIX(p, negMC); CT_FIX(p, subc);
}
__device__ __forceinline__ void ct_rebase(grns_y_t &p)
{
    CT_FIX(p, db); CT_FIX(p, dc); CT_FIX(p, zB); CT_FIX(p, zC); CT_FIX(p, Bt); CT_FIX(p, Ct);
    CT_FIX(p, F1); CT_FIX(p, G1); CT_FIX(p, G2); CT_FIX(p, negMC); CT_FIX(p, Kb);
    CT_FIX(p, Eb); CT_FIX(p, Ec); CT_FIX(p, BrN); CT_FIX(p, Cr);
}
__device__ __forceinline__ void ct_rebase(gmont_par &) {}
#define CT_REBASE(p) ct_rebase(p)
#else
#define CT_REBASE(p) ((void)0)
#endif

#if GRNS_PROF_ON || (defined(GRNS_PROF) && GRNS_PROF)
__device__ unsigned long long g_grns_prof[GP_NSLOT];   // phase timers (grns_edw_ops_c.h)
#endif

// one block = 32 curves x R::T warps; the gather buffer is dynamic shared
// memory (R::shwords() words)
#ifndef GRNS_LB_MINB
#define GRNS_LB_MINB 0              // > 0: __launch_bounds__(R::TPB, GRNS_LB_MINB) on the Edwards kernels
#endif

template <class R>
__global__ void
#if GRNS_LB_MINB
__launch_bounds__(R::TPB, GRNS_LB_MINB)
#endif
k_edwc_table(typename R::Par par, uint32_t *buf, int nval, int ntab)
{
    extern __shared__ uint32_t smem[];
    if (UseCT<R>::v)
        CT_REBASE(par);
    R r(par, smem);
    edw_table_c(r, buf + (size_t)blockIdx.x * R::blk_words(nval), ntab);
}

template <class R>
__global__ void
#if GRNS_LB_MINB
__launch_bounds__(R::TPB, GRNS_LB_MINB)
#endif
k_edwc_chain(typename R::Par par, uint32_t *buf, const int16_t *dig, int nval,
    int hi, int lo, int top, int mixed)
{
    extern __shared__ uint32_t smem[];
#if GRNS_PROF_ON
    if ((threadIdx.x & 31) == 0)
        for (int k = 0; k < GP_NSLOT; k++)
            grns_prof_sm[threadIdx.x >> 5][k] = 0;
    GRNS_PROF_START(gp_t);
#endif
    if (UseCT<R>::v)
        CT_REBASE(par);
    {
        R r(par, smem);
        edw_chain_c(r, buf + (size_t)blockIdx.x * R::blk_words(nval), dig, hi, lo, top, mixed);
    }
#if GRNS_PROF_ON
    GRNS_PROF_MARK(gp_t, GP_TOTAL);
    if ((threadIdx.x & 31) == 0)
        for (int k = 0; k < GP_NSLOT; k++)
            atomicAdd(&g_grns_prof[k], grns_prof_sm[threadIdx.x >> 5][k]);
#endif
}

// dynamic shared memory for the Edwards kernels: R::shwords() words, padded
// under -occ K until at most K chain blocks fit on an SM (an occupancy cap
// for experiments; the padding is never touched).  Sets the kernels' limits.
template <class R>
static size_t chain_smem()
{
    size_t smem = R::shwords() * 4;
    int dev = 0, maxblk = 0;
    CK(cudaGetDevice(&dev));
    CK(cudaDeviceGetAttribute(&maxblk, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
    if (g_occ > 0)
    {
        CK(cudaFuncSetAttribute(k_edwc_chain<R>, cudaFuncAttributeMaxDynamicSharedMemorySize, maxblk));
        for (size_t s = smem; s <= (size_t)maxblk; s += 256)
        {
            int nb = 0;
            CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&nb, k_edwc_chain<R>, R::TPB, s));
            smem = s;
            if (nb <= g_occ)
                break;
        }
    }
    CK(cudaFuncSetAttribute(k_edwc_table<R>, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
    CK(cudaFuncSetAttribute(k_edwc_chain<R>, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
    return smem;
}

// GMONT_NOINLINE: the out-of-line product reads its parameters from c_gmpar (global)
inline void par_upload(const gmont_par &p)
{
#if GMONT_NOINLINE
    CK(cudaMemcpyToSymbol(c_gmpar, &p, sizeof p));
#else
    (void)p;
#endif
}
template <class P>
inline void par_upload(const P &) {}

// runner for EdwJob::run, option C: state packed block-major (EdwJob::pack_c)
template <class R>
struct GpuCRunner
{
    typename R::Par par;
    EdwJob &job;
    uint32_t *dbuf;
    int16_t *ddig;
    size_t smem;
    int step, launches;
    double ms_total, ms_table, target_ms;
    cudaEvent_t t0, t1;

    GpuCRunner(const typename R::Par &p, EdwJob &j) : par(p), job(j), step(16), launches(0),
        ms_total(0), ms_table(0), target_ms(launch_target_ms(200))
    {
        std::vector<uint32_t> c;
        job.pack_r<R>(c, job.buf.data());
        dbuf = dalloc(c.size());
        CK(cudaMemcpy(dbuf, c.data(), c.size() * 4, cudaMemcpyHostToDevice));
        CK(cudaMalloc(&ddig, job.digcap() * sizeof(int16_t)));
        CK(cudaEventCreate(&t0)); CK(cudaEventCreate(&t1));
        smem = chain_smem<R>();
        par_upload(par);
    }
    ~GpuCRunner()
    {
        cudaFree(dbuf); cudaFree(ddig);
        cudaEventDestroy(t0); cudaEventDestroy(t1);
    }
    float done_ms()
    {
        float ms;
        CK(cudaGetLastError());
        CK(cudaEventRecord(t1));
        CK(cudaEventSynchronize(t1));
        CK(cudaEventElapsedTime(&ms, t0, t1));
        ms_total += ms;
        launches++;
        return ms;
    }
    void table(int ntab)
    {
        CK(cudaEventRecord(t0));
        k_edwc_table<R><<<job.L / R::CPB, R::TPB, smem>>>(par, dbuf, job.nval, ntab);
        ms_table += done_ms();
    }
    void chain(const int16_t *dig, int top)
    {
        CK(cudaMemcpy(ddig, dig, (size_t)(top + 1) * sizeof(int16_t), cudaMemcpyHostToDevice));
        if (GRNS_ONE_LAUNCH(target_ms))
            step = top + 1;
        for (int hi = top; hi >= 0;)
        {
            int lo = hi - step + 1;
            if (lo < 0) lo = 0;
            CK(cudaEventRecord(t0));
            k_edwc_chain<R><<<job.L / R::CPB, R::TPB, smem>>>(par, dbuf, ddig, job.nval, hi, lo, top, job.mixed);
            float ms = done_ms();
            double per = ms / (hi - lo + 1);
            int ns = per > 0 ? (int)(target_ms / per) : step * 2;
            if (ns > 2 * step && !GRNS_ONE_LAUNCH(target_ms)) ns = 2 * step;
            step = ns < 1 ? 1 : ns;
            hi = lo - 1;
        }
    }
    // the state in option A's layout (EDW_TMP values are zero)
    void download(std::vector<uint32_t> &a)
    {
        std::vector<uint32_t> c(job.words_r<R>());
        CK(cudaMemcpy(c.data(), dbuf, c.size() * 4, cudaMemcpyDeviceToHost));
        a.assign(job.words(), 0);
        job.unpack_r<R>(a.data(), c.data());
    }
};

inline grns_s_t dpar_of(Setup &S, DevTabs &t, const grns_s_t *) { return dev_engine(S.sctx->P, t).P; }
inline grns_y_t dpar_of(Setup &S, DevTabs &t, const grns_y_t *) { return dev_engine(S.yctx->P, t).P; }
inline const grns_s_t &hpar_of(Setup &S, const grns_s_t *) { return S.sctx->P; }
inline const grns_y_t &hpar_of(Setup &S, const grns_y_t *) { return S.yctx->P; }
inline gmont_par dpar_of(Setup &S, DevTabs &, const gmont_par *) { return S.mctx->P; }
inline const gmont_par &hpar_of(Setup &S, const gmont_par *) { return S.mctx->P; }

template <class R>
static void print_kernel_info(const char *name, int nthreads)
{
    cudaFuncAttributes fa, ft;
    int nb = 0;
    CK(cudaFuncGetAttributes(&fa, k_edwc_chain<R>));
    CK(cudaFuncGetAttributes(&ft, k_edwc_table<R>));
    const size_t smem = chain_smem<R>();
    CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&nb, k_edwc_chain<R>, nthreads, smem));
    printf("  %s T=%d (%d threads/block): chain %d regs, %d B stack, %d B static + %d B dynamic smem; "
        "table %d regs, %d B stack; %d blocks/SM; %s tables\n", name, (int)R::T, nthreads, fa.numRegs,
        (int)fa.localSizeBytes, (int)fa.sharedSizeBytes, (int)smem, ft.numRegs,
        (int)ft.localSizeBytes, nb, UseCT<R>::v ? "constant" : "global");
}

// correctness (mode 0): N = p q, B1 small, several chunks.  Timing (mode 1):
// random N of the full size, default chunk size.  Returns the failure count;
// *ran = 0 if R does not match the configuration.
template <class R>
static int ecmc_one(Setup &S, int mode, mpz_t p, int L, uint64_t b1, int *ran)
{
    typedef typename R::Par Par;
    const Par &hp = hpar_of(S, (const Par *)0);
    if (!R::match(hp))
        return 0;
    *ran = 1;
    DevTabs t;
    t.cmode = UseCT<R>::v;
    Par dp = dpar_of(S, t, (const Par *)0);
    t.commit();
    typename R::Eng he;
    he.P = hp;
    int bad = 0;
    if (mode == 0)
    {
        EdwJob job;
        int nhost = L < 8 ? L : 8;
        job.init(S, L, 6, b1, 512, 2);
        std::vector<uint32_t> gbuf, hbuf = job.buf;
        {
            GpuCRunner<R> gr(dp, job);
            job.run(gr);
            gr.download(gbuf);
            HostRunner<typename R::Eng> hr(he, job, hbuf.data(), 0, nhost);
            job.run(hr);
            int nd = 0;
            for (int l = 0; l < nhost; l++)
                for (int idx = 0; idx < job.nval; idx++)
                {
                    if (!EdwJob::c_kept(idx))
                        continue;
                    if (!job.same_value(gbuf.data(), hbuf.data(), idx, l)) { nd++; break; }
                }
            if (nd)
            {
                printf("  FAIL %s T=%d: %d of the first %d lanes differ from the option-A host runner\n",
                    S.name, (int)R::T, nd, nhost);
                bad++;
            }
            printf("  %d chunks, %d launches, final step %d digits\n", job.nchunks, gr.launches, gr.step);
        }
        int checked = 0, nov = 0;
        for (int l = 0; l < L && checked + nov < 4; l++)
        {
            int r = job.check_oracle(gbuf.data(), l, job.N, NULL);
            if (r == 1) checked++;
            else if (r == 0) { bad++; printf("  FAIL %s: lane %d differs from the oracle mod N\n", S.name, l); checked++; }
            else if (r == -1) nov++;
        }
        int nfound = 0, nok = 0, nmis = 0;
        for (int l = 0; l < L; l++)
        {
            int found = 0, r = job.check_factor(gbuf.data(), l, p, &found);
            nfound += found;
            if (r == 1) nok++;
            else if (r == 0) { nmis++; bad++; }
        }
        if (nfound == 0)
        {
            printf("  FAIL %s T=%d: no lane found p\n", S.name, (int)R::T);
            bad++;
        }
        printf("%-46s T=%-2d %6d lanes B1=%llu: %s  (%s %d lanes, oracle mod N %d ok/%d no "
            "verdict, p found %d, factor test ok %d disagree %d)\n", S.name, (int)R::T, L,
            (unsigned long long)b1, bad ? "FAILED" : "ok",
#if GMONT_LAZY6
            "mod N",
#else
            "word-for-word",
#endif
            nhost, checked, nov, nfound, nok, nmis);
        job.done();
    }
    else
    {
        int wmax = window_cap(S.nw, L, 0);
        EdwJob job;
        job.init(S, L, wmax, b1, 65536, 2);
        {
            GpuCRunner<R> gr(dp, job);
            job.run(gr);
            printf("%-46s T=%-2d %6d lanes B1=%llu w<=%d: %9.1f curves/s  %9.1f us/curve  (%.2f s, "
                "%d launches, %d chunks)\n", S.name, (int)R::T, L, (unsigned long long)b1, wmax,
                L / (gr.ms_total * 1e-3), 1000.0 * gr.ms_total / L, gr.ms_total * 1e-3, gr.launches,
                job.nchunks);
        }
        print_kernel_info<R>("   ", R::TPB);
        job.done();
    }
    return bad;
}

// GRNS_YAO_CONFIGS (the per-256-bit-band option-C config list) is defined in
// grns_edw_drv.h, so grns_gpu.cu and grns_edwc_test share one source of truth.

static int ecmc_cfg(Setup &S, int mode, mpz_t p, int L, uint64_t b1)
{
    int bad = 0, ran = 0;
    if (S.mont)
    {
#define X(l, t, f) bad += ecmc_one<CMont<l, t, f> >(S, mode, p, L, b1, &ran);
        GMONT_CONFIGS(X)
#undef X
#define XD(n) bad += ecmc_one<CDpf<n> >(S, mode, p, L, b1, &ran);
        GDPF_CONFIGS(XD)
#undef XD
    }
    else if (!S.yao)
    {
#if !defined(GRNS_BANDSEL) && !(defined(GRNS_NO_RNS) && GRNS_NO_RNS)
        bad += ecmc_one<CSmall<33, 3> >(S, mode, p, L, b1, &ran);
        bad += ecmc_one<CSmall<33, 11> >(S, mode, p, L, b1, &ran);
#endif
    }
    else
    {
#define X(...) bad += ecmc_one<CYao<__VA_ARGS__> >(S, mode, p, L, b1, &ran);
        GRNS_YAO_CONFIGS(X)
#undef X
    }
    if (!ran)
        printf("%s: no option-C instantiation for this configuration\n", S.name);
    return bad;
}

static int do_ecmc(int L, int tL, uint64_t b1)
{
    static const Cfg cfgs[] = {
        { 0, 32,  126, 0, 1 }, { 0, 32,  254, 0, 1 }, // CIOS, one per 128-bit step (fs = 0)
        { 0, 32,  382, 0, 1 }, { 0, 32,  510, 0, 1 },
        { 0, 32,  638, 0, 1 }, { 0, 32,  766, 0, 1 },
        { 0, 32,  894, 0, 1 }, { 0, 32, 1022, 0, 1 },
        { 0, 32,  512, 0, 1 }, { 0, 32, 1024, 0, 1 }, // CIOS full size (fs = 1)
        { 0, 32, 1024, 0 },                     // small regime, 1024-bit
        { 1, 32,  256, 0 }, { 1, 32,  512, 0 }, // Yao, one per 128/256-bit band
        { 1, 32,  640, 0 }, { 1, 32,  768, 0 },
        { 1, 32,  896, 0 }, { 1, 32, 1024, 0 },
        { 1, 32, 1280, 0 }, { 1, 32, 1536, 0 },
        { 1, 32, 1792, 0 }, { 1, 32, 2048, 0 },
    };
    gmp_randstate_t rs;
    int bad = 0;
    tL = (tL + 511) / 512 * 512;           // whole blocks for every engine (CIOS: up to 128 curves/block)
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, 31);
    printf("\n== ecmc: Edwards stage 1, warp = 32 curves; correctness (%d lanes, B1=2000, 512-bit chunks) ==\n", L);
    for (size_t i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++)
    {
        Setup S;
        mpz_t N, p;
        if (cfgs[i].mont && g_force_rns)
            continue;
        mpz_inits(N, p, NULL);
        edw_make_pq(N, p, cfgs[i].bits, 25, rs);
        if (!S.init_n(cfgs[i], N))
        {
            printf("no setup for %d bits\n", cfgs[i].bits);
            continue;
        }
        bad += ecmc_cfg(S, 0, p, L, 2000);
        S.done();
        mpz_clears(N, p, NULL);
    }
    printf("ecmc correctness: %s (%d failures)\n", bad ? "FAILED" : "PASSED", bad);

    printf("\n== ecmc: timing, %d lanes, B1=%llu, chunk 65536 bits ==\n", tL, (unsigned long long)b1);
    printf("(option A, A100, 6912 lanes, B1=3000: small 1024 546.8, Yao 1024 1483.7, Yao 2048 3146.8 us/curve)\n");
    for (size_t i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++)
    {
        Setup S;
        mpz_t p;
        if (cfgs[i].mont && g_force_rns)
            continue;
        mpz_init(p);
        if (!S.init(cfgs[i], rs))
            continue;
        bad += ecmc_cfg(S, 1, p, tL, b1);
        S.done();
        mpz_clear(p);
    }
    gmp_randclear(rs);
    return bad;
}

// ---------------------------------------------------------------------------
// run: Edwards ECM stage 1 (option C) on a given modulus N, reporting any
// stage-1 factor and writing a GMP-ECM resume line per surviving curve for an
// FFT stage 2 (GMP-ECM -resume, or avxecm's Edwards save format -- identical).
// ---------------------------------------------------------------------------

struct DrvOpts
{
    uint64_t b1, m0;        // B1, first curve parameter (GKL family index)
    int waves = 1;           // prof only, overridden by an explicit curve count
    int ncurves;
    const char *out;        // resume-line file (NULL: none)
    int verbose;
};

// one option-C instantiation; *ran set if R matches the setup.  Runs the
// curves, reports stage-1 factors, saves the rest.  Returns the factor count.
template <class R>
static int drv_one(Setup &S, DrvOpts &o, int *ran, int *saved)
{
    typedef typename R::Par Par;
    const Par &hp = hpar_of(S, (const Par *)0);
    if (!R::match(hp))
        return 0;
    *ran = 1;

    // one wave = SMs x (resident blocks/SM) x 32 curves fills every SM; below a
    // wave most SMs idle, above it us/curve is flat, so run whole waves
    size_t smem = chain_smem<R>();
    int bpsm = 0;
    CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&bpsm, k_edwc_chain<R>, R::TPB, smem));
    if (bpsm < 1) bpsm = 1;
    int wave = g_sms * bpsm * R::CPB, L;
    if (o.ncurves <= 0)
    {
        L = wave;
        if (o.verbose >= 0)
            printf("  %s T=%d: %d SMs x %d block(s)/SM x %d = %d curves/wave; running 1 wave\n",
                S.name, (int)R::T, g_sms, bpsm, (int)R::CPB, wave);
    }
    else
    {
        L = (o.ncurves + wave - 1) / wave * wave;
        if (o.verbose >= 0 && L != o.ncurves)
            printf("  %s T=%d: rounded %d up to %d curves (%d wave(s) x %d/wave = %d SMs x %d blk/SM x %d)\n",
                S.name, (int)R::T, o.ncurves, L, L / wave, wave, g_sms, bpsm, (int)R::CPB);
        else if (o.verbose >= 0)
            printf("  %s T=%d: %d curves (%d wave(s) of %d)\n", S.name, (int)R::T, L, L / wave, wave);
    }

    int wmax = window_cap(S.nw, L, o.verbose);

    DevTabs t;
    t.cmode = UseCT<R>::v;
    Par dp = dpar_of(S, t, (const Par *)0);
    t.commit();
    EdwJob job;
    job.init(S, L, wmax, o.b1, 65536, o.m0);
    std::vector<uint32_t> buf;
    {
        GpuCRunner<R> gr(dp, job);
        job.run(gr);
        gr.download(buf);
        if (o.verbose >= 0)
            printf("  %s T=%d: %d curves B1=%llu, %d chunks, %d launches, %.2f s (%.1f us/curve)\n",
                S.name, (int)R::T, L, (unsigned long long)o.b1, job.nchunks, gr.launches,
                gr.ms_total * 1e-3, 1000.0 * gr.ms_total / L);
    }

    FILE *f = o.out ? fopen(o.out, "w") : NULL;
    if (o.out && !f)
        printf("  warning: cannot open %s for writing\n", o.out);

    int nfac = 0, nsaved = 0;
    mpz_t g;
    mpz_init(g);
    for (int l = 0; l < L; l++)
    {
        // a factor found before the GPU chain (curve build, or a failed table
        // inversion in mixed mode): report it and skip the lane's gcd / save
        if (job.lane_setup_factor(g, l))
        {
            if (mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, job.N) < 0)
            {
                nfac++;
                if (o.verbose >= 0)
                    gmp_printf("  stage-1 factor %Zd  (curve sigma=%llu, setup)\n", g,
                        (unsigned long long)job.m[l]);
            }
            continue;
        }
        job.lane_factor(g, buf.data(), l);
        if (mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, job.N) < 0)
        {
            nfac++;
            if (o.verbose >= 0)
                gmp_printf("  stage-1 factor %Zd  (curve sigma=%llu)\n", g,
                    (unsigned long long)job.m[l]);
        }
        else if (f)
        {
            job.save_line(f, buf.data(), l);
            nsaved++;
        }
    }
    mpz_clear(g);
    if (f)
        fclose(f);
    *saved += nsaved;
    if (o.verbose >= 0)
        printf("  %d stage-1 factor(s), %d curve(s) saved%s%s\n", nfac, nsaved,
            o.out ? " to " : "", o.out ? o.out : "");
    job.done();
    return nfac;
}

// ---------------------------------------------------------------------------
// prof: a short, deterministic option-C run for profiling.  One band, a
// random N of that size (fixed seed), one wave of curves (or -c), real curves,
// B1 default 50000 (so mixed additions are on, as in production runs).  Prints
// table / chain time, kernel resources and, in a -DGRNS_PROF=1 build, the
// phase-timer breakdown and the achieved MAC rate.  Point ncu at one
// k_edwc_chain launch after the first few (the launch length ramps up).
// ---------------------------------------------------------------------------

template<class R, class P>
static void print_rows(const P &) {}
template<class R>
static void print_rows(const gmont_par &)
{
    printf("arithmetic: effective rows/trip=%d rolled=%d interleave_limit=%d\n",
        (int)R::KR, (int)R::LOOP, !strcmp(R::kind(), "dpf") ? 1 : GMONT_INTERLEAVE);
}

static const int g_bandtab[] = { 256, 512, 640, 768, 896, 1024, 1280, 1536, 1792, 2048 };

template <class R>
static int prof_one(Setup &S, const DrvOpts &o, int *ran)
{
    typedef typename R::Par Par;
    const Par &hp = hpar_of(S, (const Par *)0);
    if (!R::match(hp))
        return 0;
    *ran = 1;

    size_t smem = chain_smem<R>();
    int bpsm = 0;
    CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&bpsm, k_edwc_chain<R>, R::TPB, smem));
    if (bpsm < 1) bpsm = 1;
    const int wave = g_sms * bpsm * R::CPB;
    const int L = o.ncurves > 0 ? (o.ncurves + R::CPB - 1) / R::CPB * R::CPB : wave * o.waves;
    int wmax = window_cap(S.nw, L, o.verbose);

    DevTabs t;
    t.cmode = UseCT<R>::v;
    Par dp = dpar_of(S, t, (const Par *)0);
    t.commit();
    EdwJob job;
    job.init(S, L, wmax, o.b1, 65536, o.m0);
#if defined(GRNS_PROF) && GRNS_PROF
    {
        unsigned long long z[GP_NSLOT] = { 0 };
        CK(cudaMemcpyToSymbol(g_grns_prof, z, sizeof z));
    }
#endif
    double chain_ms, table_ms;
    int launches;
    {
        GpuCRunner<R> gr(dp, job);
        job.run(gr);
        chain_ms = gr.ms_total - gr.ms_table;
        table_ms = gr.ms_table;
        launches = gr.launches;
    }
    print_rows<R>(hp);
    printf("prof %s T=%d: %d curves (wave %d = %d SMs x %d blk/SM x %d), B1=%llu, w<=%d, mixed=%d\n",
        S.name, (int)R::T, L, wave, g_sms, bpsm, (int)R::CPB, (unsigned long long)o.b1, wmax, job.mixed);
    printf("  time: chain %.1f ms, table %.1f ms, %d launches; %.2f us/curve total, %.2f us/curve chain\n",
        chain_ms, table_ms, launches, 1000.0 * (chain_ms + table_ms) / L, 1000.0 * chain_ms / L);
    print_kernel_info<R>("   ", R::TPB);

    // MACs per product per curve (RNS: folds and add/sub not counted; CIOS: 2 L^2 + L)
    const double macs = R::macs(hp);
    printf("  Reference MACs/product/curve (no folds) %.0f\n", macs);
#if defined(GRNS_PROF) && GRNS_PROF
    {
        unsigned long long g[GP_NSLOT];
        CK(cudaMemcpyFromSymbol(g, g_grns_prof, sizeof g));
        const double nblk = L / (double)R::CPB;
        const double prods = g[GP_PRODS] / ((double)R::T * nblk);     // per curve
        const double rounds = g[GP_ROUNDS] / ((double)R::T * nblk);
        const double clk = g_clock_ghz * 1e9;
        const double tot = (double)g[GP_TOTAL];
        double inmul = 0;
        for (int k = GP_P1; k <= GP_P3; k++)
            inmul += (double)g[k];
        printf("  products/curve %.0f in %.0f rounds (%.2f/round); %.3g mulmod/s; "
            "%.2f MAC/clk/SM at the %.3f GHz rated clock\n", prods, rounds, prods / rounds,
            prods * L / (chain_ms * 1e-3), prods * L * macs / (chain_ms * 1e-3 * clk * g_sms), g_clock_ghz);
        static const char *nmr[] = { "P1 chmul+F1", "S1 barrier", "P2 ext1+G", "S2 barrier", "P3 ext2+alpha" };
        static const char *nmm[] = { "CIOS mul", "-", "-", "-", "-" };
        const char *const *nm = R::MONT ? nmm : nmr;
        printf("  phase share of chain-kernel warp time (warp-cycles per round in brackets):\n");
        for (int k = GP_P1; k <= GP_P3; k++)
            printf("    %-14s %5.1f%%  (%8.0f)\n", nm[k], 100.0 * g[k] / tot, g[k] / (double)g[GP_ROUNDS]);
        printf("    %-14s %5.1f%%  (outside mul: add/sub, table loads, digit loop, I/O)\n", "other",
            100.0 * (tot - inmul) / tot);
        // with all blocks resident at once (one wave) the mean warp lifetime is the
        // wall time in SM clocks, so the ratio estimates actual clock / rated clock
        printf("  mean warp cycles %.4g vs event time x rated clock %.4g (ratio %.3f ~ actual/rated clock)\n",
            tot / ((double)R::T * nblk), chain_ms * 1e-3 * clk, tot / ((double)R::T * nblk) / (chain_ms * 1e-3 * clk));
    }
#else
    printf("  (phase timers: rebuild with -DGRNS_PROF=1, i.e. make gpu_prof)\n");
#endif
    job.done();
    return 0;
}

static int do_prof(int argc, char **argv)
{
    DrvOpts o;
    int bits = 0, check = 0;
    o.b1 = 50000; o.m0 = 2; o.ncurves = 0; o.out = NULL; o.verbose = 0;
    for (int i = 2; i < argc; i++)
    {
        if (!strcmp(argv[i], "-check")) check = 1;
        else if (!strcmp(argv[i], "-waves") && i + 1 < argc) o.waves = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-b1") && i + 1 < argc) o.b1 = (uint64_t)atoll(argv[++i]);
        else if (!strcmp(argv[i], "-c") && i + 1 < argc) o.ncurves = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-m0") && i + 1 < argc) o.m0 = (uint64_t)atoll(argv[++i]);
        else if (argv[i][0] != '-') bits = atoi(argv[i]);
    }
    Cfg c;
    c.wb = 32; c.yao = 1; c.n = 0; c.bits = 0; c.mont = 0;
    if (bits <= 0 || !cios_cfg(bits, c))
        for (size_t i = 0; i < sizeof(g_bandtab) / sizeof(g_bandtab[0]); i++)
            if (bits > 0 && bits <= g_bandtab[i]) { c.bits = g_bandtab[i]; break; }
    if (!c.bits || o.waves < 1 || o.waves > 8)
    {
        printf("usage: grns_gpu prof <bits <= 2048> [-check] [-b1 B1 (50000)] [-waves 1..8] [-c curves] [-m0 sigma0] [-rns] [-dpf] [-occ K]\n"
            "  CIOS (exact size) where a configuration is compiled (<= 2048 bits), else the RNS band;\n"
            "  -rns: RNS even where CIOS exists\n"
            "  -check: first the ecmc correctness run for the size (GPU vs host, modulo N for lazy6)\n");
        return 2;
    }
    gmp_randstate_t rs;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, 12345);
    int bad = 0;
    if (check)
    {
        // as ecmc's correctness pass: N = p q (25-bit p), 1024 lanes, B1 = 2000
        Setup C;
        mpz_t N, p;
        mpz_inits(N, p, NULL);
        edw_make_pq(N, p, c.bits, 25, rs);
        int cran = 0;
        if (C.init_n(c, N))
        {
            if (c.mont)
            {
#define X(l, t, f) bad += ecmc_one<CMont<l, t, f> >(C, 0, p, 1024, 2000, &cran);
                GMONT_CONFIGS(X)
#undef X
#define XD(n) bad += ecmc_one<CDpf<n> >(C, 0, p, 1024, 2000, &cran);
                GDPF_CONFIGS(XD)
#undef XD
            }
            else
            {
#define X(...) bad += ecmc_one<CYao<__VA_ARGS__> >(C, 0, p, 1024, 2000, &cran);
                GRNS_YAO_CONFIGS(X)
#undef X
            }
            C.done();
        }
        if (!cran)
            bad++;
        printf("prof check %d bits: %s\n", c.bits, bad ? "FAILED" : "PASSED");
        mpz_clears(N, p, NULL);
    }
    // Make the timed modulus identical with and without -check.
    gmp_randseed_ui(rs, 12345);
    Setup S;
    int ran = 0;
    if (!S.init(c, rs))
        printf("prof: no setup for %d bits\n", c.bits);
    else
    {
        if (c.mont)
        {
#define X(l, t, f) prof_one<CMont<l, t, f> >(S, o, &ran);
            GMONT_CONFIGS(X)
#undef X
#define XD(n) prof_one<CDpf<n> >(S, o, &ran);
            GDPF_CONFIGS(XD)
#undef XD
        }
        else
        {
#define X(...) prof_one<CYao<__VA_ARGS__> >(S, o, &ran);
            GRNS_YAO_CONFIGS(X)
#undef X
        }
        if (!ran)
            printf("prof: no option-C instantiation matched %s\n", S.name);
        S.done();
    }
    gmp_randclear(rs);
    return (ran && !bad) ? 0 : 1;
}

// pick the option-C config from the size of N and dispatch
static int do_run(const char *nstr, DrvOpts &o)
{
    mpz_t N;
    mpz_init(N);
    if (mpz_set_str(N, nstr, 0) != 0 || mpz_cmp_ui(N, 3) < 0 || mpz_even_p(N))
    {
        printf("run: N must be an odd integer > 2 (got '%s')\n", nstr);
        mpz_clear(N);
        return 2;
    }
    int bits = (int)mpz_sizeinbase(N, 2);
    // round the modulus size up to a 256-bit band and let the cost model pick n
    // (c.n = 0); the basis that produces is matched by exactly one CYao below
    static const int bandtab[] = { 256, 512, 640, 768, 896, 1024, 1280, 1536, 1792, 2048 };
    Cfg c;
    c.wb = 32; c.yao = 1; c.n = 0; c.bits = 0; c.mont = 0;
    if (!cios_cfg(bits, c))         // CIOS for N up to 2048 bits (as compiled), else RNS
        for (size_t i = 0; i < sizeof(bandtab) / sizeof(bandtab[0]); i++)
            if (bits <= bandtab[i]) { c.bits = bandtab[i]; break; }
    if (!c.bits)
    {
        printf("run: N is %d bits; option-C kernels are built for <= 2048 bits "
            "(add a band to GRNS_YAO_CONFIGS and bandtab)\n", bits);
        mpz_clear(N);
        return 2;
    }

    Setup S;
    if (!S.init_n(c, N))
    {
        printf("run: N shares a factor with the RNS moduli (it has a small prime "
            "factor); remove small factors first\n");
        mpz_clear(N);
        return 2;
    }
    if (o.verbose >= 0)
        gmp_printf("run: N = %Zd\n     %d bits, %s, %d curve(s) from sigma %llu\n", N, bits, S.name,
            o.ncurves, (unsigned long long)o.m0);

    int ran = 0, saved = 0, nfac = 0;
    if (c.mont)
    {
#define X(l, t, f) nfac += drv_one<CMont<l, t, f> >(S, o, &ran, &saved);
        GMONT_CONFIGS(X)
#undef X
#define XD(n) nfac += drv_one<CDpf<n> >(S, o, &ran, &saved);
        GDPF_CONFIGS(XD)
#undef XD
    }
    else
    {
#define X(...) nfac += drv_one<CYao<__VA_ARGS__> >(S, o, &ran, &saved);
        GRNS_YAO_CONFIGS(X)
#undef X
    }
    if (!ran)
        printf("run: no option-C instantiation matched the %d-bit setup\n", bits);
    else if (o.verbose >= 0 && nfac == 0)
        printf("run: no stage-1 factor; %d curve(s) ready for stage 2\n", saved);

    S.done();
    mpz_clear(N);
    return 0;
}

// ---------------------------------------------------------------------------

int main(int argc, char **argv)
{
    int dev = 0, ndev = 0, clk_khz = 0, bad = 0, L, ebits = 1024;
    cudaDeviceProp prop;

    // -d N (anywhere): use CUDA device N; removed from argv before the mode
    // arguments are read
    {
        int j = 1;
        for (int i = 1; i < argc; i++)
        {
            if (!strcmp(argv[i], "-d") && i + 1 < argc)
                dev = atoi(argv[++i]);
            else if (!strncmp(argv[i], "-d", 2) && argv[i][2] >= '0' && argv[i][2] <= '9')
                dev = atoi(argv[i] + 2);
            else if (!strcmp(argv[i], "-rns"))
                g_force_rns = 1;
            else if (!strcmp(argv[i], "-dpf"))
                g_dpf = 1;
            else if (!strcmp(argv[i], "-occ") && i + 1 < argc)
                g_occ = atoi(argv[++i]);
            else
                argv[j++] = argv[i];
        }
        argc = j;
    }
    const char *mode = argc > 1 ? argv[1] : "all";
    CK(cudaGetDeviceCount(&ndev));
    if (dev < 0 || dev >= ndev)
    {
        fprintf(stderr, "device %d not available (%d CUDA devices)\n", dev, ndev);
        return 1;
    }
    CK(cudaSetDevice(dev));
    CK(cudaGetDeviceProperties(&prop, dev));
    CK(cudaDeviceGetAttribute(&clk_khz, cudaDevAttrClockRate, dev));
    g_sms = prop.multiProcessorCount;
    g_clock_ghz = clk_khz / 1e6;
    {
        size_t fr = 0, tot = 0;
        CK(cudaMemGetInfo(&fr, &tot));
        printf("device %d of %d: %s, cc %d.%d, %d SMs, %.3f GHz, %.1f GB (%.1f GB free)\n", dev,
            ndev, prop.name, prop.major, prop.minor, g_sms, g_clock_ghz, prop.totalGlobalMem / 1e9,
            fr / 1e9);
    }
    printf("limits: GRNS_S_MAXK %d, GRNS_Y_MAXN %d, GRNS_Y_MAXS %d, GRNS_Y_MAXC %d\n",
        GRNS_S_MAXK, GRNS_Y_MAXN, GRNS_Y_MAXS, GRNS_Y_MAXC);
    printf("CIOS: %d warps/block, ptx rows %d, sqr %d, dual %d, noinline %d; configs (L,TPI,fs):",
        GMONT_WPB, GMONT_V_PTX, GMONT_V_SQR, GMONT_V_DUAL, GMONT_NOINLINE);
#define X(l, t, f) printf(" (%d,%d,%d)", l, t, f);
    GMONT_CONFIGS(X)
#undef X
    printf("; FP64 configs (n):");
#define X(n) printf(" %d", n);
    GDPF_CONFIGS(X)
#undef X
    if (g_dpf)
        printf("; -dpf: FP64 engine");
    printf("%s", g_force_rns ? "; -rns: RNS forced" : "");
    if (g_occ > 0)
        printf("; -occ %d: at most %d chain blocks/SM", g_occ, g_occ);
    printf("\n");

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
    if (!strcmp(mode, "ecm") || !strcmp(mode, "all"))
    {
        bool one = strcmp(mode, "all") != 0;
        int tL = (one && argc > 2) ? atoi(argv[2]) : g_sms * 64;
        uint64_t b1 = (one && argc > 3) ? (uint64_t)atoll(argv[3]) : 3000;
        bad += do_ecm(1024, tL, b1);
    }
    if (!strcmp(mode, "ecmc") || !strcmp(mode, "all"))
    {
        bool one = strcmp(mode, "all") != 0;
        int tL = (one && argc > 2) ? atoi(argv[2]) : g_sms * 64;
        uint64_t b1 = (one && argc > 3) ? (uint64_t)atoll(argv[3]) : 3000;
        bad += do_ecmc(1024, tL, b1);
    }
    if (!strcmp(mode, "prof"))
        bad += do_prof(argc, argv);
    if (!strcmp(mode, "run"))
    {
        DrvOpts o;
        const char *nstr = NULL;
        o.b1 = 1000000; o.m0 = 2; o.ncurves = 0; o.out = "gpu_save_b1.txt"; o.verbose = 0;
        for (int i = 2; i < argc; i++)
        {
            if (!strcmp(argv[i], "-b1") && i + 1 < argc) o.b1 = (uint64_t)atoll(argv[++i]);
            else if (!strcmp(argv[i], "-c") && i + 1 < argc) o.ncurves = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-o") && i + 1 < argc) o.out = argv[++i];
            else if (!strcmp(argv[i], "-m0") && i + 1 < argc) o.m0 = (uint64_t)atoll(argv[++i]);
            else if (!strcmp(argv[i], "-q")) o.verbose = -1;
            else if (argv[i][0] != '-') nstr = argv[i];
        }
        if (nstr == NULL)
        {
            printf("usage: grns_gpu run <N> [-b1 B1] [-c curves] [-o file] [-m0 sigma0] [-q] [-d dev] [-rns] [-dpf] [-occ K]\n"
                "  CIOS Montgomery for N up to 1024 bits, RNS above (-rns: RNS for every size)\n"
                "  N <= 2048-bit odd modulus; writes a GMP-ECM resume line per surviving curve\n"
                "  -c default/rounds to a full wave (SMs x blocks/SM x 32) for peak efficiency\n");
            return 2;
        }
        bad += do_run(nstr, o);
    }
    return bad != 0;
}
