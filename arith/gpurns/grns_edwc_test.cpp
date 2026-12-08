/*
 * Host test of the option-C point operations (grns_edw_ops_c.h): the same
 * source the CUDA kernels run, with the host walking all T*32 slots of a
 * block (so the t-warp partitioning is exercised, not just t = 1).  For each
 * configuration and each warp count, the whole state (R, 2R, cached 2R, the
 * table) of every lane must be bit-identical to the option-A HostRunner
 * (the EDW_TMP temporaries are not kept by option C), and the usual oracle /
 * planted-factor checks must pass on the unpacked option-C state.
 *   make grns_edwc_test && ./grns_edwc_test [seed]
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "grns_edw_drv.h"
#include "grns_edw_ops_c.h"

template <class R>
struct HostCRunner
{
    EdwJob &job;
    const typename R::Par &par;
    std::vector<uint32_t> cbuf, sh;
    size_t stride;
    HostCRunner(EdwJob &j, const typename R::Par &p) : job(j), par(p)
    {
        job.pack_c(cbuf, job.buf.data(), R::T);
        sh.assign(R::shwords(), 0);
        stride = (size_t)job.nval * R::T * R::NW * 32;
    }
    void table(int ntab)
    {
        R r(par, sh.data());
        for (int b = 0; b < job.L / 32; b++)
            edw_table_c(r, cbuf.data() + b * stride, ntab);
    }
    void chain(const int16_t *dig, int top)
    {
        R r(par, sh.data());
        for (int b = 0; b < job.L / 32; b++)
            edw_chain_c(r, cbuf.data() + b * stride, dig, top, 0, top, job.mixed);
    }
};

// option C with R on the job's lanes vs the option-A state abuf
template <class R>
static int run_c(EdwJob &job, Setup &, const typename R::Par &par, const std::vector<uint32_t> &abuf,
    mpz_t p)
{
    if (!R::match(par))
    {
        printf("  %-5s T=%2d: configuration does not match the instantiation\n", R::kind(), (int)R::T);
        return 1;
    }
    int bad = 0, nd = 0;
    HostCRunner<R> cr(job, par);
    job.run(cr);
    std::vector<uint32_t> cbuf(job.words());
    job.unpack_c(cbuf.data(), cr.cbuf.data(), R::T);
    for (int l = 0; l < job.L; l++)
    {
        for (int idx = 0; idx < job.nval; idx++)
        {
            if (!EdwJob::c_kept(idx))
                continue;
            int diff = 0;
            for (int i = 0; i < job.nw; i++)
            {
                size_t o = ((size_t)idx * job.nw + i) * job.L + l;
                if (cbuf[o] != abuf[o])
                    diff = 1;
            }
            if (diff)
            {
                if (nd < 4)
                    printf("  lane %d value %d differs from option A\n", l, idx);
                nd++;
                break;
            }
        }
    }
    int nfound = 0, nmis = 0;
    for (int l = 0; l < job.L; l++)
    {
        int found = 0, r = job.check_factor(cbuf.data(), l, p, &found);
        nfound += found;
        if (r == 0)
            nmis++;
    }
    if (nd || nmis || !nfound)
        bad = 1;
    printf("  %-5s T=%2d (%3d slots/block, %2d words/value/thread): %s  (%d lanes differ, p found %d, "
        "factor test disagree %d)\n", R::kind(), (int)R::T, (int)R::X::LN, (int)R::NW,
        bad ? "FAILED" : "ok, bit-identical", nd, nfound, nmis);
    return bad;
}

int main(int argc, char **argv)
{
    gmp_randstate_t rs;
    int bad = 0;
    const int L = 64;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, argc > 1 ? (unsigned long)atol(argv[1]) : 99);
    const int which = argc > 2 ? atoi(argv[2]) : -1;       // run one config only

    for (int ci = 0; ci < 4; ci++)
    {
        static const Cfg cfgs[4] = { { 0, 32, 512, 0 }, { 0, 32, 1024, 0 }, { 1, 32, 1024, 7 },
            { 1, 32, 2048, 6 } };
        static const uint64_t b1s[4] = { 1000, 700, 700, 500 };
        if (which >= 0 && which != ci)
            continue;
        Setup S;
        mpz_t N, p;
        mpz_inits(N, p, NULL);
        edw_make_pq(N, p, cfgs[ci].bits, 25, rs);
        if (!S.init_n(cfgs[ci], N))
        {
            printf("no setup for %d bits\n", cfgs[ci].bits);
            bad++;
            continue;
        }
        EdwJob job;
        job.init(S, L, 6, b1s[ci], 512, 2);
        std::vector<uint32_t> abuf = job.buf;
        printf("%s, L=%d, B1=%llu, %d chunks\n", S.name, L, (unsigned long long)b1s[ci], job.nchunks);
        if (S.yao)
        {
            YEng e = S.y_eng();
            HostRunner<YEng> hr(e, job, abuf.data(), 0, L);
            job.run(hr);
            const grns_y_t &P = S.yctx->P;
            if (ci == 2)
            {
                bad += run_c<CYao<7, 5, 7, 1, 1, 7, 0, 1> >(job, S, P, abuf, p);
                bad += run_c<CYao<7, 5, 1, 1, 1, 7, 0, 1> >(job, S, P, abuf, p);
            }
            else
            {
                bad += run_c<CYao<6, 11, 6, 1, 1, 12, 1, 0> >(job, S, P, abuf, p);
                bad += run_c<CYao<6, 11, 1, 1, 1, 12, 1, 0> >(job, S, P, abuf, p);
            }
        }
        else
        {
            SEng e = S.s_eng();
            HostRunner<SEng> hr(e, job, abuf.data(), 0, L);
            job.run(hr);
            const grns_s_t &P = S.sctx->P;
            if (ci == 0)
            {
                bad += run_c<CSmall<17, 1> >(job, S, P, abuf, p);
                bad += run_c<CSmall<17, 17> >(job, S, P, abuf, p);
            }
            else
            {
                bad += run_c<CSmall<33, 3> >(job, S, P, abuf, p);
                bad += run_c<CSmall<33, 11> >(job, S, P, abuf, p);
            }
        }
        job.done();
        S.done();
        mpz_clears(N, p, NULL);
    }

    // every option-C Yao band (design point GC=1, cost-model n) bit-identical to
    // option A -- the same set the run / ecmc dispatch builds (GRNS_YAO_CONFIGS).
    // Instantiating all of them here also compile-checks each new band on the
    // host before the (slow) GPU build.
    {
        static const int bands[] = { 256, 512, 640, 768, 896, 1024, 1280, 1536, 1792, 2048 };
        printf("\nall option-C Yao bands vs option A:\n");
        for (size_t bi = 0; bi < sizeof(bands) / sizeof(bands[0]); bi++)
        {
            Cfg c; c.yao = 1; c.wb = 32; c.bits = bands[bi]; c.n = 0;
            Setup S;
            mpz_t N, p;
            mpz_inits(N, p, NULL);
            edw_make_pq(N, p, c.bits, 25, rs);
            if (!S.init_n(c, N))
            {
                printf("no setup for %d bits\n", c.bits);
                bad++;
                mpz_clears(N, p, NULL);
                continue;
            }
            EdwJob job;
            job.init(S, L, 6, 400, 512, 2);
            std::vector<uint32_t> abuf = job.buf;
            YEng e = S.y_eng();
            HostRunner<YEng> hr(e, job, abuf.data(), 0, L);
            job.run(hr);
            const grns_y_t &P = S.yctx->P;
            printf("%s:\n", S.name);
#define X(...) if (CYao<__VA_ARGS__>::match(P)) bad += run_c<CYao<__VA_ARGS__> >(job, S, P, abuf, p);
            GRNS_YAO_CONFIGS(X)
#undef X
            job.done();
            S.done();
            mpz_clears(N, p, NULL);
        }
    }

    printf("grns_edwc_test: %s\n", bad ? "FAILED" : "PASSED");
    return bad != 0;
}
