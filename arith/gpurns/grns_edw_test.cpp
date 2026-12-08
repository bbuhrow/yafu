/*
 * Host test of the GPU Edwards ECM stage-1 driver (grns_edw_drv.h) with the
 * host runner: N = p q with p a ~25-bit prime, several scalar chunks.
 *   - every non-factor lane matches the affine oracle mod N (or has no
 *     verdict because an inversion failed);
 *   - gcd(X, N) is divisible by p exactly when the oracle mod p gives x = 0;
 *   - at least one lane finds p.
 *   make grns_edw_test && ./grns_edw_test [seed]
 */

#include <stdio.h>
#include <stdlib.h>
#include "grns_edw_drv.h"

template <class E>
static int run_cfg(const E &e, Setup &S, mpz_t p, int L, uint64_t b1, int chunkbits)
{
    EdwJob job;
    int bad = 0, nmatch = 0, nnov = 0, nskip = 0, nfound = 0, nfv = 0, nfmis = 0;
    job.init(S, L, 6, b1, chunkbits, 2);
    std::vector<uint32_t> buf = job.buf;
    HostRunner<E> hr(e, job, buf.data(), 0, L);
    job.run(hr);

    for (int l = 0; l < L; l++)
    {
        int r = job.check_oracle(buf.data(), l, job.N, NULL);
        if (r == 1) nmatch++;
        else if (r == 0) { bad++; printf("  lane %d: MISMATCH vs oracle mod N\n", l); }
        else if (r == -1) nnov++;
        else nskip++;
        int found = 0;
        r = job.check_factor(buf.data(), l, p, &found);
        nfound += found;
        if (r == 1) nfv++;
        else if (r == 0) { nfmis++; bad++; printf("  lane %d: factor test DISAGREES (found=%d)\n", l, found); }
    }
    if (nfound == 0)
    {
        printf("  no lane found p\n");
        bad++;
    }
    if (nmatch == 0)
    {
        printf("  no lane was checked against the oracle mod N\n");
        bad++;
    }
    // a save line for lane 0
    if (L > 0)
    {
        FILE *f = tmpfile();
        if (f) { job.save_line(f, buf.data(), 0); fclose(f); }
    }
    printf("%-46s L=%3d B1=%5llu chunks=%2d: %s  (oracle ok %d, no verdict %d, skipped %d; "
        "p found %d, factor test ok %d, disagree %d)\n", S.name, L, (unsigned long long)b1,
        job.nchunks, bad ? "FAILED" : "ok", nmatch, nnov, nskip, nfound, nfv, nfmis);
    job.done();
    return bad;
}

int main(int argc, char **argv)
{
    struct T { Cfg c; int L; uint64_t b1; };
    static const T tests[] = {
        { { 0, 32, 512, 0 }, 96, 1000 },
        { { 1, 32, 1024, 7 }, 64, 1000 },
        { { 1, 32, 2048, 6 }, 32, 600 },
    };
    gmp_randstate_t rs;
    int bad = 0;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, argc > 1 ? (unsigned long)atol(argv[1]) : 99);
    for (size_t i = 0; i < sizeof(tests) / sizeof(tests[0]); i++)
    {
        Setup S;
        mpz_t N, p;
        mpz_inits(N, p, NULL);
        edw_make_pq(N, p, tests[i].c.bits, 25, rs);
        if (!S.init_n(tests[i].c, N))
        {
            printf("no setup for %d bits\n", tests[i].c.bits);
            bad++;
            continue;
        }
        if (S.yao)
        {
            YEng e = S.y_eng();
            bad += run_cfg(e, S, p, tests[i].L, tests[i].b1, 512);
        }
        else
        {
            SEng e = S.s_eng();
            bad += run_cfg(e, S, p, tests[i].L, tests[i].b1, 512);
        }
        S.done();
        mpz_clears(N, p, NULL);
    }
    printf("grns_edw_test: %s\n", bad ? "FAILED" : "PASSED");
    return bad != 0;
}
