/*
MIT License

Copyright (c) 2021 Ben Buhrow

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

// ============================================================================
// a simple command line parser.
// supports defining required and options arguments to a program.
// supports defining command line switches with optional arguments.
// ============================================================================

#ifndef CMD_PARSE_H
#define CMD_PARSE_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stdint.h>

    // the number of recognized command line options
#define NUMOPTIONS 156
// maximum length of command line option strings
#define MAXOPTIONLEN 20
// maximum length of help string for each option
#define MAXHELPLEN 256
// maximum length of an argument to an option
#define MAXARGLEN 256

typedef struct
{
    char usageHelp[MAXHELPLEN];

    // command line options (names to be preceeded by a -)
    char OptionArray[NUMOPTIONS][MAXOPTIONLEN];
    char OptionHelp[NUMOPTIONS][MAXHELPLEN];
    char LongOptionAliases[NUMOPTIONS][MAXOPTIONLEN];

    // indication of whether or not an option needs a corresponding argument
    // 0 = no argument
    // 1 = argument required
    // 2 = argument optional
    int needsArg[NUMOPTIONS];

    // ========================================================================
    // This defines how many required and optional arguments
    // there are.  These are things sent into the program that define its
    // behavior and don't have "-" or "-- in front of them.
    int numArguments;
    int numRequired;
    // ========================================================================


    // ========================================================================
    // These variables define the required and optional arguments
    char *inputExpr;
    // ========================================================================


    // ========================================================================
    // These variables define things that change program behavior and can be
    // set via command line switches.  I.e., these need a "-" or "--" in
    // front of them on the command line... add items here as necessary

    // general options
    uint64_t rand_seed;
    char sessionlog[MAXARGLEN];
    uint32_t threads;
    uint32_t verbosity;
    uint32_t vproc;
    int num_tune_info;
    char **tune_info;
    uint32_t yafu_idle;
    char expr[MAXARGLEN];
    char scriptfile[MAXARGLEN];
    uint32_t repeat;
    uint32_t no_clk_test;
    int json_pretty;
    int obase;
    int terse_output;

    // qs options
    uint32_t siqsB;
    uint32_t siqsTF;
    uint32_t siqsTFSm;
    uint32_t siqsSPV;
    uint32_t siqsMid;           // SIQS_MID_* (0 = auto)
    uint32_t siqsLarge;         // SIQS_LARGE_* (0 = auto)
    uint32_t siqsKernel;        // SIQS_K_* (0 = auto)
    uint32_t siqsSparseKernel;  // SIQS_K_* (0 = auto)
    uint32_t siqsLPisa;         // SIQS_ISA_* (0 = auto)
    uint32_t noneon;            // AArch64: use the portable kernels instead of NEON
    int avxecm_rns_bits;        // AVX-ECM RNS crossover in bits (-1: built-in default, 0: never)
    int avxecm_stg2;            // AVX-ECM stage 2: 0 pairing, 1 FFT continuation (-1: default)
    double avxecm_stg2mem;      // AVX-ECM FFT stage 2 memory per thread, MB (-1: default)
    int avxecm_bs;              // AVX-ECM FFT stage 2 Brent-Suyama: 0 off, S > 1 x^S, S < -1 Dickson
    int avxecm_eds;             // AVX-ECM stage 2: 1 EDS continuation (default), 0 FFT, -1 not given
    int novecrho;               // rho: serial mbrent loop instead of the 8-lane vectorized rho
    int novecppm1;              // factor's P-1: GMP-ECM P-1 instead of the vectorized P+/-1
    int vecppm1_stg2;           // vectorized P+/-1: lanes running stage 2 (-1: default)
    int vecppm1_fft;            // vectorized P+/-1: FFT stage 2 (0 off, 1 on, 2 auto-B2; -1: default)
    int avxecm_curve;           // AVX-ECM curves: 0 Suyama, 1/2 Edwards family (iv), x-only / Edwards stage 1 (-1: default)
    int keeppoly;               // SNFS: number of ranked polynomials kept, printed and test sieved
    int degree;                 // NFS: forced polynomial degree (0 = automatic)
    int mindegree;              // SNFS: discard polys below this degree (0 = no limit)
    int maxdegree;              // SNFS: discard polys above this degree (0 = no limit)
    int bayes_prior;            // -plan bayesian prior: 0 random integer, 1 hard (balanced semiprime)
    int lindep_poly_search;      // Fibonacci LLL fallback: 0 off, positive on
    uint32_t siqsNobat;
    uint32_t siqsR;
    uint32_t siqsT;
    uint32_t siqsNB;
    uint32_t siqsM;
    uint32_t siqsForceDLP;
    uint32_t siqsForceTLP;
    uint32_t siqsForceQLP;
    uint32_t siqsLPB;
    uint32_t siqsBT;
    uint32_t siqsSSidx;
    uint32_t siqsSSalloc;
    double siqsMFBD;
    double siqsMFBT;
    double siqsMFBQ;
    double siqsBDiv;
    uint32_t no_opt;
    char factorlog[MAXARGLEN];
    char batchfile[MAXARGLEN];
    char qssave[MAXARGLEN];
    uint32_t inmem_cutoff;

    // nfs options
    char ggnfs_dir[MAXARGLEN];
    char nfs_outfile[MAXARGLEN];
    char nfs_jobfile[MAXARGLEN];
    char poly_method[MAXARGLEN];
    char testsieve[MAXARGLEN];
    char params_file[MAXARGLEN];
    char nfs_stage1_args[MAXARGLEN];   // in options_t, near the other nfs_* strings
    uint32_t nfs_resume;
    uint32_t poly_batch;
    uint32_t sieveQstart, sieveQstop;
    uint32_t polystart, polystop;
    double filt_bump;
    uint32_t ggnfs_siever;
    uint32_t lathreads;
    uint32_t nc;
    uint32_t nc1;
    uint32_t nc2;
    uint32_t nc3;
    uint32_t ncr;
    uint32_t np1;
    uint32_t nps;
    uint32_t npr;
    uint32_t alg_side;
    uint32_t rat_side;
    uint32_t nfs_timeout;
    uint32_t force_gnfs;
    uint32_t cadoMsieve;
    char cado_dir[MAXARGLEN];
    char convert_poly_path[MAXARGLEN];
    int skip_snfscheck;
    uint32_t minrels;
    int td;
    int poly_percent_max;
    int poly_testsieve;
    int nfs_batch_3lp;
    int keep_afb;
    char cuda_sieve[MAXARGLEN];    // path to the cuda-sieve executable; selects the cuda siever
    char cuda_dev[MAXARGLEN];      // comma separated CUDA device list for the cuda siever

    // ecm/pp1/pm1/rho/tdiv options
    uint64_t B1pm1;
    uint64_t B1pp1;
    uint64_t B1ecm;
    uint32_t rhomax;
    uint64_t B2pm1;
    uint64_t B2pp1;
    uint64_t B2ecm;
    uint64_t sigma;
    uint32_t fermat_max;
    uint32_t saveB1;
    char ecm_path[MAXARGLEN];
    uint32_t prefer_gmpecm;
    uint32_t prefer_gmpecm_stg2;
    uint32_t prefer_avxecm_stg2;
    char vpp1_work_file[MAXARGLEN];
    char vpm1_work_file[MAXARGLEN];
    char resume_file[MAXARGLEN];
    int gpucurves;
    int use_cgbn;
    int use_gpudev;
    int use_gpuecm;

    // autofactor options
    uint32_t no_ecm;
    double pretest_ratio;
    double xover;
    uint32_t one_factor;
    char opfile[MAXARGLEN];
    char offile[MAXARGLEN];
    char oufile[MAXARGLEN];
    char fact_plan[MAXARGLEN];
    uint32_t pretest;
    uint32_t want_output_expr;
    uint64_t ext_ecm_xover;
    uint32_t snfs_testsieve_threshold;
    double work;
    double qs_snfs_xover;
    int stople;
    int stoplt;
    int stopgt;
    int stopge;
    int stopbase;
    int stopeq;
    int stopprime;
    int stopk;
    int strict;
    int check_stop_conditions;
    int max_siqs;
    int max_nfs;
    char jsonlog[MAXARGLEN];

    // prime finding options
    uint32_t pfile;
    uint32_t pscreen;
    uint32_t num_prp_witnesses;
    uint32_t aprcl_p;
    uint32_t aprcl_d;
    uint32_t soe_blocksize;
    int soe_analysis;


    // ========================================================================

} options_t;

extern options_t* initOpt(void);
extern void applyOpt(char* opt, char* arg, options_t* options);
extern int processOpts(int argc, char** argv, options_t* options);
extern int readINI(const char* filename, options_t* options);


#ifdef __cplusplus
}
#endif

#endif /* #ifndef CMD_PARSE_H */
