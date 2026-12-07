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
//
// gcc -O2 cmdOptions.h cmdOptions.c demo.c -o demo
//
// example:
// ./demo "hello" -v -v --str "world"
// ============================================================================

#include "cmdOptions.h"
#include "ytools.h"
#include "siqs_strategy.h"
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>

#if defined(__INTEL_LLVM_COMPILER) || defined(__GNUC__)
#include <ctype.h>
#endif

// this function prints the help information specified by usageHelp
// and OptionHelp.
void printUsage(options_t* options);

// ========================================================================
// In this section, define the options, any long form aliases for them,
// whether they have an argument or not, and help strings to display
// if the user tries -h

// define help text for usage of the program.  
char usageHelp[MAXHELPLEN] = "usage: [optional_command_string] [options]";

// command line options visible to driver.c
char OptionArray[NUMOPTIONS][MAXOPTIONLEN] = {
    "B1pm1", "B1pp1", "B1ecm", "rhomax", "B2pm1",
    "B2pp1", "B2ecm", "qssave", "siqsB", "siqsTF",
    "siqsR", "siqsT", "siqsNB", "siqsM", "logfile",
    "batchfile", "seed", "sigma", "session", "threads",
    "v", "silent", "pfile", "pscreen", "forceDLP",
    "fmtmax", "noopt", "vproc", "noecm", "ggnfs_dir",
    "tune_info", "pretest_ratio", "xover", "one", "op",
    "of", "ou", "plan", "pretest", "no_expr",
    "o", "a", "r", "ggnfsT", "job",
    "ns", "np", "nc", "psearch", "R",
    "pbatch", "ecm_path", "siever", "ncr", "lathreads",
    "nc2", "nc3", "p", "work", "nprp",
    "ext_ecm", "testsieve", "nt", "aprcl_p", "aprcl_d",
    "filt_bump", "nc1", "gnfs", "e", "repeat",
    "ecmtime", "no_clk_test", "siqsTFSm", "script", "degree",
    "snfs_xover", "soe_block", "forceTLP", "siqsLPB", "siqsMFBD",
    "siqsMFBT", "siqsBDiv", "siqsBT", "prefer_gmpecm", "saveB1",
    "siqsNobat", "inmem", "prefer_gmpecm_stg2", "vpp1_work_file", "vpm1_work_file",
    "resume", "jsonpretty", "cadoMsieve", "cado_dir", "convert_poly_path",
    "gpucurves", "cgbn", "use_gpuecm", "use_gpudev", "prefer_avxecm_stg2",
    "stoplt", "stople", "stopeq", "stopgt", "stopge", 
    "stopbase", "stopprime", "siqsSSidx", "siqsSSalloc", "skipSNFScheck",
    "obase", "minrels", "stopk", "stop_strict", "terse",
    "max_siqs", "max_nfs", "np1", "nps", "npr",
    "nfs_params", "poly_testsieve", "poly_percent_max", "td", "jsonlog",
    "forceQLP", "siqsMFBQ", "nfs_batch_3lp", "analysis", "keep_afb",
    "nfs_stage1_args", "cuda_sieve", "cuda_dev", "siqsSPV", "siqsMid",
    "siqsLarge", "siqsKernel", "siqsSparseKernel", "siqsLPisa", "noneon",
    "avxecm_rns_bits", "avxecm_stg2", "avxecm_stg2mem", "avxecm_bs", "avxecm_curve",
    "keeppoly", "mindegree", "maxdegree", "bayes_prior", "avxecm_eds",
    "avxecm_fft", "novecppm1", "vecppm1_stg2", "vecppm1_fft",
    "novecrho", "lindep_poly_search" };

// help strings displayed with -h
// needs to be the same length as the above arrays, even if 
// some are left blank
char OptionHelp[NUMOPTIONS][MAXHELPLEN] = {
    "(Integer < 64-bit): B1 bound of P-1 algorithm",
    "(Integer < 64-bit): B1 bound of P+1 algorithm",
    "(Integer < 64-bit): B1 bound of ECM algorithm",
    "(Integer < 32-bit): Iteration limit of Rho algorithm",
    "(Integer < 64-bit): B2 bound of P-1 algorithm",
    "(Integer < 64-bit): B2 bound of P+1 algorithm",
    "(Integer < 64-bit): B2 bound of ECM algorithm",
    "(String)          : name of SIQS save file",
    "(Integer < 32-bit): Size of SIQS factor base (number of primes)",
    "(Integer < 32-bit): SIQS trial factoring bound", 
    "(Integer < 32-bit): SIQS Number of relations to gather", 
    "(Integer < 32-bit): SIQS timeout in seconds", 
    "(Integer < 32-bit): SIQS Number of sieve blocks",
    "(Integer < 32-bit): SIQS Large prime variation multiplier",
    "(String)          : Name of factoring logfile",
    "(String)          : Name of input batchfile",
    "(Integer < 64-bit): Seed for RNG", 
    "(Integer < 64-bit): ECM sigma",
    "(String)          : Name of session logfile",
    "(Integer < 32-bit): Number of threads",
    "                  : Increase verbosity",
    "                  : Set verbosity to -1 (no output)", 
    "                  : Output primes to file primes.dat",
    "                  : Output primes to screen",
    "                  : Force use of DLP variation in SIQS",
    "(Integer < 32-bit): Max iteration for Fermat factorization method",
    "                  : Do not optimize small prime variation cutoff in SIQS", 
    "                  : Verbose output of processor info",
    "                  : Do not use ECM in factor()",
    "(String)          : Directory containing ggnfs executables",
    "(String)          : Input tuning information for SIQS/NFS crossover",
    "(Floating point)  : ECM/NFS pretesting ratio: projected-difficulty * ratio = ECM depth", 
    "(Floating point)  : SIQS/NFS crossover point (decimal digits)",
    "                  : Stop after one factor found",
    "(String)          : Filename where primes found during factor() are output",
    "(String)          : Filename where factors found during factor() are output",
    "(String)          : Filename where unfactored residues remaining after factor() are output",
    "(String)          : ECM pretesting plan (light = 2/9, deep = 1/3, normal = 4/13, none, custom, bayesian)",
    "(Integer < 32-bit): Only ECM pretest (no NFS or SIQS) to specified digit level",
    "                  : For use with op, of, or ou, to output expressions",
    "(String)          : NFS output filename",
    "                  : Algebraic side GGNFS sieving", 
    "                  : Rational side GGNFS sieving",
    "(Integer < 32-bit): NFS sieving timeout in seconds",
    "(String)          : NFS input jobfile name",
    "(Start,Stop)      : Perform only sieving phase of NFS within specified 32-bit start,stop lattice Q's",
    "(Start,Stop)      : Perform only poly-search phase of NFS within specified 32-bit start,stop leading coefficients",
    "                  : Perform only post-processing phase of NFS, starting with filtering",
    "(String)          : NFS poly-search methology ('deep', 'wide', 'fast', 'min', 'avg', or 'good')",
    "                  : Resume NFS with an existing data/job file",
    "(Integer < 32-bit): Range of leading coefficients to distribute to threads during NFS poly-search",
    "(String)          : Path of GMP-ECM executable",
    "(Integer < 32-bit): Version of GGNFS to use (11,12,13,14,15,16)",
    "                  : Restart LA phase of NFS from an existing checkpoint",
    "(Integer < 32-bit): Number of threads to use in LA (if different from -threads)",
    "                  : Perform only LA phase of NFS",
    "                  : Perform only SQRT post-processing phase of NFS",
    "                  : Set yafu to idle priority",
    "(Floating point)  : Input work level (prior ECM work to specified number of digits)",
    "(Integer < 32-bit): Number of witnesses to use in Miller-Rabin PRP tests",
    "(Integer < 64-bit): B1 bound crossover point for switching to external ECM executable",
    "(Integer < 32-bit): Difficulty level above which SNFS testsieving is automatically performed to select best poly", 
    "(String)          : Comma-delimited list of job files to GNFS test sieve", 
    "(Integer < 32-bit): setting the threshold below which numbers are proved prime using APR-CL",
    "(Integer < 32-bit): setting the threshold above which numbers that are proved prime using APR-CL have additional verbosity",
    "(Floating point)  : If NFS filtering fails to produce a matrix, increment relations by specified percentage", 
    "                  : Perform only filtering phase of NFS ",
    "                  : Force GNFS instead of SNFS", 
    "(String)          : Supplies expression to execution", 
    "(Integer < 32-bit): Repeat input command line specified number of times",
    "(Integer < 32-bit): Not currently implemented", 
    "                  : Do not test clock speed when yafu initializes", 
    "(Integer < 32-bit): SIQS small prime variation trial factoring bound",
    "(String)          : Filename of script to execute", 
    "(Integer < 32-bit): NFS: force this polynomial degree (GNFS: 4, 5 or 6; SNFS: only polys of this degree are kept)",
    "(Floating point)  : QS/SNFS crossover", 
    "(Integer < 32-bit): Sieve of Eratosthenes block size in bytes", 
    "                  : Force use of TLP variation in SIQS",
    "(Integer < 32-bit): SIQS large prime bound, in bits (2^bits)",
    "(Floating point)  : Exponent of SIQS DLP: attempt to split residues up to LPB^exponent",
    "(Floating point)  : Exponent of SIQS TLP: attempt to split residues up to LPB^exponent",
    "(Floating point)  : SIQS Batch Divisor: specifies max prime to include in batch GCD as divisor of max factorbase prime",
    "(Integer < 32-bit): SIQS Batch Target: how many residues to batch before doing batch GCD", 
    "                  : Uses external GMP-ECM instead of internal AVX-ECM", 
    "                  : Create savefile with B1 residues in AVX-ECM",
    "                  : Do not use SIQS Batch GCD",
    "(Integer < 32-bit): Digit level below which SIQS in-memory is used (no savefile)",
    "                  : Use GMP-ECM for stage 2",
    "(String)          : Filename for vecP+1 work input", 
    "(String)          : Filename for vecP-1 work input",
    "(String)          : Filename to resume parallel P+1 or P-1",
    "                  : Output JSON info pretty printed (one pair per line) ",
    "                  : cadoMsieve", 
    "                  : cado_dir", 
    "                  : convert_poly_path",
    "(Integer < 32-bit): Number of gpu curves to run in a batch",
    "                  : use cgbn with gpu-ecm (external ecm binary enabled with this option must exist)",
    "                  : use gpu-ecm (external ecm binary enabled with this option must exist)",
    "(Integer < 32-bit): gpu device number",
    "                  : use AVX-ECM for stage 2",
    "(Integer < 32-bit): stop if a factor is found of less than <n> digits",
    "(Integer < 32-bit): stop if a factor is found of less than or equal to <n> digits",
    "(Integer < 32-bit): stop if a factor is found of equal to <n> digits",
    "(Integer < 32-bit): stop if a factor is found of greater than <n> digits",
    "(Integer < 32-bit): stop if a factor is found of greater than or equal to <n> digits",
    "(Integer < 32-bit): Base to use for stopXY options(default 10, range: 2 <= b <= 62)",
    "                  : Use for stopXY options to add constraint that number is prime",
    "(Integer < 32-bit): Factor base index at which to start using subset sum algorithm (default 0: unused)",
    "(Integer < 32-bit): Size of a poly-bucket, in bits.  Smaller is better as long as it's big enough. 12 is default.",
    "                  : Set this to skip all checks for the existance of SNFS polynomials for the input",
    "(Integer==8,10,16): Output base in octal (8), decimal (default, 10), or hexadecimal (16)",
    "(Integer < 32-bit): Minimum relations to find in NFS before trying to filter",
    "(Integer < 32-bit): Stop factor() after finding k factors",
    "                  : Stop factor() after finding k factors, including small primes (trialdiv/rho)",
    "                  : Also output a one-line terse summary of the complete factorization found",
    "(Integer < 32-bit): do not start SIQS on composites above this size",
    "(Integer < 32-bit): do not start NFS on composites above this size",
    "                  : only run stage 1 of msieve nfs poly generation",
    "                  : only run stage 2 sizeopt of msieve nfs poly generation",
    "                  : only run stage 2 rootopt of msieve nfs poly generation",
    "(String)          : file containing nfs comma-delimited parameters, assumes algebraic-side sieving",
    "(Integer < 32-bit): input size (in bits) above which poly select will test sieve to est. sieve time as a stopping condition",
    "(Integer < 32-bit): the maximum threshold (in percent) of poly select compared to estimated sieve time",
    "                  : target density",
    "(String)          : Name of output JSON logfile",
    "                  : force the use of QLP SIQS (4 large primes)",
    "(Floating point)  : Exponent of SIQS QLP: attempt to split residues up to LPB^exponent",
    "                  : Use batch factorization of 3LP cofactors in NFS",
    "(Integer < 32-bit): analysis type for the sieve of Eratosthenes (default = 1 (find primes), 2 (find twins)",
    "                  : NFS: build the siever factor base cache once per job (needs sievers with cache validation)",
    "(String)          : raw args appended to msieve NFS poly stage1 (e.g.stage1_engine = cpu_hashtable",
    "(String)          : NFS: path to the cuda-sieve executable; sieve with it instead of gnfs-lasieve",
    "(String)          : NFS: comma separated CUDA device list for cuda_sieve, e.g. 0,1 (default 0)",
    "(Integer < 32-bit): SIQS small prime variation bound (primes below this are not sieved)",
    "(String)          : SIQS sieve for primes 32k..interval: bucket or sparse (default: auto)",
    "(String)          : SIQS sieve for primes > interval: bucket or direct (default: auto)",
    "(String)          : SIQS direct sieve scatter kernel: bitloop, sink, creg or cmem (default: auto)",
    "(String)          : SIQS sparse sieve kernel: bitloop, creg or cmem (default: auto)",
    "(String)          : SIQS large-prime kernel ISA: scalar, sse41, avx2, avx512, neon (default: best)",
    "                  : AArch64: use the portable C kernels instead of NEON (for A/B testing)",
    "(Integer < 32-bit): AVX-ECM: use RNS arithmetic for inputs of at least this many bits (0 = never; ecmtune() measures it)",
    "(Integer < 32-bit): AVX-ECM stage 2: 0 pairing (B2=100*B1), 1 EDS/FFT continuation (B2 as GMP-ECM), 2 the same with B2 from the memory limit",
    "(Floating point)   : AVX-ECM EDS/FFT stage 2: memory limit per thread in MB",
    "(String)           : AVX-ECM FFT stage 2 Brent-Suyama: 0 off, S or pS x^S, dS Dickson D_S(x,-1) (a polynomial selects FFT)",
    "(Integer)          : AVX-ECM curves: 0 Suyama, 1/2 twisted Edwards family (iv), x-only/Edwards stage 1 (default 2)",
    "(Integer < 32-bit): SNFS: number of best-ranked polynomials kept, printed and test sieved (default 3)",
    "(Integer < 32-bit): SNFS: discard generated polynomials of degree below this",
    "(Integer < 32-bit): SNFS: discard generated polynomials of degree above this",
    "(String)          : -plan bayesian: factor-size prior, random (default) or hard",
    "                  : AVX-ECM stage 2: EDS continuation (the default)",
    "                  : AVX-ECM stage 2: FFT continuation instead of the EDS one (needed for Brent-Suyama)",
    "                  : factor P-1: use GMP-ECM's P-1 instead of the vectorized P+/-1 (AVX512 builds)",
    "(Integer < 32-bit): vectorized P+/-1: lanes (of 8) that run GMP-ECM P+1 stage 2, 0..8",
    "(Integer < 32-bit): vectorized P+/-1: FFT stage 2 on all 8 lanes, 0 off / 1 on / 2 auto-B2",
    "                  : rho: use the serial 3-polynomial rho instead of the 8-lane vectorized rho (AVX2/AVX512 builds)",
    "(Integer >= 0)    : Enable the expensive Fibonacci LLL polynomial search when positive",
};

// indication of whether or not an option needs a corresponding argument.
// needs to be the same length as the above two arrays.
// 0 = no argument
// 1 = argument required
// 2 = argument optional
int needsArg[NUMOPTIONS] = {
    1,1,1,1,1,
    1,1,1,1,1,
    1,1,1,1,1,
    1,1,1,1,1,
    0,0,0,0,0,
    1,0,0,0,1,
    1,1,1,0,1,
    1,1,1,2,0,
    1,0,0,1,1,
    2,2,0,1,0,
    1,1,1,0,1,
    0,0,0,1,1,
    1,1,1,1,1,
    1,0,0,1,1,
    1,0,1,1,1,
    1,1,0,1,1,
    1,1,1,0,0,
    0,1,0,1,1,
    1,0,0,1,1,  // resume, json-pretty, new cado options
    1,0,0,1,0,   // gpucurves, cbgn, use gpu, gpu dev, prefer avxecm stg2
    1,1,1,1,1,  // "stoplt", "stople", "stopeq", "stopgt", "stopge", 
    1,0,1,1,0,  // "stopbase", "stopprime", "siqsSSidx", "siqsSSalloc", "skipSNFScheck"
    1,1,1,0,0,   //"obase", "minrels", "stopk", "stop_strict", "terse"
    1,1,0,0,0,   // "max_siqs", "max_nfs", "np1", "nps", "npr"
    1,1,1,1,1,   // "nfs_params", "poly_testsieve", "poly_percent_thresh", "td", "jsonlog"
    0,1,0,1,0,     // forceQLP, qlp_exp, nfs_batch_3lp, soe analysis, keep_afb
    1,1,1,         // nfs_stage1_args, cuda_sieve, cuda_dev
    1,1,1,1,1,     // siqsSPV, siqsMid, siqsLarge, siqsKernel, siqsSparseKernel
    1, 0,          // siqsLPisa, noneon
    1, 1, 1, 1, 1, // avxecm_rns_bits, avxecm_stg2, avxecm_stg2mem, avxecm_bs, avxecm_curve
    1, 1, 1,       // keeppoly, mindegree, maxdegree
    1,             // bayes_prior
    0,             // avxecm_eds
    0,             // avxecm_fft
    0, 1, 1,       // novecppm1, vecppm1_stg2, vecppm1_fft
    0,             // novecrho
    1              // lindep_poly_search
};

// command line option aliases, specified by '--'
// need the same number of strings here, even if
// some of them are blank (i.e., have no long form alias).
char LongOptionAliases[NUMOPTIONS][MAXOPTIONLEN] = {
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "", 
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", "", "", "", "",
    "", ""
};


// Function to check if input is valid scientific notation
int isValidScientificNotation(const char *str) {
    int i = 0, hasExponent = 0, hasDecimal = 0;

    // Check for optional sign at the beginning
    if (str[i] == '+' || str[i] == '-') {
        i++;
    }

    // Check for digits and optional decimal point
    while (isdigit(str[i]) || str[i] == '.') {
        if (str[i] == '.') {
            if (hasDecimal) {
                return 0; // Multiple decimal points
            }
            hasDecimal = 1;
        }
        i++;
    }

    // Check for exponent part
    if (str[i] == 'e' || str[i] == 'E') {
        hasExponent = 1;
        i++;

        // Check for optional sign after exponent
        if (str[i] == '+' || str[i] == '-') {
            i++;
        }

        // There must be at least one digit after exponent
        if (!isdigit(str[i])) {
            return 0;
        }

        while (isdigit(str[i])) {
            i++;
        }
    }

    // Check if the entire string has been parsed
    return hasExponent && str[i] == '\0';
}

// Function to convert scientific notation to unsigned long int
unsigned long int scientificToULong(const char *str) {
    double num = strtod(str, NULL); // Convert to double
    return (unsigned long int)num; // Convert to unsigned long int
}

// ========================================================================
int enforce_numeric(char* arg, char *opt)
{
    int i;
    for (i = 0; i < (int)strlen(arg); i++)
    {
        if (!isdigit((int)arg[i]))
        {
            printf("expected numeric input for option %s\n", opt);
            exit(1);
        }
    }
    return 0;
}


// ========================================================================
// modify this function to handle input arguments
// ========================================================================
void applyArg(char* arg, int argNum, options_t* options)
{
    if (argNum == 0)
    {
        options->inputExpr = (char*)realloc(options->inputExpr, 
            (strlen(arg) + 1) * sizeof(char));
        strcpy(options->inputExpr, arg);
    }

    return;
}

// ========================================================================
// modify this function to handle each option case, assigning values
// or arguments to the members of the options_t structure.
// ========================================================================
void applyOpt(char* opt, char* arg, options_t* options)
{
    UNUSED_VAR int i;
    char** ptr = NULL;
    unsigned long int num;

    if (strcmp(opt, OptionArray[0]) == 0)
    {
        //"B1pm1"
        enforce_numeric(arg, opt);
        options->B1pm1 = strtoull(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[1]) == 0)
    {
        //"B1pp1"
        enforce_numeric(arg, opt);
        options->B1pp1 = strtoull(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[2]) == 0)
    {
        //"B1ecm"

    if (isValidScientificNotation(arg)) {
        num = scientificToULong(arg); // Convert to unsigned long int
        sprintf(arg, "%"PRIu64"", num); // Convert to string
    }
        enforce_numeric(arg, opt);
        options->B1ecm = strtoull(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[3]) == 0)
    {
        //"rhomax"
        enforce_numeric(arg, opt);
        options->rhomax = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[4]) == 0)
    {
        //"B2pm1"
        enforce_numeric(arg, opt);
        options->B2pm1 = strtoull(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[5]) == 0)
    {
        // "B2pp1"
        enforce_numeric(arg, opt);
        options->B2pp1 = strtoull(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[6]) == 0)
    {
        // "B2ecm"
        enforce_numeric(arg, opt);
        options->B2ecm = strtoull(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[7]) == 0)
    {
        // qssave
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->qssave, arg);
        else
            printf("*** argument to savefile too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[8]) == 0)
    {
        // siqsB
        enforce_numeric(arg, opt);
        options->siqsB = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[9]) == 0)
    {
        // siqsTF
        enforce_numeric(arg, opt);
        options->siqsTF = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[10]) == 0)
    {
        // siqsR
        enforce_numeric(arg, opt);
        options->siqsR = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[11]) == 0)
    {
        // siqsT
        enforce_numeric(arg, opt);
        options->siqsT = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[12]) == 0)
    {
        // siqsNB
        enforce_numeric(arg, opt);
        options->siqsNB = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[13]) == 0)
    {
        // siqsM
        enforce_numeric(arg, opt);
        options->siqsM = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[14]) == 0)
    {
        //argument is a string
        if ((strlen(arg) == 0) || (strcmp(arg, "NUL") == 0) ||
            (strcmp(arg, "NULL") == 0) || (strcmp(arg, "nul") == 0) ||
            (strcmp(arg, "null") == 0))
        {
            strcpy(options->factorlog, "");
        }
        else
        {
            if (strlen(arg) < MAXARGLEN)
                strcpy(options->factorlog, arg);
            else
                printf("*** argument to logfile too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[15]) == 0)
    {
        //argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->batchfile, arg);
        }
        else
            printf("*** argument to batchfile too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[16]) == 0)
    {
        printf("attempting to parse user rng seed from %s\n", arg);
        options->rand_seed = strtoull(arg, ptr, 10);
        //sscanf(arg, "%" PRIu64"", &options->rand_seed);
        printf("read: %" PRIu64 "\n", options->rand_seed);
    }
    else if (strcmp(opt, OptionArray[17]) == 0)
    {
        enforce_numeric(arg, opt);
        options->sigma = strtoull(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[18]) == 0)
    {
        //argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->sessionlog, arg);
        }
        else
        {
            printf("*** argument to sessionname too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[19]) == 0)
    {
        enforce_numeric(arg, opt);
        options->threads = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[20]) == 0)
    {
        options->verbosity++;
    }
    else if (strcmp(opt, OptionArray[21]) == 0)
    {
        // silent
        options->verbosity = (uint32_t)-1;
    }
    else if (strcmp(opt, OptionArray[22]) == 0)
    {
        options->pfile = 1;
    }
    else if (strcmp(opt, OptionArray[23]) == 0)
    {
        options->pscreen = 1;
    }
    else if (strcmp(opt, OptionArray[24]) == 0)
    {
        options->siqsForceDLP = 1;
    }
    else if (strcmp(opt, OptionArray[25]) == 0)
    {
        enforce_numeric(arg, opt);
        options->fermat_max = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[26]) == 0)
    {
        options->no_opt = 1;
    }
    else if (strcmp(opt, OptionArray[27]) == 0)
    {
        options->vproc++;
    }
    else if (strcmp(opt, OptionArray[28]) == 0)
    {
        strcpy(options->fact_plan, "noecm");
    }
    else if (strcmp(opt, OptionArray[29]) == 0)
    {
        //argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->ggnfs_dir, arg);
        }
        else
        {
            printf("*** argument to ggnfs_dir too long, ignoring ***\n");
        }
            
    }
    else if (strcmp(opt, OptionArray[30]) == 0)
    {
        if (strlen(arg) < MAXARGLEN)
        {
            options->num_tune_info++;
            options->tune_info = (char**)xrealloc(options->tune_info, (size_t)options->num_tune_info * sizeof(char*));
            options->tune_info[options->num_tune_info - 1] = (char*)xmalloc(MAXARGLEN * sizeof(char));
            strcpy(options->tune_info[options->num_tune_info-1], arg);
        }
        else
        {
            printf("*** argument to tune_info too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[31]) == 0)
    {
        //argument "pretest_ratio"
        sscanf(arg, "%lf", &options->pretest_ratio);
    }
    else if (strcmp(opt, OptionArray[32]) == 0)
    {
        //argument "xover"
        sscanf(arg, "%lf", &options->xover);
    }
    else if (strcmp(opt, OptionArray[33]) == 0)
    {
        //argument "one"
        options->one_factor = 1;
    }
    else if (strcmp(opt, OptionArray[34]) == 0)
    {
        //argument "op".  argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->opfile, arg);
        }
        else
        {
            printf("*** argument to -op too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[35]) == 0)
    {
        //argument "of".  argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->offile, arg);
        }
        else
        {
            printf("*** argument to -of too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[36]) == 0)
    {
        //argument "ou".  argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->oufile, arg);
        }
        else
        {
            printf("*** argument to -ou too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[37]) == 0)
    {
        //argument "plan".  argument is a string
        if (strlen(arg) < MAXARGLEN)
        {
            // test for recognized options.  
            if (strcmp(arg, "none") == 0)
                strcpy(options->fact_plan, "none");
            else if (strcmp(arg, "noecm") == 0)
                strcpy(options->fact_plan, "noecm");
            else if (strcmp(arg, "light") == 0)
                strcpy(options->fact_plan, "light");
            else if (strcmp(arg, "deep") == 0)
                strcpy(options->fact_plan, "deep");
            else if (strcmp(arg, "normal") == 0)
                strcpy(options->fact_plan, "normal");
            else if (strcmp(arg, "custom") == 0)
                strcpy(options->fact_plan, "custom");
            else if ((strcmp(arg, "bayesian") == 0) || (strcmp(arg, "bayes") == 0))
                strcpy(options->fact_plan, "bayesian");
            else
            {
                printf("*** unknown plan option, ignoring ***\n");
                strcpy(options->fact_plan, "normal");
            }
        }
        else
        {
            printf("*** argument to -plan too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[38]) == 0)
    {
        //argument "pretest"
        if (arg == NULL)
        {
            // no argument, use the value "1" to signify doing 
            // pretesting to the bounds computed by factor()
            options->pretest = 1;
        }
        else
        {
            // an optional argument to pretest is interpreted as
            // a maximum t-level to pretest to
            options->pretest = (uint32_t)strtoul(arg, NULL, 10);
        }
    }
    else if (strcmp(opt, OptionArray[39]) == 0)
    {
        //argument "no_expr"
        options->want_output_expr = 0;
    }
    else if (strcmp(opt, OptionArray[40]) == 0)
    {
        //argument "o".  Indicates output filename ggnfs sieving.
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->nfs_outfile, arg);
        }
        else
        {
            printf("*** argument to -o too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[41]) == 0)
    {
        //argument "a".  Indicates algebraic side special Q.
        options->alg_side = 1;
    }
    else if (strcmp(opt, OptionArray[42]) == 0)
    {
        //argument "r".  Indicates rational side special Q.
       options->rat_side = 1;
    }
    else if (strcmp(opt, OptionArray[43]) == 0)
    {
        //argument "ggnfsT".  Indicates timeout (in seconds) for NFS job.
        options->nfs_timeout = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[44]) == 0)
    {
        //argument "job".  Indicates input .job file automated NFS.
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->nfs_jobfile, arg);
        }
        else
        {
            printf("*** argument to -job too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[45]) == 0)
    {
        // argument "ns".  do nfs sieving
        char** nextptr = &arg;

        if (arg != NULL)
        {
            // if an argument was supplied, parse the start and range of 
            //special Q in the format X,Y
            options->sieveQstart = (uint32_t)strtoul(arg, nextptr, 10);

            options->sieveQstop = 0;
            if (*nextptr[0] == ',')
            {
                //printf("format of sieving argument is START,STOP\n");
                options->sieveQstop = (uint32_t)strtoul(*nextptr + 1, NULL, 10);
            }
            
        }
        else
        {
            options->sieveQstart = 1;
            options->sieveQstop = 1;
        }

    }
    else if (strcmp(opt, OptionArray[46]) == 0)
    {
        char** nextptr = &arg;

        //argument "np".  do poly finding.

        if (arg != NULL)
        {
            // if an argument was supplied, parse the start and stop coefficient range in the
            // format X,Y
            options->polystart = (uint32_t)strtoul(arg, nextptr, 10);

            if (*nextptr[0] != ',')
            {
                printf("format of poly select argument is START,STOP\n");
                exit(1);
            }
            options->polystop = (uint32_t)strtoul(*nextptr + 1, NULL, 10);
        }
        else
        {
            options->polystart = 1;
            options->polystop = 1;
        }
    }
    else if (strcmp(opt, OptionArray[47]) == 0)
    {
        //argument "nc".  Do post processing, starting with filtering
        options->nc = 1;
    }
    else if (strcmp(opt, OptionArray[48]) == 0)
    {
        //argument "psearch".  modify poly search methodology
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->poly_method, arg);

            if (strcmp(arg, "wide") == 0)
                strcpy(options->poly_method, arg); // fobj->nfs_obj.poly_option = 1;
            else if (strcmp(arg, "deep") == 0)
                strcpy(options->poly_method, arg); //fobj->nfs_obj.poly_option = 2;
            else if (strcmp(arg, "fast") == 0)
                strcpy(options->poly_method, arg); //fobj->nfs_obj.poly_option = 0;
            else if (strcmp(arg, "min") == 0)
                strcpy(options->poly_method, arg); //fobj->nfs_obj.poly_option = 3;
            else if (strcmp(arg, "avg") == 0)
                strcpy(options->poly_method, arg); //fobj->nfs_obj.poly_option = 4;
            else if (strcmp(arg, "good") == 0)
                strcpy(options->poly_method, arg); //fobj->nfs_obj.poly_option = 5;
            else
            {
                printf("option -psearch recognizes arguments 'deep', 'wide', 'fast', 'min', 'avg', or 'good'.\n  see docfile.txt for details\n");
                exit(1);
            }

        }
        else
        {
            printf("*** argument to -psearch too long, ignoring ***\n");
        }

    }
    else if (strcmp(opt, OptionArray[49]) == 0)
    {
        //argument "R".  nfs restart flag
        options->nfs_resume = 1;
    }
    else if (strcmp(opt, OptionArray[50]) == 0)
    {
        //argument "pbatch".  Indicates size of blocks of leading coefficients to
        //distribute to each thread in threaded NFS poly selection.
        options->poly_batch = (uint32_t)strtoul(arg, NULL, 10);
        if (options->poly_batch == 0)
            options->poly_batch = 5000;
    }
    else if (strcmp(opt, OptionArray[51]) == 0)
    {
        // argument "ecm_path"
        //argument is a string
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->ecm_path, arg);
        else
            printf("*** argument to ecm_path too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[52]) == 0)
    {
        // argument "siever"
        enforce_numeric(arg, opt);
        options->ggnfs_siever = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[53]) == 0)
    {
        //argument "ncr".  linear algebra restart flag
        options->ncr = 1;
    }
    else if (strcmp(opt, OptionArray[54]) == 0)
    {
        // argument "lathreads"
        enforce_numeric(arg, opt);
        options->lathreads = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[55]) == 0)
    {
        //argument "nc2".  do linear algebra.
        options->nc2 = 1;
    }
    else if (strcmp(opt, OptionArray[56]) == 0)
    {
        //argument "nc3".  do nfs sqrt
        options->nc3 = 1;
    }
    else if (strcmp(opt, OptionArray[57]) == 0)
    {
        //argument "p".  set to idle priority.
        options->yafu_idle = 1;
    }
    else if (strcmp(opt, OptionArray[58]) == 0)
    {
        //argument "work"
        sscanf(arg, "%lf", &options->work);
    }
    else if (strcmp(opt, OptionArray[59]) == 0)
    {
        //argument "nprp"
        options->num_prp_witnesses = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[60]) == 0)
    {
        // argument "ext_ecm"
        enforce_numeric(arg, opt);
        options->ext_ecm_xover = strtoull(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[61]) == 0)
    {
        //argument "testsieve"
        options->snfs_testsieve_threshold = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[62]) == 0)
    {
        // argument "nt"
        if (arg == NULL)
        {
            printf("expected argument for option %s\n", opt);
            exit(1);
        }
        else if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->testsieve, arg);
        }
        else
        {
            printf("*** argument to nt too long, ignoring ***\n");
        }
    }
    else if (strcmp(opt, OptionArray[63]) == 0)
    {
        // argument "aprcl_p", setting the threshold below which numbers
        // are proved prime using APR-CL
        options->aprcl_p = (uint32_t)strtoul(arg, NULL, 10);
        if (options->aprcl_p > 6021)
        {
            printf("APR-CL primality proving is possible only for numbers less"
                " than 6021 digits... setting limit to 6021 digits\n");
            options->aprcl_p = 6021;
        }
    }
    else if (strcmp(opt, OptionArray[64]) == 0)
    {
        // argument "aprcl_d", setting the threshold above which numbers
        // that are proved prime using APR-CL have additional verbosity enabled
        options->aprcl_d = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[65]) == 0)
    {
        //argument "filt_bump"
        sscanf(arg, "%lf", &options->filt_bump);
    }
    else if (strcmp(opt, OptionArray[66]) == 0)
    {
        //argument "nc1".  do msieve filtering.
        options->nc1 = 1;
    }
    else if (strcmp(opt, OptionArray[67]) == 0)
    {
        //argument "gnfs"
        options->force_gnfs = 1;
    }
    else if (strcmp(opt, OptionArray[69]) == 0)			// NOTE: we skip -e because it is handled 
    {													// specially by process_flags
        //argument "repeat"
        options->repeat = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[70]) == 0)
    {
        //argument "ecmtime"

    }
    else if (strcmp(opt, OptionArray[71]) == 0)
    {
        //argument "no_clk_test"
        options->no_clk_test = 1;
    }
    else if (strcmp(opt, OptionArray[72]) == 0)
    {
        //argument "siqsTFSm"
        options->siqsTFSm = (uint32_t)atoi(arg);
    }
    else if (strcmp(opt, OptionArray[73]) == 0)
    {
        //argument "script"
        sscanf(arg, "%s", options->scriptfile);
    }
    else if (strcmp(opt, OptionArray[74]) == 0)
    {
        //argument "degree": force the NFS polynomial degree
        options->degree = (int)strtol(arg, NULL, 10);
        if ((options->degree < 2) || (options->degree > 8))
        {
            printf("*** degree must be 2..8; ignoring ***\n");
            options->degree = 0;
        }
    }
    else if (strcmp(opt, OptionArray[75]) == 0)
    {
        //argument "snfs_xover"
        sscanf(arg, "%lf", &options->qs_snfs_xover);
        //fobj->autofact_obj.prefer_xover = 1;
    }
    else if (strcmp(opt, OptionArray[76]) == 0)
    {
        //argument "soe_block"
        options->soe_blocksize = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[77]) == 0)
    {
        //argument "forceTLP"
        options->siqsForceTLP = 1;
    }
    else if (strcmp(opt, OptionArray[78]) == 0)
    {
        //argument "siqsLPB"
        // the maximum allowed large prime, in bits, in SIQS
        sscanf(arg, "%d", &options->siqsLPB);
    }
    else if (strcmp(opt, OptionArray[79]) == 0)
    {
        //argument "siqsMFBD"
        // the exponent of the large prime bound such that residues larger than
        // lpb^siqsMFBD are subjected to double large prime factorization attempts
        sscanf(arg, "%lf", &options->siqsMFBD);
    }
    else if (strcmp(opt, OptionArray[80]) == 0)
    {
        //argument "siqsMFBT"
        // the exponent of the large prime bound such that residues larger than
        // lpb^siqsMFBT are subjected to triple large prime factorization attempts
        sscanf(arg, "%lf", &options->siqsMFBT);
    }
    else if (strcmp(opt, OptionArray[81]) == 0)
    {
        //argument "siqsBDiv"
        // The divider of large_prime_max as the upper bound for
        // primes to multiply when using batch GCD in TLP factorizations.
        //fobj->qs_obj.gbl_override_bdiv_flag = 1;
        sscanf(arg, "%lf", &options->siqsBDiv);
    }
    else if (strcmp(opt, OptionArray[82]) == 0)
    {
        //argument "siqsBT" ("Batch Target")
        // How many relations to batch up before they are processed
        sscanf(arg, "%u", &options->siqsBT);
    }
    else if (strcmp(opt, OptionArray[83]) == 0)
    {
        // argument "prefer_gmpecm"
        options->prefer_gmpecm = 1;
    }
    else if (strcmp(opt, OptionArray[84]) == 0)
    {
        //argument "save_b1"
        options->saveB1 = 1;
    }
    else if (strcmp(opt, OptionArray[85]) == 0)
    {
        //argument "siqsNobat"
        // Whether or not to use batch factoring in 3LP
        options->siqsNobat = 1;
    }
    else if (strcmp(opt, OptionArray[86]) == 0)
    {
        // argument "inmem"
        // cutoff for processing in-memory
        sscanf(arg, "%u", &options->inmem_cutoff);
    }
    else if (strcmp(opt, OptionArray[87]) == 0)
    {
        // argument "prefer_gmpecm_stg2"
        options->prefer_gmpecm_stg2 = 1;
        options->prefer_avxecm_stg2 = 0;
    }
    else if (strcmp(opt, OptionArray[88]) == 0)
    {
        // argument "vpp1_work_file"
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->vpp1_work_file, arg);
        else
            printf("*** argument to vpp1_work_file too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[89]) == 0)
    {
        // argument "vpm1_work_file"
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->vpm1_work_file, arg);
        else
            printf("*** argument to vpm1_work_file too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[90]) == 0)
    {
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->resume_file, arg);
        else
            printf("*** argument to resume too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[91]) == 0)
    {
        options->json_pretty = 1;
    }
    else if (strcmp(opt, OptionArray[92]) == 0)
    {
        // argument "cadoMsieve"
        options->cadoMsieve = 1;
    }
    else if (strcmp(opt, OptionArray[93]) == 0)
    {
        // argument "cado_dir"
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->cado_dir, arg);
        else
            printf("*** argument to cado_dir too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[94]) == 0)
    {
        // argument "convert_poly_path"
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->convert_poly_path, arg);
        else
            printf("*** argument to convert_poly_path too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[95]) == 0)
    {
        // argument "gpucurves"
        options->gpucurves = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[96]) == 0)
    {
        // argument "use_cgbn"
        options->use_cgbn = 1;
    }
    else if (strcmp(opt, OptionArray[97]) == 0)
    {
        // argument "use_gpuecm"
        options->use_gpuecm = 1;
    }
    else if (strcmp(opt, OptionArray[98]) == 0)
    {
        // argument "use_gpudev"
        options->use_gpudev = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[99]) == 0)
    {
        // argument "prefer_avxecm_stg2"
        options->prefer_avxecm_stg2 = 1;
        options->prefer_gmpecm_stg2 = 0;
    }
    else if (strcmp(opt, OptionArray[100]) == 0)
    {
        // argument "stoplt"
        options->stoplt = atoi(arg);
        options->check_stop_conditions = 1;
    }
    else if (strcmp(opt, OptionArray[101]) == 0)
    {
        // argument "stople"
        options->stople = atoi(arg);
        options->check_stop_conditions = 1;
    }
    else if (strcmp(opt, OptionArray[102]) == 0)
    {
        // argument "stopeq"
        options->stopeq = atoi(arg);
        options->check_stop_conditions = 1;
    }
    else if (strcmp(opt, OptionArray[103]) == 0)
    {
        // argument "stopgt"
        options->stopgt = atoi(arg);
        options->check_stop_conditions = 1;
    }
    else if (strcmp(opt, OptionArray[104]) == 0)
    {
        // argument "stopge"
        options->stopge = atoi(arg);
        options->check_stop_conditions = 1;
    }
    else if (strcmp(opt, OptionArray[105]) == 0)
    {
        // argument "stopbase"
        options->stopbase = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[106]) == 0)
    {
        // argument "stopprime"
        options->stopprime = 1;
    }
    else if (strcmp(opt, OptionArray[107]) == 0)
    {
        // argument "siqsSSidx"
        options->siqsSSidx = (uint32_t)atoi(arg);
    }
    else if (strcmp(opt, OptionArray[108]) == 0)
    {
        // argument "siqsSSalloc"
        options->siqsSSalloc = (uint32_t)atoi(arg);
    }
    else if (strcmp(opt, OptionArray[109]) == 0)
    {
        // argument "skipSNFScheck"
        options->skip_snfscheck = 1;
    }
    else if (strcmp(opt, OptionArray[110]) == 0)
    {
        // argument "OBASE"
        int b = atoi(arg);
        if ((b == 2) || (b == 8) || (b == 10) || (b == 16))
        {
            options->obase = b;
        }
        else
        {
            printf("*** argument obase must be either 2,8,10,or 16 ***\n");
            options->obase = 10;
        }
    }
    else if (strcmp(opt, OptionArray[111]) == 0)
    {
        // argument "minrels"
        options->minrels = (uint32_t)strtoul(arg, ptr, 10);
    }
    else if (strcmp(opt, OptionArray[112]) == 0)
    {
        // argument "stopk".  also sets strict, which includes
        // trial division and rho factors in this number (why shouldn't it?)
        options->stopk = atoi(arg);
        options->strict = 1;
    }
    else if (strcmp(opt, OptionArray[113]) == 0)
    {
        // argument "stop_strict"
        options->strict = 1;
    }
    else if (strcmp(opt, OptionArray[114]) == 0)
    {
        // terse
        options->terse_output = 1;
    }
    else if (strcmp(opt, OptionArray[115]) == 0)
    {
        // max_siqs
        options->max_siqs = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[116]) == 0)
    {
        // max_nfs
        options->max_nfs = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[117]) == 0)
    {
        // np1
        options->np1 = 1;
    }
    else if (strcmp(opt, OptionArray[118]) == 0)
    {
        // nps
        options->nps = 1;
    }
    else if (strcmp(opt, OptionArray[119]) == 0)
    {
        // npr
        options->npr = 1;
    }
    else if (strcmp(opt, OptionArray[120]) == 0)
    {
        // params_file
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->params_file, arg);
        else
            printf("*** argument to params_file too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[121]) == 0)
    {
        // poly_testsieve
        options->poly_testsieve = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[122]) == 0)
    {
        // poly_percent_max
        options->poly_percent_max = atoi(arg);
    }
     else if (strcmp(opt, OptionArray[123]) == 0)
    {
        // argument "td"
        options->td = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[124]) == 0)
    {
        // jsonlog
        if (strlen(arg) < MAXARGLEN)
            strcpy(options->jsonlog, arg);
        else
            printf("*** argument to jsonlog too long, ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[125]) == 0)
    {
        //argument "forceQLP"
        options->siqsForceQLP = 1;
    }
    else if (strcmp(opt, OptionArray[126]) == 0)
    {
        //argument "siqsMFBQ"
        // the exponent of the large prime bound such that residues larger than
        // lpb^siqsMFBQ are subjected to quad large prime factorization attempts
        sscanf(arg, "%lf", &options->siqsMFBQ);
    }
    else if (strcmp(opt, OptionArray[127]) == 0)
    {
        //argument "forceQLP"
        options->nfs_batch_3lp = 1;
    }
    else if (strcmp(opt, OptionArray[128]) == 0)
    {
        //argument "forceQLP"
        options->soe_analysis  = atoi(arg);
    }
    else if (strcmp(opt, OptionArray[129]) == 0)
    {
        //argument "keep_afb": bare flag enables; an explicit value
        //(e.g. keep_afb=0 in an ini file) is respected
        if (arg == NULL || strlen(arg) == 0)
            options->keep_afb = 1;
        else
            options->keep_afb = (atoi(arg) != 0);
    }
    else if (strcmp(opt, OptionArray[130]) == 0)
    {
        //argument "nfs_stage1_args"
        strcpy(options->nfs_stage1_args, arg);
    }
    else if (strcmp(opt, OptionArray[131]) == 0)
    {
        //argument "cuda_sieve": path to the cuda-sieve executable (bench).
        // giving one selects the cuda siever for NFS sieving.
        if (strlen(arg) < MAXARGLEN)
        {
            strcpy(options->cuda_sieve, arg);
        }
        else
        {
            printf("*** argument to cuda_sieve too long, ignoring ***\n");
        }
        }
    else if (strcmp(opt, OptionArray[133]) == 0)
    {
        // argument "siqsSPV"
        // the SPV small-prime bound: primes below this are not sieved
        options->siqsSPV = (uint32_t)strtoul(arg, NULL, 10);
    }
    else if (strcmp(opt, OptionArray[134]) == 0)
    {
        // argument "siqsMid": bucket | sparse
        if (strcmp(arg, "bucket") == 0) options->siqsMid = SIQS_MID_BUCKET;
        else if (strcmp(arg, "sparse") == 0) options->siqsMid = SIQS_MID_SPARSE;
        else printf("*** siqsMid must be bucket or sparse; ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[135]) == 0)
    {
        // argument "siqsLarge": bucket | direct
        if (strcmp(arg, "bucket") == 0) options->siqsLarge = SIQS_LARGE_BUCKET;
        else if (strcmp(arg, "direct") == 0) options->siqsLarge = SIQS_LARGE_DIRECT;
        else printf("*** siqsLarge must be bucket or direct; ignoring ***\n");
    }
    else if ((strcmp(opt, OptionArray[136]) == 0) || (strcmp(opt, OptionArray[137]) == 0))
    {
        // arguments "siqsKernel" / "siqsSparseKernel": bitloop | sink | creg | cmem
        uint32_t k = 0;
        if (strcmp(arg, "bitloop") == 0) k = SIQS_K_BITLOOP;
        else if (strcmp(arg, "sink") == 0) k = SIQS_K_SINK;
        else if (strcmp(arg, "creg") == 0) k = SIQS_K_CREG;
        else if (strcmp(arg, "cmem") == 0) k = SIQS_K_CMEM;
        else printf("*** %s must be bitloop, sink, creg or cmem; ignoring ***\n", opt);
        if (strcmp(opt, OptionArray[136]) == 0)
            options->siqsKernel = k;
        else
            options->siqsSparseKernel = k;
    }
    else if (strcmp(opt, OptionArray[138]) == 0)
    {
        // argument "siqsLPisa": scalar | avx2 | avx512
        if (strcmp(arg, "scalar") == 0) options->siqsLPisa = SIQS_ISA_SCALAR;
        else if (strcmp(arg, "avx2") == 0) options->siqsLPisa = SIQS_ISA_AVX2;
        else if (strcmp(arg, "avx512") == 0) options->siqsLPisa = SIQS_ISA_AVX512;
        else if (strcmp(arg, "sse41") == 0) options->siqsLPisa = SIQS_ISA_SSE41;
        else if (strcmp(arg, "neon") == 0) options->siqsLPisa = SIQS_ISA_NEON;
        else printf("*** siqsLPisa must be scalar, sse41, avx2, avx512 or neon; ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[139]) == 0)
    {
        // argument "noneon"
        options->noneon = 1;
    }
    else if (strcmp(opt, OptionArray[140]) == 0)
    {
        // argument "avxecm_rns_bits"
        options->avxecm_rns_bits = (int)strtol(arg, NULL, 10);
        if (options->avxecm_rns_bits < 0)
            options->avxecm_rns_bits = 0;
    }
    else if (strcmp(opt, OptionArray[141]) == 0)
    {
        // argument "avxecm_stg2": 0 pairing, 1 FFT continuation, 2 FFT
        // continuation with B2 chosen from the memory limit
        options->avxecm_stg2 = (int)strtol(arg, NULL, 10);
        if ((options->avxecm_stg2 < 0) || (options->avxecm_stg2 > 2))
        {
            printf("*** avxecm_stg2 must be 0 (pairing), 1 (FFT) or 2 (FFT, auto B2); ignoring ***\n");
            options->avxecm_stg2 = -1;
        }
    }
    else if (strcmp(opt, OptionArray[142]) == 0)
    {
        // argument "avxecm_stg2mem": MB per thread
        options->avxecm_stg2mem = strtod(arg, NULL);
        if (!(options->avxecm_stg2mem > 0))
            options->avxecm_stg2mem = -1;
    }
    else if (strcmp(opt, OptionArray[143]) == 0)
    {
        // argument "avxecm_bs": Brent-Suyama polynomial for the FFT stage 2:
        // "0"/"1" off, "S" or "pS" x^S, "dS" Dickson D_S(x, -1) (stored as -S),
        // "auto" chosen by the stage-2 cost model (stored as 64, the value of
        // AVXECM_BS_AUTO; not given: 65, auto with -avxecm_stg2 2, else off)
        int sgn = 1, v;
        const char *q = arg;
        if ((*q == 'a') || (*q == 'A'))
        {
            options->avxecm_bs = 64;
            return;
        }
        if ((*q == 'd') || (*q == 'D')) { sgn = -1; q++; }
        else if ((*q == 'p') || (*q == 'P')) q++;
        v = (int)strtol(q, NULL, 10);
        if ((v < 0) || (v > 32))
        {
            printf("*** avxecm_bs: degree must be 0..32; ignoring ***\n");
            v = 0;
        }
        options->avxecm_bs = (v <= 1) ? 0 : sgn * v;
    }
    else if (strcmp(opt, OptionArray[144]) == 0)
    {
        // argument "avxecm_curve": 0 Suyama, 1 Edwards family (iv) on the
        // x-only arithmetic, 2 the same curves with the Edwards stage 1
        options->avxecm_curve = (int)strtol(arg, NULL, 10);
        if ((options->avxecm_curve < 0) || (options->avxecm_curve > 2))
        {
            printf("*** avxecm_curve must be 0 (Suyama), 1 or 2 (Edwards family (iv)); ignoring ***\n");
            options->avxecm_curve = -1;
        }
    }
    else if (strcmp(opt, OptionArray[145]) == 0)
    {
        // argument "keeppoly": how many of the best-ranked SNFS polynomials
        // to keep, print and test sieve
        options->keeppoly = (int)strtol(arg, NULL, 10);
        if (options->keeppoly < 1)
        {
            printf("*** keeppoly must be at least 1; using 3 ***\n");
            options->keeppoly = 3;
        }
    }
    else if (strcmp(opt, OptionArray[146]) == 0)
    {
        // argument "mindegree": SNFS polys below this degree are discarded
        options->mindegree = (int)strtol(arg, NULL, 10);
        if ((options->mindegree < 2) || (options->mindegree > 8))
        {
            printf("*** mindegree must be 2..8; ignoring ***\n");
            options->mindegree = 0;
        }
    }
    else if (strcmp(opt, OptionArray[148]) == 0)
    {
        // argument "bayes_prior": factor-size prior of -plan bayesian
        if (strcmp(arg, "random") == 0)
            options->bayes_prior = 0;
        else if (strcmp(arg, "hard") == 0)
            options->bayes_prior = 1;
        else
            printf("*** bayes_prior must be random or hard; ignoring ***\n");
    }
    else if (strcmp(opt, OptionArray[149]) == 0)
    {
        // argument "avxecm_eds": the EDS stage 2 continuation (the default)
        options->avxecm_eds = 1;
    }
    else if (strcmp(opt, OptionArray[150]) == 0)
    {
        // argument "avxecm_fft": the FFT stage 2 continuation instead
        options->avxecm_eds = 0;
    }
    else if (strcmp(opt, OptionArray[151]) == 0)
    {
        // argument "novecppm1": GMP-ECM P-1 instead of the vectorized P+/-1
        options->novecppm1 = 1;
    }
    else if (strcmp(opt, OptionArray[154]) == 0)
    {
        // argument "novecrho": the serial rho instead of the vectorized one
        options->novecrho = 1;
    }
    else if (strcmp(opt, OptionArray[155]) == 0)
    {
        char *end;
        errno = 0;
        long value = strtol(arg, &end, 10);
        if (arg == end || *end != '\0' || errno == ERANGE ||
            value < 0 || value > INT_MAX)
        {
            printf("*** lindep_poly_search must be a non-negative integer; using 0 ***\n");
            options->lindep_poly_search = 0;
        }
        else
        {
            options->lindep_poly_search = (int)value;
        }
    }
    else if (strcmp(opt, OptionArray[152]) == 0)
    {
        // argument "vecppm1_stg2": vectorized P+/-1 lanes that run stage 2
        options->vecppm1_stg2 = (int)strtol(arg, NULL, 10);
        if ((options->vecppm1_stg2 < 0) || (options->vecppm1_stg2 > 8))
        {
            printf("*** vecppm1_stg2 must be 0..8; ignoring ***\n");
            options->vecppm1_stg2 = -1;
        }
    }
    else if (strcmp(opt, OptionArray[153]) == 0)
    {
        // argument "vecppm1_fft": vectorized P+/-1 FFT stage 2 mode
        options->vecppm1_fft = (int)strtol(arg, NULL, 10);
        if ((options->vecppm1_fft < 0) || (options->vecppm1_fft > 2))
        {
            printf("*** vecppm1_fft must be 0..2; ignoring ***\n");
            options->vecppm1_fft = -1;
        }
    }
    else if (strcmp(opt, OptionArray[147]) == 0)
    {
        // argument "maxdegree": SNFS polys above this degree are discarded
        options->maxdegree = (int)strtol(arg, NULL, 10);
        if ((options->maxdegree < 2) || (options->maxdegree > 8))
        {
            printf("*** maxdegree must be 2..8; ignoring ***\n");
            options->maxdegree = 0;
        }
    }
    else if (strcmp(opt, OptionArray[132]) == 0)
    {
        //argument "cuda_dev": comma separated CUDA device indices, e.g. 0,1
        // only digits and single commas between numbers are accepted.
        size_t k, len = strlen(arg);
        int ok = (len > 0 && len < MAXARGLEN);

        for (k = 0; ok && k < len; k++)
        {
            if (arg[k] == ',')
            {
                if (k == 0 || k == len - 1 || arg[k - 1] == ',') ok = 0;
            }
            else if (!isdigit((unsigned char)arg[k])) ok = 0;
        }

        if (ok)
        {
            strcpy(options->cuda_dev, arg);
        }
        else
        {
            printf("*** argument to cuda_dev must look like 0 or 0,1 ; ignoring ***\n");
        }
        }
    else
    {
        int i;

        printf("invalid option %s\n", opt);
        printf("supported options are: ");
        for (i = 0; i < NUMOPTIONS; i++)
        {
            if (i % 5 == 0) printf("\n");
            printf("%s ", options->OptionArray[i]);
        }
        exit(0);
    }

    return;
}

// ========================================================================
// modify this function to handle assign a default value to each 
// member of the options_t structure, if desired.
// ========================================================================
options_t* initOpt(void)
{
    options_t* options = (options_t*)malloc(sizeof(options_t));
    int i;

    for (i = 0; i < NUMOPTIONS; i++)
    {
        strcpy(options->OptionArray[i], OptionArray[i]);
        strcpy(options->OptionHelp[i], OptionHelp[i]);
        strcpy(options->LongOptionAliases[i], LongOptionAliases[i]);
        options->needsArg[i] = needsArg[i];
    }

    // ========================================================================
    // define how many required and optional arguments there are
    options->numArguments = 1;
    options->numRequired = 0;
    // ========================================================================


    // ========================================================================
    // default values assigned to optional arguments here
    options->inputExpr = (char*)malloc(MAXARGLEN * sizeof(char));
    strcpy(options->inputExpr, "");
    // ========================================================================


    // ========================================================================
    // default values assigned to switches here:
    
    // general options
    options->yafu_idle = 0;
    strcpy(options->factorlog, "factor.log");
    strcpy(options->batchfile, "");
    strcpy(options->sessionlog, "session.log");
    strcpy(options->scriptfile, "");
    options->num_tune_info = 0;
    options->tune_info = (char**)xmalloc(1 * sizeof(char*));
    options->rand_seed = 0;
    options->threads = 1;
    options->verbosity = 0;
    options->vproc = 0;
    strcpy(options->expr, "");
    options->repeat = 0;
    options->no_clk_test = 1;
    options->json_pretty = 0;
    options->obase = 10;
    options->terse_output = 0;

    // autofact options
    options->no_ecm = 0;
    options->pretest_ratio = 4.0 / 13.0;
    options->xover = 95;
    options->qs_snfs_xover = 95;
    options->one_factor = 0;
    strcpy(options->opfile, "");
    strcpy(options->offile, "");
    strcpy(options->oufile, "");
    strcpy(options->fact_plan, "normal");
    options->pretest = 0;
    options->want_output_expr = 1;
    options->num_tune_info = 0;
    options->stopbase = 10;
    options->stopeq = -1;
    options->stople = -1;
    options->stoplt = -1;
    options->stopge = -1;
    options->stopgt = -1;
    options->stopk = -1;
    options->strict = 0;
    options->stopprime = 0;
    options->check_stop_conditions = 0;
    options->max_siqs = -1;
    options->max_nfs = -1;
    
    // nfs options
    strcpy(options->nfs_outfile, "nfs.dat");
    options->alg_side = 0;
    options->rat_side = 0;
    options->nfs_timeout = 1u << 31;
    strcpy(options->nfs_jobfile, "nfs.job");
    strcpy(options->params_file, "");
    options->sieveQstart = 0;
    options->sieveQstop = 0;
    options->polystart = 0;
    options->polystop = 0;
    options->nc = 0;
    options->nc1 = 0;
    options->nc2 = 0;
    options->nc3 = 0;
    options->ncr = 0;
    options->np1 = 0;
    options->nps = 0;
    options->npr = 0;
    options->lathreads = 1;
    options->filt_bump = 5;
    options->force_gnfs = 0;
    options->cadoMsieve = 0;
    strcpy(options->cado_dir, "");
    strcpy(options->convert_poly_path, "");
    options->snfs_testsieve_threshold = 160;
    strcpy(options->testsieve, "");
    strcpy(options->poly_method, "avg");
    options->nfs_resume = 0;
    options->poly_batch = 5000;
    options->ggnfs_siever = 0;
#if defined(_WIN64)
    strcpy(options->ggnfs_dir, ".\\");
#elif defined(WIN32)
    strcpy(options->ggnfs_dir, ".\\");
#else
    strcpy(options->ggnfs_dir, "./");
#endif
    options->skip_snfscheck = 0;
    options->minrels = 0;
    options->td = 0;
    options->poly_percent_max = 8;
    options->poly_testsieve = 390;
    options->nfs_batch_3lp = 0;
    options->keep_afb = 0;
    strcpy(options->nfs_stage1_args, "");
    strcpy(options->cuda_sieve, "");
    strcpy(options->cuda_dev, "");

    // prime finding options
    options->soe_blocksize = 32768;
    options->aprcl_p = 500;
    options->aprcl_d = 200;
    options->num_prp_witnesses = 1;
    options->pfile = 0;
    options->pscreen = 0;
    options->soe_analysis = 1;

    // siqs options
    strcpy(options->qssave, "siqs.dat");
    options->siqsB = 0;
    options->siqsTF = 0;
    options->siqsR = 0;
    options->siqsT = 0;
    options->siqsNB = 0;
    options->siqsM = 0;
    options->siqsForceDLP = 0;
    options->siqsTFSm = 0;
    options->siqsSPV = 0;
    options->siqsMid = 0;
    options->siqsLarge = 0;
    options->siqsKernel = 0;
    options->siqsSparseKernel = 0;
    options->siqsLPisa = 0;
    options->noneon = 0;
    options->avxecm_rns_bits = -1;
    options->avxecm_stg2 = -1;
    options->avxecm_stg2mem = -1;
    options->avxecm_bs = 65;            // not given (AVXECM_BS_DEFAULT)
    options->avxecm_curve = -1;
    options->avxecm_eds = -1;           // not given: fobj default (EDS)
    options->novecppm1 = 0;
    options->novecrho = 0;
    options->vecppm1_stg2 = -1;         // not given: fobj default
    options->vecppm1_fft = -1;          // not given: fobj default
    options->keeppoly = 3;
    options->degree = 0;
    options->mindegree = 0;
    options->maxdegree = 0;
    options->bayes_prior = 0;
    options->lindep_poly_search = 0;
    options->siqsNobat = 0;
    options->siqsSSidx = 0;
    options->siqsSSalloc = 12;
    options->siqsForceTLP = 0;
    options->siqsForceQLP = 0;
    options->siqsLPB = 0;
    // 0 = not given: SIQS uses its parameter tables / defaults
    options->siqsMFBD = 0.0;
    options->siqsMFBT = 0.0;
    options->siqsMFBQ = 3.3;
    options->siqsBDiv = 3.0;
    // larger batches of relations in TLP are more efficient
    // to run in the batch GCD:
    // 100k: 11314 rels/sec 
    // 500k: 19230 rels/sec
    // 1000k: 25784 rels/sec
    // but there are a couple tradeoffs.  One, the GCD uses
    // more memory and two, it both takes longer to gather
    // the batch and the processing takes longer.  These two
    // issues can significantly extend runtimes toward the
    // end of a factorization when not many more relations are
    // needed and when the cycle formation rate is very high.
    // so we start this out fairly high and gradually decrease it.
    options->siqsBT = 1000000;
    options->no_opt = 0;
    options->inmem_cutoff = 70;

    // ecm options
    strcpy(options->ecm_path, "");
    options->work = 0;
    options->sigma = 0;
    // if we can use AVX-ECM (AVX-512 or AVX2 builds), do so, and save B1 checkpoints.
#if defined(USE_AVX512F) || defined(USE_AVX2)
    options->prefer_gmpecm = 0;
    options->prefer_gmpecm_stg2 = 0;
    options->saveB1 = 0;
    options->ext_ecm_xover = 300000000;
#else
    options->prefer_gmpecm = 1;
    options->prefer_gmpecm_stg2 = 1;
    options->saveB1 = 0;
    options->ext_ecm_xover = 48000;
#endif
    options->prefer_avxecm_stg2 = 0;
    options->avxecm_curve = 2;  // Edwards parameterization
    options->B1pm1 = 100000;
    options->B1pp1 = 20000;
    options->B1ecm = 11000;
    options->rhomax = 1000;
    options->B2pm1 = 0;
    options->B2pp1 = 0;
    options->B2ecm = 0;
    options->fermat_max = 1000000;
    strcpy(options->vpp1_work_file, "pp1_work.ini");
    strcpy(options->vpm1_work_file, "pm1_work.ini");
    strcpy(options->resume_file, "");
    strcpy(options->jsonlog, "factor.json");
    
    // ========================================================================
    return options;
}


// ========================================================================
// this function should not need to be changed
// ========================================================================
int processOpts(int argc, char** argv, options_t* options)
{
    // this function takes the command line arguments and returns
    // an options_t, which will have any valid options specified
    // on the command line filled in.  Return the number of options
    // processed.
    int i, j, k = 0, valid, longswitch = 0;
    char optbuf[MAXOPTIONLEN];
    char argbuf[MAXARGLEN];
    int numOpt = 0;

    //argument loop
    i = 1;
    while (i < argc)
    {
        longswitch = 0;

        // read in the option
        if ((strlen(argv[i]) > 1) && (argv[i][0] == '-') && (argv[i][1] == '-'))
        {
            longswitch = 1;
        }
        else if (argv[i][0] == '-')
        {
            longswitch = 0;
        }
        else
        {
            if (numOpt >= (options->numArguments))
            {
                printf("Too many inputs\n\n");
                printUsage(options);
                exit(0);
            }
            else
            {
                // process argument
                applyArg(argv[i], numOpt, options);
                numOpt++;
                i++;
                continue;
            }
        }

        if (numOpt < options->numRequired)
        {
            if (options->numRequired == 1)
            {
                printf("Missing %d required argument \n\n", options->numRequired);
            }
            else
            {
                printf("Missing %d required arguments \n\n", options->numRequired);
            }
            printUsage(options);
            exit(0);
        }

        // check if the options is valid
        valid = 0;
        if (longswitch)
        {
            for (j = 0; j < NUMOPTIONS; j++)
            {
                if (strncmp(options->LongOptionAliases[j], &argv[i][2], MAXOPTIONLEN) == 0)
                {
                    valid = 1;
                    strncpy(optbuf, options->OptionArray[j], MAXOPTIONLEN - 1);
                    optbuf[MAXOPTIONLEN - 1] = '\0';
                    break;
                }
            }
        }
        else
        {
            for (j = 0; j < NUMOPTIONS; j++)
            {
                if (strncmp(options->OptionArray[j], &argv[i][1], MAXOPTIONLEN) == 0)
                {
                    valid = 1;
                    strncpy(optbuf, &argv[i][1], MAXOPTIONLEN - 1);
                    optbuf[MAXOPTIONLEN - 1] = '\0';
                    break;
                }
            }
        }

        if (valid == 0)
        {
            printUsage(options);
            exit(0);
        }

        //check to see if this option requires an argument
        if (options->needsArg[j] == 1)
        {
            i++;
            if ((i == argc) || argv[i][0] == '-')
            {
                printf("argument expected for %s%s\n\n", longswitch ? "--" : "-", optbuf);
                printUsage(options);
                exit(0);
            }
            strncpy(argbuf, argv[i], MAXARGLEN - 1);
            argbuf[MAXARGLEN - 1] = '\0';

            //now apply -option argument
            applyOpt(optbuf, argbuf, options);
            k++;
        }
        else if (options->needsArg[j] == 2)
        {
            // check to see if an argument was supplied
            if (((i + 1) == argc) || argv[i + 1][0] == '-')
            {
                // no option supplied.  use default option
                applyOpt(optbuf, NULL, options);
                k++;
            }
            else
            {
                i++;
                // an option was supplied, pass it on
                strncpy(argbuf, argv[i], MAXARGLEN - 1);
                argbuf[MAXARGLEN - 1] = '\0';

                //now apply -option argument
                applyOpt(optbuf, argbuf, options);
                k++;
            }
        }
        else
        {
            //apply -option
            //now apply -option argument
            applyOpt(optbuf, NULL, options);
            k++;
        }
        i++;
    }

    if (numOpt < options->numRequired)
    {
        if (options->numRequired == 1)
        {
            printf("Missing %d required argument \n\n", options->numRequired);
        }
        else
        {
            printf("Missing %d required arguments \n\n", options->numRequired);
        }
        printUsage(options);
        exit(0);
    }

    return k;
}

// ========================================================================
// this function should not need to be changed:
// edit OptionHelp and usageHelp strings.
// ========================================================================
void printUsage(options_t* options)
{
    int j;
    printf("Usage: %s\n", usageHelp);
    printf("supported options are: \n");
    for (j = 0; j < NUMOPTIONS; j++)
    {
        int n;
        if (strlen(options->LongOptionAliases[j]) > 0)
        {
            if (options->needsArg[j])
            {
                n = printf("%s <value>",
                    options->OptionArray[j]);
                for (; n < MAXOPTIONLEN + 8; n++)
                    printf(" ");
                printf(": %s (alias --%s)\n",
                    options->OptionHelp[j],
                    options->LongOptionAliases[j]);
            }
            else
            {
                n = printf("%s        ",
                    options->OptionArray[j]);
                for (; n < MAXOPTIONLEN + 8; n++)
                    printf(" ");
                printf(": %s (alias --%s)\n",
                    options->OptionHelp[j],
                    options->LongOptionAliases[j]);
            }
        }
        else
        {
            if (options->needsArg[j])
            {
                n = printf("%s <value>",
                    options->OptionArray[j]);
                for (; n < MAXOPTIONLEN + 8; n++)
                    printf(" ");
                printf(": %s\n", options->OptionHelp[j]);
            }
            else
            {
                n = printf("%s        ",
                    options->OptionArray[j]);
                for (; n < MAXOPTIONLEN + 8; n++)
                    printf(" ");
                printf(": %s\n", options->OptionHelp[j]);
            }
        }
    }
    return;
}

// ========================================================================
// this function should not need to be changed:
// parse options from a .ini (or other) file.
// ========================================================================
int readINI(const char* filename, options_t* options)
{
    FILE* doc;
    char* str;
    char* key;
    char* value;
    int len;

    doc = fopen(filename, "r");

    if (doc == NULL)
    {
        printf("warning: could not open %s, no options parsed\n", filename);
        return 0;
    }

    str = (char*)calloc(1024, sizeof(char));
    strcpy(str, "");
    while (fgets(str, 1024, doc) != NULL)
    {
        //if first character is a % sign, skip this line.
        if (str[0] == '%')
            continue;

        //if first character is a blank, skip this line.
        if (str[0] == ' ')
            continue;

        //if last character of line is newline, remove it
        len = (int)strlen(str); 
        while (len > 0)
        {
            if (str[len - 1] == 10)
                str[len - 1] = '\0';
            else if (str[len - 1] == 13)
                str[len - 1] = '\0';
            else
                break;
            len = (int)strlen(str);
        }

        //if line is now blank, skip it.
        if (strlen(str) == 0)
            continue;

        //read keyword by looking for an equal sign
        key = strtok(str, "=");

        if (key == NULL)
        {
            // no longer insist on having an argument
            key = str;
            value = NULL;
        }
        else
        {
            //read value
            value = strtok((char*)0, "=");
        }

        //apply the option... same routine command line options use
        applyOpt(key, value, options);
    }

    fclose(doc);
    free(str);

    return 1;
}
