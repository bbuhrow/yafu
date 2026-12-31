/*----------------------------------------------------------------------
This source distribution is placed in the public domain by its author,
Ben Buhrow. You may use it for any purpose, free of charge,
without having to notify anyone. I disclaim any responsibility for any
errors.

Optionally, please be nice and tell me if you find this source to be
useful. Again optionally, if you add to the functionality present here
please consider making those additions public too, so that others may 
benefit from your work.	

Some parts of the code (and also this header), included in this 
distribution have been reused from other sources. In particular I 
have benefitted greatly from the work of Jason Papadopoulos's msieve @ 
www.boo.net/~jasonp, Scott Contini's mpqs implementation, and Tom St. 
Denis Tom's Fast Math library.  Many thanks to their kind donation of 
code to the public domain.
       				   --bbuhrow@gmail.com 11/24/09
----------------------------------------------------------------------*/

#ifndef _FACTOR_H_
#define _FACTOR_H_

#include "arith.h"
#include "ytools.h"
#include "monty.h"
#include "gmp.h"
#include "msieve_common.h"

#ifdef __MINGW32__
#include <Windows.h>
#endif

#define GSTR_MAXSIZE 1024
#define NUM_ECM_LEVELS 12

#include "ecm_prob.h"

#include "siqs_strategy.h"

//#define NO_ZLIB

#if defined( _MSC_VER )

#define USE_NFS
#define MySleep(x) Sleep((x))

#else

//#if __GNUC__ < 14
//
//#include <unistd.h> // usleep
////sleep in milliseconds
//#define MySleep(x) usleep((x)*1000)	
//
//#else

#define MySleep(x) portable_sleep(x)

//#endif

#endif

// these are similar to things msieve defines.  Differences:
// the factor type contains more info about how the factor
// was found and the list is not fixed size.

typedef struct
{
    mpz_t factor;
    int count;
    int type;               // primality type (PRIME, PRP, COMPOSITE)

    // new parameters to support returning factors
    // from avx-ecm.  In general I think it makes sense
    // to have this structure contain information not
    // only about the factor itself but how it was found.
    int method;             // factorization method used
    uint32_t curve_num;     // curve found
    uint64_t sigma;         // sigma value
    int tid;                // thread found
    int vid;                // vector position found
} yfactor_t;

typedef struct
{
    mpz_t N;                    // the input that we are going to track factors of
    yfactor_t* factors;         // the factors.
    int num_factors;            // # of unique factors
    int alloc_factors;          // # of allocated unique factors
    int total_factors;          // # of all factors
    char* factorization_str;    // a string with the full known factorization
    int str_alloc;              // allocated length of the factorization string

    // the primitude of factors can be proven by aprcl: these
    // determine when and what is displayed while proving.
    int aprcl_prove_cutoff;
    int aprcl_display_cutoff;
} yfactor_list_t;


/* structure encapsulating the savefile used in a factorization */
typedef struct {

#if defined(WIN32) || defined(_WIN64)
    HANDLE file_handle;
    uint32_t read_size;
    uint32_t eof;
#else
    FILE* fp;
#endif
    char* name;
    char* buf;
    uint32_t buf_off;
} qs_savefile_t;


/*--------------DECLARATIONS FOR MANAGING FACTORS FOUND  and factor I/O -----------------*/

typedef struct
{
	mpz_t gmp_n;
	mpz_t gmp_f;
	uint64_t B1;
	uint64_t B2;
	int stg2_is_default;
	double ttime;
	uint32_t base;				// we compute base^B1
    char vpm1_work_file[256];
    mpz_t vecn[8];
    int vecnum;
    char resume_file[256];

    // pollard_loop on AVX512: the vectorized P+/-1 (8 P+1 bases, about
    // half of them P-1 tests for any factor) in place of GMP-ECM's P-1
    int use_vecppm1;
    // the last pollard_loop run, for the work model (ecmprob_ppm1_work):
    // bounds covered, sides tested (1 P-1, 2 P+/-1), stage 1 / stage 2
    // coverage of a side; last_valid = 0 if nothing ran (trivial or prp input)
    double last_B1, last_B2, last_c1, last_c2;
    int last_sides, last_valid;
    int vec_stg2_lanes;         // lanes that run GMP-ECM P+1 stage 2
    int vec_stg2_fft;           // vectorized FFT stage 2 (all 8 lanes):
                                // 0 off (GMP-ECM per lane), 1 FFT, 2 FFT
                                // with B2 from the memory limit

	// fit parameters to compute time_per_curve as a function of B1
	double pm1_exponent;
	double pm1_multiplier;
	double pm1_tune_freq;
} pm1_obj_t;

typedef struct
{
	mpz_t gmp_n;
	mpz_t gmp_f;
	uint64_t B1;
	uint64_t B2;
	int stg2_is_default;
	double ttime;
	uint32_t base;				// we compute base^B1
	uint32_t numbases;
    char vpp1_work_file[256];
    mpz_t vecn[8];
    int vecnum;
    char resume_file[256];

	// fit parameters to compute time_per_curve as a function of B1
	double pp1_exponent;
	double pp1_multiplier;
	double pp1_tune_freq;

    // RNG state for picking bases
    uint64_t lcg_state;

} pp1_obj_t;

// built-in AVX-ECM RNS crossover (bits), the default of ecm_obj.avx_rns_bits
// (option avxecm_rns_bits; ecmtune() measures it for a machine): ecmtune() on
// Rocket Lake gave 1169 bits (IFMA), 1489 bits (AVX-512F code without IFMA)
// and 1537 bits (AVX2 code).
#if defined(USE_AVX512F) && defined(IFMA)
#define AVXECM_RNS_BITS_DEFAULT 1200
#elif defined(USE_AVX512F)
#define AVXECM_RNS_BITS_DEFAULT 1500
#elif defined(USE_AVX2)
#define AVXECM_RNS_BITS_DEFAULT 1550
#else
#define AVXECM_RNS_BITS_DEFAULT 0
#endif

// AVX-ECM stage 2 defaults: FFT continuation off (pairing, B2 = 100*B1)
// until it has been validated more widely; memory limit per thread (MB)
#define AVXECM_STG2_FFT_DEFAULT 2
#define AVXECM_STG2_MEM_DEFAULT 256

// AVX-ECM curve family: 0 Suyama (Montgomery), 1 a = -1 twisted Edwards
// family (iv) of Gelin-Kleinjung-Lenstra on the x-only arithmetic, 2 the
// same curves with the Edwards stage 1 (AVXECM_CURVE_* in avx_ecm.h).
// Default 2: stage 1 1.16-1.29x faster than PRAC and ~6.5% more finds per
// curve than Suyama's (arith/avxecm_edwards_plan.md, parts C and F); with
// it, -sigma s means the family (iv) multiples m = s, s+1, ...
#define AVXECM_CURVE_DEFAULT 2

typedef struct
{
	mpz_t gmp_n;
	mpz_t gmp_f;

    int save_b1;
    int prefer_gmpecm;
    int prefer_gmpecm_stg2;
    int prefer_avxecm_stg2;
    int avx_rns_bits;       // AVX-ECM: RNS arithmetic for inputs >= this many bits (0 = never)
    int avx_stg2_fft;       // AVX-ECM stage 2: 1 FFT continuation, 0 pairing
    double avx_stg2_mem;    // AVX-ECM FFT stage 2: MB per thread
    int avx_stg2_bs;        // AVX-ECM FFT stage 2 Brent-Suyama: 0 off, S > 1 x^S, S < -1 Dickson D_|S|
    int avx_stg2_eds;       // AVX-ECM stage 2 continuation (avx_stg2_fft > 0): 1 EDS (default), 0 FFT
    int avx_curve;          // AVX-ECM curves: 0 Suyama, 1/2 Edwards family (iv), x-only / Edwards stage 1
	char ecm_path[1024];
	int use_external;
	uint64_t B1;
	uint64_t B2;
	int stg2_is_default;
	int curves_run;
	uint32_t num_curves;
	uint64_t sigma;				//sigma value of successful curve
	uint32_t num_factors;			//number of factors found in this method
	double ttime;
	uint64_t ecm_ext_xover;
    int bail_on_factor;
    enum ecm_exit_cond_e exit_cond;              // exit condition
    int gpucurves;
    int use_gpudev;
    int use_gpuecm;
    int use_cgbn;

    // record curves run at particular b1/b2/param values
    // (param_rec: ECMPROB_FAM_*; curve_b2_rec: the covered B2)
    int num_records;
    uint64_t *curve_b1_rec;
    uint64_t *curve_b2_rec;
    int *param_rec;
    int *num_rec;

    // expected finds of a d-digit factor from all curves run so far,
    // d = ECMPROB_DMIN .. ECMPROB_DMAX (ecm_prob.h); the chance that a
    // d-digit factor was missed is exp(-twork[d - ECMPROB_DMIN])
    double twork[ECMPROB_NDIG];

    // the same for the P-1 / P+1 runs (ecmprob_ppm1_work, the elementwise
    // maximum over the runs: one run at B1 contains every smaller one).  Kept
    // apart from twork so the t-level stays ECM's; -plan bayesian adds the two.
    double pm1work[ECMPROB_NDIG];

    // the same at the standard t-levels 15, 20, .. 70 (ecm_levels[])
    double tlevels[NUM_ECM_LEVELS];

    // the t-level of the completed work (ecmprob_work_tlevel)
    double total_work;

    // the curve parameters of the last AVX-ECM run (set by vec_ecm_main)
    ecm_curve_param_t last_cp;

	// fit parameters to compute time_per_curve as a function of B1
	double ecm_exponent;
	double ecm_multiplier;
    double ecm_tune_freq;

    uint32_t rand_seed1;
    uint32_t rand_seed2;

    // RNG state for each thread
    uint64_t *lcg_state;

} ecm_obj_t;

typedef struct
{
	mpz_t gmp_n;
	mpz_t gmp_f;
	uint32_t iterations;
	uint32_t num_poly;
	uint32_t *polynomials;
	uint32_t curr_poly;			//current polynomial in the list of polynomials
	double ttime;

	// brent_loop on AVX2 / AVX-512 builds: run 8 polynomials at once, one
	// per vector lane (factor/vecrho.c), in place of the serial mbrent loop
	int use_vecrho;

} rho_obj_t;

typedef struct
{
	mpz_t gmp_n;
	mpz_t gmp_f;
	uint32_t limit;				//trial div limit
	uint32_t fmtlimit;			//fermat max iterations
	uint32_t num_factors;			//number of factors found in this method
	double ttime;
	int print;

} div_obj_t;

typedef struct
{
	mpz_t gmp_n;
	mpz_t gmp_f;
	uint32_t num_factors;			//number of factors found in this method
	double ttime;

} squfof_obj_t;

typedef struct
{
    mpz_t gmp_n;
    char* savefile_name;
    char* flogname;
    savefile_t savefile;		//savefile object
    FILE* logfile;
    char siqs_savefile[1024];

    double qs_exponent;
    double qs_multiplier;
    double qs_tune_freq;
    int no_small_cutoff_opt;	//1 is true - perform no optimization.  0 = optimize.

    // siqs parameters to override defaults
    uint32_t gbl_override_B;			//override the # of factor base primes
    uint32_t gbl_override_small_cutoff;			//override the tf_small_cutoff value
    uint32_t gbl_override_spv_limit;	//override the SPV small-prime bound
    uint32_t gbl_override_tf;			//extra reduction of the TF bound by X bits
    uint32_t gbl_override_time;		//stop after this many seconds
    uint32_t gbl_override_rel;		//stop after collecting this many relations
    uint32_t gbl_override_blocks;		//override the # of blocks used
    uint32_t gbl_override_lpmult;		//override the large prime multiplier
    uint32_t gbl_override_ssidx;
    uint32_t gbl_override_ssalloc;
    float gbl_override_bdiv;        // override the lpmax divider for batch GCD
    uint32_t gbl_btarget;             // the target number of batch relations
    uint32_t gbl_override_lpb;		// override the large prime bound (specified in bits)
    double gbl_override_mfbq;		// override the mfbq exponent
    double gbl_override_mfbt;		// override the mfbt exponent
    double gbl_override_mfbd;		// override the mfbd exponent
    uint32_t gbl_override_3lp_bat;    // don't do 3lp batch factoring (default is do_batch)
    uint32_t inmem_cutoff;          // below X digits, don't use savefile
    int gbl_force_DLP;
    int gbl_force_TLP;
    int gbl_force_QLP;

    // large-prime sieve strategy overrides (SIQS_STRAT_AUTO = 0 = choose
    // automatically); see the SIQS_MID_* / SIQS_LARGE_* / SIQS_K_* values
    uint32_t gbl_siqs_mid;          // [med_B, large_B): buckets or sparse sieve
    uint32_t gbl_siqs_large;        // [large_B, B): buckets or direct sieve
    uint32_t gbl_siqs_kernel;       // direct sieve scatter kernel
    uint32_t gbl_siqs_sparse_kernel;// sparse sieve / tdiv_large kernel
    uint32_t gbl_siqs_lp_isa;       // ISA of those kernels (SIQS_ISA_*)

    // tuned parameter table written by siqstune(); when present, SIQS takes
    // its parameters from it (interpolated by input size) for every option
    // not set on the command line, else from the built-in table
    char siqs_params_file[1024];    // "" = don't use one
    int no_tuned_params;            // 1 = ignore siqs_params_file

    // measurement taps for siqstune(): relation counts (fulls, partials) and
    // elapsed time at the first status update after tune_warmup seconds, and
    // when sieving stopped.  tune_warmup = 0 disables them.
    double tune_warmup;
    double tune_t_warm, tune_t_end;
    uint32_t tune_full_warm, tune_partial_warm;
    uint32_t tune_full_end, tune_partial_end;
    uint32_t tune_needed;           // relations needed (B + extra) for this input

    int gbl_override_B_flag;
    int gbl_override_small_cutoff_flag;
    int gbl_override_spv_limit_flag;
    int gbl_override_tf_flag;
    int gbl_override_time_flag;
    int gbl_override_rel_flag;
    int gbl_override_blocks_flag;
    int gbl_override_lpmult_flag;
    int gbl_override_bdiv_flag;
    int gbl_override_ssidx_flag;
    int gbl_override_ssalloc_flag;

    uint32_t num_factors;			//number of factors found in this method
    uint32_t flags;				//each bit corresponds to a location in the 
                                //flags enum
    double rels_per_sec;
    double qs_time;
    double total_time;

    // configurable options
    int VFLAG;
    int THREADS;
    int LOGFLAG;
    int LATHREADS;
    int NUM_WITNESSES;

    // computer info
    double MEAS_CPU_FREQUENCY;
    char CPU_ID_STR[80];
    int HAS_SSE2;
    int HAS_SSE41;
    int HAS_AVX;
    int HAS_AVX2;
    int L1CACHE;
    int L2CACHE;
    int L3CACHE;
    uint32_t cache_size2;
    uint32_t num_threads;

    uint32_t seed1;
    uint32_t seed2;
    uint64_t lcg_state;

    uint32_t bits;
    uint32_t digits;

} qs_obj_t;

typedef struct
{
	mpz_t gmp_n;            // the number to factor by NFS
    mpz_t snfs_fullinput;   // cofactor supplied to snfs function
	int snfs; // if this is a snfs job
	int gnfs; // user wants gnfs
	
	int pref_degree;
	int alt_degree;

    char params_file[GSTR_MAXSIZE];
	char ggnfs_dir[GSTR_MAXSIZE];
	uint32_t siever;
	int sq_side;
	uint32_t startq;
	uint32_t rangeq;
	uint32_t polystart;
	uint32_t polyrange;
    int np1;
    int nps;
    int npr;
	double filter_min_rels_nudge;
	char outputfile[GSTR_MAXSIZE];
	char logfile[GSTR_MAXSIZE];
	char fbfile[GSTR_MAXSIZE];
	uint32_t timeout;
	char job_infile[GSTR_MAXSIZE];
	int poly_option;
	int restart_flag;
	uint32_t polybatch;
	uint32_t nfs_phases;
	uint32_t snfs_testsieve_threshold;
	int keep_polys;					// number of best-ranked snfs polys kept / test sieved
	int user_degree;				// -degree: forced poly degree, gnfs and snfs (0 = automatic)
	int min_degree;					// -mindegree: snfs polys below this degree are discarded (0 = none)
	int max_degree;					// -maxdegree: snfs polys above this degree are discarded (0 = none)
    int skip_snfs_check;
    uint32_t minrels;
    int td;
    int poly_testsieve;
    int poly_percent_max;
    int batch_3lp;
    int keep_afb;          // reuse the siever factor base cache (<jobfile>.afb.0) across q-ranges

	double gnfs_exponent;
	double gnfs_multiplier;
	double gnfs_tune_freq;
    double poly_time;
    double sieve_time;
    double filter_time;
    double la_time;
    double sqrt_time;
	uint32_t min_digits;
    double murphy_e_heuristic;

	uint32_t num_factors;			//number of factors found in this method
	double ttime;
	
	// an object used to carry around information needed by the msieve library
	msieve_obj *mobj;

    char stage1_args[GSTR_MAXSIZE]; // poly-select options
	char filearg[GSTR_MAXSIZE]; // used to facilitate external trial sieving

    uint32_t cadoMsieve;
    int cado_poly_import;
    int cado_poly_sqside;
    char cado_prefix[GSTR_MAXSIZE];
    int lindep_poly_search;
    char cado_dir[GSTR_MAXSIZE];
    char convert_poly_path[GSTR_MAXSIZE];
    char cuda_sieve[GSTR_MAXSIZE];  // path to the cuda-sieve executable; non-empty selects the cuda siever
    char cuda_dev[GSTR_MAXSIZE];    // comma separated CUDA device list for the cuda siever (empty = device 0)
    void* snfs_detection_cache;     // cached SNFS form detection results for the current input
} nfs_obj_t;

// enum for implementing the "plan" and "pretest" switches
enum pretest_plan {
    PRETEST_NONE = 0,
    PRETEST_NOECM = 1,
    PRETEST_LIGHT = 2,
    PRETEST_NORMAL = 3,
    PRETEST_DEEP = 4,
    PRETEST_CUSTOM = 5,
    PRETEST_BAYES = 6,     // -plan bayesian: Bayesian ECM stop (docs/ecm_bayes.md)
};

typedef struct
{
    //crossover between qs and gnfs
    double qs_gnfs_xover;
    //crossover between qs and snfs
    double qs_snfs_xover;
    int prefer_xover;

    //balance of ecm and various sieve methods
    double target_pretest_ratio;
    int has_snfs_form;			// 1-4 = input has snfs form (number corresponds to snfs_form_e)
                                // 0 = input does not have snfs form
                                // -1 = input has not been checked yet

    //double target_ecm_gnfs_ratio;
    //double target_ecm_snfs_ratio;

    int no_ecm;
    int json_pretty;
    int want_only_1_factor;
    int want_output_primes;
    int want_output_factors;
    int want_output_unfactored;
    int want_output_expressions;
    FILE* op_file;
    FILE* of_file;
    FILE* ou_file;
    char op_str[1024];
    char of_str[1024];
    char ou_str[1024];
    int stople;
    int stoplt;
    int stopgt;
    int stopge;
    int stopbase;
    int stopeq;
    int stopprime;
    int stopk;
    int stop_strict;
    int check_stop_conditions;
    int max_siqs;
    int max_nfs;

    enum pretest_plan yafu_pretest_plan;
    int bayes_prior;        // -bayes_prior: 0 random integer, 1 hard (ECMBAYES_PRIOR_*)
    char plan_str[1024];
    int only_pretest;
    int autofact_active;

    // user supplied value indicating prior pretesting work
    double initial_work;

    double ecm_total_work_performed;

    double ttime;

} autofact_obj_t;

typedef struct
{
    mpz_t input_N;					// numerical representation of input
	mpz_t N;					    // numerical representation of input, can change while processing
	uint32_t digits;			    // number of digits in input
	uint32_t bits;				    // number of bits in input
	char flogname[1024];		    // name of the factorization logfile to use
	FILE *logfile;				    // the logfile
	char savefile_name[256];	    // data savefile name
    char factor_json_name[256];     // json file name
	uint32_t flags;				    // state flags
    char *input_str;                // a copy of the input string
    int input_str_alloc;
    char argc;                      // number of input arguments to yafu
    char** argv;                    // pointer to the input arguments to yafu (read only)

	// info for work done in various places during this factorization
	div_obj_t div_obj;			    // info for any trial division work 
	squfof_obj_t squfof_obj;	    // info for any squfof work 
	rho_obj_t rho_obj;			    // info for any rho work 
	pm1_obj_t pm1_obj;			    // info for any pm1 work 
	pp1_obj_t pp1_obj;			    // info for any pp1 work 
	ecm_obj_t ecm_obj;			    // info for any ecm work 
	qs_obj_t qs_obj;			    // info for any qs work 
	nfs_obj_t nfs_obj;			    // info for any nfs work
	autofact_obj_t autofact_obj;

	// list of primes.  To be filled in once if multiple
    // algorithms will need it.
    uint64_t* primes;
    uint64_t num_p;
    uint64_t max_p;
    uint64_t min_p;

	// threshold at which we know number are prime, as determined by trial division
	uint64_t prime_threshold;

	// manage a list of factors
	yfactor_list_t *factors;
	int do_logging;
	int refactor_depth;

    // configurable options
    int VFLAG;
    int THREADS;
    int LOGFLAG;
    int LATHREADS;
    int NUM_WITNESSES;
    int num_threads;
    int OBASE;
    int OUTPUT_TERSE;

    // computer info
    double MEAS_CPU_FREQUENCY;
    char CPU_ID_STR[80];
    int HAS_SSE2;
    int HAS_SSE41;
    int HAS_AVX;
    int HAS_AVX2;
    int HAS_BMI2;
    int HAS_AVX512;
    int HAS_AVX512F;
    int HAS_AVX512BW;
    int HAS_AVX512VL;
    int HAS_AVX512PF;
    int HAS_AVX512IFMA52;
    int HAS_NEON;           // AArch64 NEON kernels enabled (cleared by -noneon)
    int L1CACHE;
    int L2CACHE;
    int L3CACHE;
    uint32_t cache_size1;
    uint32_t cache_size2;

    // YAFU version
    char yafu_version[80];
    
    // RNG state
    uint64_t lcg_state;
    uint32_t seed1;
    uint32_t seed2;

} fact_obj_t;


// management of factor object structure
fact_obj_t* new_default_factorization(mpz_t n);
void new_factorization(fact_obj_t* fobj, mpz_t n);
void init_factobj(fact_obj_t *fobj);
void free_factobj(fact_obj_t *fobj);
void reset_factobj(fact_obj_t *fobj);
void copy_factobj(fact_obj_t* dest, fact_obj_t* src, int params_only);
void alloc_factobj(fact_obj_t *fobj);
int check_tune_params(fact_obj_t* fobj);

// functions involving factor list structure
void init_factor_list(yfactor_list_t* flist, mpz_t n);
int add_to_factor_list(yfactor_list_t* factors, mpz_t n,
    int VFLAG, int NUM_WITNESSES, int force_add);
void print_factors(fact_obj_t* fobj);
void print_current_factors(yfactor_list_t* flist, int verbose, int base);
void clear_factor_list(yfactor_list_t* fobj);
void copy_factor_list(yfactor_list_t* dest, yfactor_list_t* src, int alloc_dest);
void delete_from_factor_list(yfactor_list_t* fobj, mpz_t n);
int find_in_factor_list(yfactor_list_t* flist, mpz_t n);
void generate_factorization_str(yfactor_list_t* flist);
int contains_any_composite_factor(yfactor_list_t* flist, int num_witnesses);
int get_composite(yfactor_list_t* flist, mpz_t n);
void get_prod_of_factors(yfactor_list_t* flist, mpz_t prod);
void compute_factor_types(yfactor_list_t* flist, int verbose, int force);
int compute_factor_type(yfactor_list_t* flist, mpz_t n, int verbose);

/* =============== interface to various small-factor-finding routines =========== */
uint64_t spbrent(uint64_t N, uint64_t c, int imax);
uint64_t spbrent64(uint64_t N, int imax);
int mbrent(fact_obj_t *fobj);
int montybrent(monty_t *mdata, mpz_t n, mpz_t f, uint32_t a, uint32_t imax);
void brent_loop(fact_obj_t *fobj);
uint64_t sp_shanks_loop(mpz_t N, fact_obj_t *fobj);
uint64_t LehmanFactor(uint64_t N, double Tune, int DoTrial, double CutFrac);
void init_lehman(void);
void zTrial(fact_obj_t *fobj);
void zFermat(uint64_t limit, uint32_t mult, fact_obj_t *fobj);
void factor_perfect_power(fact_obj_t *fobj, mpz_t b);
int par_shanks_loop(uint64_t*N, uint64_t*f, int num_in);

int sptestsqr(uint64_t n);
uint64_t spfermat(uint64_t limit, uint32_t mult, uint64_t n);

// factoring related utility
int resume_check_input_match(mpz_t file_n, mpz_t input_n, mpz_t common_fact, int VFLAG);

// find a crossover between QS and NFS
void factor_tune(fact_obj_t* inobj);
void siqs_param_tune(fact_obj_t* fobj);
// AVX-ECM radix-2^52 / RNS crossover: measure, write avxecm_rns_bits to yafu.ini
void ecm_rns_tune(fact_obj_t* fobj);
// extended tune for -plan bayesian: ECM time per curve (bayes_tune.txt)
void bayes_tune(fact_obj_t* fobj, int what);
// read bayes_tune.txt (1 if present); fobj may be NULL (no messages)
int bayes_tune_load(fact_obj_t* fobj);
// wall seconds per ECM curve at B1 for a digits-digit input with fobj->THREADS
// threads, from bayes_tune.txt; -1 if there is no data
double bayes_ecm_sec_per_curve(fact_obj_t* fobj, double digits, double B1);
// bayessim(): replay pretest plans on known factorizations (docs/ecm_bayes.md)
void bayes_sim(fact_obj_t* fobj);
// whole-job sieve time (wall s, fobj->THREADS threads) by SIQS (method 0) or
// GNFS (method 1) from the siqs/nfs lines of bayes_tune.txt; -1 if absent
double bayes_sieve_sec(fact_obj_t* fobj, int method, double digits);
// one P-1 / P+1 run at B1 (the "ppm1" lines of bayes_tune.txt): wall seconds
// and the B2 covered, sides tested, stage 1 / 2 coverage; 0 if absent
int bayes_ppm1_cost(fact_obj_t* fobj, double digits, double B1, double* sec,
    double* B2, int* sides, double* c1, double* c2);
// once per process: warn if the stage-2 memory limit or P-1 / P+1 options
// differ from those bayes_tune.txt was measured with
void bayes_tune_check_options(fact_obj_t* fobj);

// bayestune() NFS test sieving (factor/nfs/nfs.c)
typedef struct
{
	uint32_t rlim, alim, startq, min_rels;
	int lpbr, lpba, mfbr, mfba, siever;
	double rlambda, alambda;
	char side;
} nfs_bayes_info_t;
int nfs_bayes_setup(fact_obj_t* fobj, const char* jobtext, int siever, nfs_bayes_info_t* info);
int nfs_bayes_spread(fact_obj_t* fobj, const uint32_t* q, uint32_t range, double* secs,
	uint32_t* rels);
void nfs_bayes_done(fact_obj_t* fobj);

#endif //_FACTOR_H
