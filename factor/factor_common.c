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
       				   --bbuhrow@gmail.com 3/26/10
----------------------------------------------------------------------*/

#include "factor.h"
#include "mpz_aprcl.h"
#include "soe.h"
#include <stdio.h>

// -------------------------------------------------------------------------
// fobj management
// -------------------------------------------------------------------------
fact_obj_t* new_default_factorization(mpz_t n)
{
    fact_obj_t* fobj = (fact_obj_t*)xmalloc(sizeof(fact_obj_t));
    init_factobj(fobj);

    mpz_set(fobj->N, n);            // this one allowed to change if necessary throughout factorization process
    mpz_set(fobj->input_N, n);      // this one remains constant
    
    // put the input into the factor list.  It will get reduced as factors are
    // found and added to the list.  
    add_to_factor_list(fobj->factors, n, fobj->VFLAG, fobj->NUM_WITNESSES, 0);

    return fobj;
}

void new_factorization(fact_obj_t* fobj, mpz_t n)
{
    // set up the existing factor object for a new factorization of 'n'
    clear_factor_list(fobj->factors);
    init_factor_list(fobj->factors, n);

    // set main input
    mpz_set(fobj->N, n);            // this one allowed to change if necessary throughout factorization process
    mpz_set(fobj->input_N, n);      // this one remains constant
    
    // if (fobj->input_str_alloc > 0)
    // {
    //     free(fobj->input_str);
    // }
    // 
    // fobj->input_str = mpz_get_str(NULL, 10, fobj->N);
    // fobj->input_str_alloc = strlen(fobj->input_str) + 1;

    // reset specific inputs
    mpz_set_ui(fobj->nfs_obj.gmp_n, 0);
    mpz_set_ui(fobj->qs_obj.gmp_n, 0);
    mpz_set_ui(fobj->ecm_obj.gmp_n, 0);
    mpz_set_ui(fobj->div_obj.gmp_n, 0);
    mpz_set_ui(fobj->rho_obj.gmp_n, 0);
    mpz_set_ui(fobj->pm1_obj.gmp_n, 0);
    mpz_set_ui(fobj->pp1_obj.gmp_n, 0);
    mpz_set_ui(fobj->squfof_obj.gmp_n, 0);

    // put the input into the factor list.  It will get reduced as factors are
    // found and added to the list.  
    add_to_factor_list(fobj->factors, n, fobj->VFLAG, fobj->NUM_WITNESSES, 0);

    return;
}

void init_factobj(fact_obj_t* fobj)
{
    uint32_t seed1, seed2;

    // initialize general stuff in fobj
    get_random_seeds(&seed1, &seed2);
    fobj->seed1 = seed1;
    fobj->seed2 = seed2;
    fobj->lcg_state = ((uint64_t)seed2 << 32) | (uint64_t)seed1;
    fobj->flags = 0;
    fobj->num_threads = 1;
    strcpy(fobj->flogname, "factor.log");
    strcpy(fobj->factor_json_name, "factor.json");
    fobj->do_logging = 1;   // not used...
    fobj->LOGFLAG = 1;
    fobj->NUM_WITNESSES = 1;
    fobj->OBASE = 10;
    fobj->refactor_depth = 0;
    fobj->OUTPUT_TERSE = 0;
    fobj->VFLAG = 0;
    fobj->THREADS = 1;

    // get space for everything
    alloc_factobj(fobj);

    // initialize stuff for rho	
    fobj->rho_obj.iterations = 1000;
    fobj->rho_obj.curr_poly = 0;
    fobj->rho_obj.use_vecrho = 1;

    // initialize stuff for pm1	
    fobj->pm1_obj.B1 = 100000;
    fobj->pm1_obj.B2 = 10000000;
    fobj->pm1_obj.stg2_is_default = 1;
    fobj->pm1_obj.pm1_exponent = 0;
    fobj->pm1_obj.pm1_multiplier = 0;
    fobj->pm1_obj.pm1_tune_freq = 0;
    fobj->pm1_obj.vecnum = 0;
    fobj->pm1_obj.ttime = 0.0;
    fobj->pm1_obj.use_vecppm1 = 1;
    fobj->pm1_obj.vec_stg2_lanes = 2;
    fobj->pm1_obj.vec_stg2_fft = 0;

    // initialize stuff for pp1	
    fobj->pp1_obj.B1 = 20000;
    fobj->pp1_obj.B2 = 1000000;
    fobj->pp1_obj.stg2_is_default = 1;
    fobj->pp1_obj.pp1_exponent = 0;
    fobj->pp1_obj.pp1_multiplier = 0;
    fobj->pp1_obj.pp1_tune_freq = 0;
    fobj->pp1_obj.vecnum = 0;
    fobj->pp1_obj.ttime = 0.0;

    // initialize stuff for ecm	
    fobj->ecm_obj.B1 = 11000;
    fobj->ecm_obj.B2 = 1100000;
    fobj->ecm_obj.stg2_is_default = 1;
    fobj->ecm_obj.sigma = 0;
    fobj->ecm_obj.num_curves = 90;
    fobj->ecm_obj.curves_run = 0;
    fobj->ecm_obj.ecm_exponent = 0;
    fobj->ecm_obj.ecm_multiplier = 0;
    fobj->ecm_obj.ecm_tune_freq = 0;
    fobj->ecm_obj.bail_on_factor = 0;
    fobj->ecm_obj.save_b1 = 0;
    fobj->ecm_obj.use_cgbn = 0;
    fobj->ecm_obj.gpucurves = 0;
    fobj->ecm_obj.use_gpuecm = 0;
    fobj->ecm_obj.use_gpudev = 0;
    fobj->ecm_obj.ttime = 0.0;
    // track statistics of ecm curves run
    fobj->ecm_obj.num_records = 0;

    int i;

    // the probability model's tables (shared, built once)
    ecmprob_init();
    for (i = 0; i < ECMPROB_NDIG; i++)
    {
        fobj->ecm_obj.twork[i] = 0.0;
        fobj->ecm_obj.pm1work[i] = 0.0;
    }
    for (i = 0; i < NUM_ECM_LEVELS; i++)
    {
        fobj->ecm_obj.tlevels[i] = 0.0;
    }
    fobj->ecm_obj.total_work = 0.0;
    memset(&fobj->ecm_obj.last_cp, 0, sizeof(fobj->ecm_obj.last_cp));

    for (i = 0; i < (int)fobj->num_threads; i++)
    {
        fobj->ecm_obj.lcg_state[i] =
            hash64(lcg_rand_64(&fobj->lcg_state));
    }

    // unlike ggnfs, ecm does not *require* external binaries.  
    // an empty string indicates the use of the built-in GMP-ECM hooks, while
    // a non-empty string (filled in by the user) will indicate the use of
    // an external binary
    strcpy(fobj->ecm_obj.ecm_path, "");
    fobj->ecm_obj.use_external = 0;
#if defined(USE_AVX512F) || defined(USE_AVX2)
    fobj->ecm_obj.prefer_gmpecm = 0;
    fobj->ecm_obj.ecm_ext_xover = 300000000;
#else
    fobj->ecm_obj.prefer_gmpecm = 1;
    fobj->ecm_obj.ecm_ext_xover = 48000;
#endif
    fobj->ecm_obj.prefer_gmpecm_stg2 = 0;
    fobj->ecm_obj.prefer_avxecm_stg2 = 0;
    fobj->ecm_obj.avx_rns_bits = AVXECM_RNS_BITS_DEFAULT;
    fobj->ecm_obj.avx_stg2_fft = AVXECM_STG2_FFT_DEFAULT;
    fobj->ecm_obj.avx_stg2_mem = AVXECM_STG2_MEM_DEFAULT;
    fobj->ecm_obj.avx_stg2_bs = 65;     // AVXECM_BS_DEFAULT: auto with the automatic B2
    fobj->ecm_obj.avx_stg2_eds = 1;     // EDS continuation (-avxecm_fft: FFT)
    fobj->ecm_obj.avx_curve = AVXECM_CURVE_DEFAULT;

    // initialize stuff for squfof
    fobj->squfof_obj.num_factors = 0;

    // initialize stuff for qs	
    fobj->qs_obj.gbl_override_B_flag = 0;
    fobj->qs_obj.gbl_override_B = 0;
    fobj->qs_obj.gbl_override_small_cutoff_flag = 0;
    fobj->qs_obj.gbl_override_small_cutoff = 0;
    fobj->qs_obj.gbl_override_spv_limit_flag = 0;
    fobj->qs_obj.gbl_override_spv_limit = 0;
    fobj->qs_obj.gbl_override_blocks_flag = 0;
    fobj->qs_obj.gbl_override_blocks = 0;
    fobj->qs_obj.gbl_override_lpmult_flag = 0;
    fobj->qs_obj.gbl_override_lpmult = 0;
    fobj->qs_obj.gbl_override_rel_flag = 0;
    fobj->qs_obj.gbl_override_rel = 0;
    fobj->qs_obj.gbl_override_tf_flag = 0;
    fobj->qs_obj.gbl_override_tf = 0;
    fobj->qs_obj.gbl_override_time_flag = 0;
    fobj->qs_obj.gbl_override_time = 0;
    fobj->qs_obj.gbl_override_mfbd = 0.;
    fobj->qs_obj.gbl_override_mfbt = 0.;
    fobj->qs_obj.gbl_override_lpb = 0;
    fobj->qs_obj.gbl_override_bdiv_flag = 0;
    fobj->qs_obj.gbl_override_bdiv = 3;
    fobj->qs_obj.gbl_override_3lp_bat = 0;
    fobj->qs_obj.gbl_override_ssidx_flag = 0;
    fobj->qs_obj.gbl_override_ssidx = 0;
    fobj->qs_obj.gbl_override_ssidx_flag = 0;
    fobj->qs_obj.gbl_override_ssidx = 12;
    fobj->qs_obj.gbl_btarget = 1000000;
    fobj->qs_obj.flags = 0;
    fobj->qs_obj.gbl_force_DLP = 0;
    fobj->qs_obj.gbl_force_TLP = 0;
    fobj->qs_obj.gbl_force_QLP = 0;
    fobj->qs_obj.qs_exponent = 0;
    fobj->qs_obj.qs_multiplier = 0;
    fobj->qs_obj.qs_tune_freq = 0;
    fobj->qs_obj.no_small_cutoff_opt = 0;
    strcpy(fobj->qs_obj.siqs_savefile, "siqs.dat");
    strcpy(fobj->qs_obj.siqs_params_file, "siqs_params.txt");
    fobj->qs_obj.no_tuned_params = 0;
    fobj->qs_obj.tune_warmup = 0;
    init_lehman();

    // initialize stuff for trial division	
    fobj->div_obj.print = 0;
    fobj->div_obj.limit = 10000;
    fobj->div_obj.fmtlimit = 1000000;

    //initialize stuff for nfs
    fobj->nfs_obj.murphy_e_heuristic = -1.0;
    fobj->nfs_obj.snfs = 0;
    fobj->nfs_obj.gnfs = 0;
    fobj->nfs_obj.gnfs_exponent = 0;
    fobj->nfs_obj.gnfs_multiplier = 0;
    fobj->nfs_obj.gnfs_tune_freq = 0;
    fobj->nfs_obj.min_digits = 80;
    fobj->nfs_obj.filter_min_rels_nudge = 1.05;	// raise min_rels bounds by 5%
                                                    // on unsuccessful filtering
    fobj->nfs_obj.siever = 0;					//default, use automatic selection
    fobj->nfs_obj.startq = 0;					//default, not used
    fobj->nfs_obj.rangeq = 0;					//default, not used
    fobj->nfs_obj.polystart = 0;					//default, not used
    fobj->nfs_obj.polyrange = 0;					//default, not used
    fobj->nfs_obj.np1 = 0;
    fobj->nfs_obj.nps = 0;
    fobj->nfs_obj.npr = 0;
    fobj->nfs_obj.polybatch = 5000;
    strcpy(fobj->nfs_obj.params_file, "");          // default: use built-in table
    strcpy(fobj->nfs_obj.outputfile, "nfs.dat");			//default
    strcpy(fobj->nfs_obj.logfile, "nfs.log");			//default
    strcpy(fobj->nfs_obj.fbfile, "nfs.fb");				//default
    strcpy(fobj->nfs_obj.stage1_args, "");
    fobj->nfs_obj.sq_side = 0;					//default = algebraic
    fobj->nfs_obj.timeout = 1u<<31;					//default, not used
    strcpy(fobj->nfs_obj.job_infile, "nfs.job");			//default
    fobj->nfs_obj.poly_option = 0;					//default = fast search
                                        //1 = wide
                                    //2 = deep
    fobj->nfs_obj.restart_flag = 0;					//default = not a restart
    fobj->nfs_obj.nfs_phases = NFS_DEFAULT_PHASES;
    fobj->nfs_obj.snfs_testsieve_threshold = 160;
    fobj->nfs_obj.keep_polys = 3;
    fobj->nfs_obj.user_degree = 0;
    fobj->nfs_obj.min_degree = 0;
    fobj->nfs_obj.max_degree = 0;
    *fobj->nfs_obj.filearg = '\0';
    fobj->nfs_obj.minrels = 0;                      // 0 = default stopping point (heuristic)
    fobj->nfs_obj.poly_testsieve = 390;
    fobj->nfs_obj.poly_percent_max = 8;
    fobj->nfs_obj.td = 0;
    fobj->nfs_obj.batch_3lp = 0;
    fobj->nfs_obj.keep_afb = 0;
    mpz_set_ui(fobj->nfs_obj.snfs_fullinput, 0);

    fobj->nfs_obj.polybatch = 250;						//default	
#if defined(_WIN64)
    strcpy(fobj->nfs_obj.ggnfs_dir, ".\\");
    strcpy(fobj->nfs_obj.cado_dir, ".\\");
#elif defined(WIN32)
    strcpy(fobj->nfs_obj.ggnfs_dir, ".\\");
    strcpy(fobj->nfs_obj.cado_dir, ".\\");
#else
    strcpy(fobj->nfs_obj.ggnfs_dir, "./");
    strcpy(fobj->nfs_obj.cado_dir, "./");
#endif

    fobj->nfs_obj.poly_time = 0.0;
    fobj->nfs_obj.filter_time = 0.0;
    fobj->nfs_obj.sieve_time = 0.0;
    fobj->nfs_obj.la_time = 0.0;
    fobj->nfs_obj.sqrt_time = 0.0;
    fobj->nfs_obj.ttime = 0.0;

    fobj->nfs_obj.cadoMsieve = 0;
    fobj->nfs_obj.cado_poly_import = 0;
    fobj->nfs_obj.cado_poly_sqside = 1;
    strcpy(fobj->nfs_obj.cado_prefix, "");
    fobj->nfs_obj.lindep_poly_search = 0;
    strcpy(fobj->nfs_obj.convert_poly_path, "");
    strcpy(fobj->nfs_obj.stage1_args, "");
    strcpy(fobj->nfs_obj.cuda_dev, "");
    strcpy(fobj->nfs_obj.cuda_sieve, "");
    fobj->nfs_obj.skip_snfs_check = 0;
    fobj->nfs_obj.snfs_detection_cache = NULL;

    //initialize autofactor object
    //whether we want to output certain info to their own files...
    fobj->autofact_obj.want_output_primes = 0;
    fobj->autofact_obj.want_output_factors = 0;
    fobj->autofact_obj.want_output_unfactored = 0;
    fobj->autofact_obj.want_output_expressions = 1;
    fobj->autofact_obj.qs_gnfs_xover = 95;
    fobj->autofact_obj.qs_snfs_xover = 95;
    fobj->autofact_obj.prefer_xover = 0;
    fobj->autofact_obj.want_only_1_factor = 0;
    fobj->autofact_obj.no_ecm = 0;
    fobj->autofact_obj.target_pretest_ratio = 4.0 / 13.0;
    fobj->autofact_obj.initial_work = 0.0;
    fobj->autofact_obj.has_snfs_form = -1;		// not checked yet
    fobj->autofact_obj.stopbase = 10;
    fobj->autofact_obj.stopeq = -1;
    fobj->autofact_obj.stoplt = -1;
    fobj->autofact_obj.stople = -1;
    fobj->autofact_obj.stopgt = -1;
    fobj->autofact_obj.stopge = -1;
    fobj->autofact_obj.stopprime = 0;
    fobj->autofact_obj.check_stop_conditions = 0;
    fobj->autofact_obj.max_siqs = -1;
    fobj->autofact_obj.max_nfs = -1;

    //pretesting plan used by factor()
    fobj->autofact_obj.yafu_pretest_plan = PRETEST_NORMAL;
    fobj->autofact_obj.bayes_prior = 0;
    strcpy(fobj->autofact_obj.plan_str, "normal");
    fobj->autofact_obj.only_pretest = 0;
    fobj->autofact_obj.autofact_active = 0;
    fobj->autofact_obj.json_pretty = 0;

    // if a number is <= aprcl_prove_cutoff, we will prove it prime or composite
    fobj->factors->aprcl_prove_cutoff = 500;
    // if a number is >= aprcl_display_cutoff, we will show the APRCL progress
    fobj->factors->aprcl_display_cutoff = 200;
    fobj->factors->total_factors = 0;

    return;
}

void free_factobj(fact_obj_t *fobj)
{
    int i;

	// free stuff in rho
	free(fobj->rho_obj.polynomials);
	mpz_clear(fobj->rho_obj.gmp_n);
	mpz_clear(fobj->rho_obj.gmp_f);

	// free stuff in pm1
	mpz_clear(fobj->pm1_obj.gmp_n);
	mpz_clear(fobj->pm1_obj.gmp_f);
    for (i = 0; i < fobj->pm1_obj.vecnum; i++)
    {
        mpz_clear(fobj->pm1_obj.vecn[i]);
    }
    fobj->pm1_obj.vecnum = 0;

	// free stuff in pp1
	mpz_clear(fobj->pp1_obj.gmp_n);
	mpz_clear(fobj->pp1_obj.gmp_f);
    for (i = 0; i < fobj->pp1_obj.vecnum; i++)
    {
        mpz_clear(fobj->pp1_obj.vecn[i]);
    }
    fobj->pp1_obj.vecnum = 0;

	// then free other stuff in ecm
	mpz_clear(fobj->ecm_obj.gmp_n);
	mpz_clear(fobj->ecm_obj.gmp_f);
    free(fobj->ecm_obj.lcg_state);

    if (fobj->ecm_obj.num_records > 0)
    {
        free(fobj->ecm_obj.curve_b1_rec);
        free(fobj->ecm_obj.curve_b2_rec);
        free(fobj->ecm_obj.param_rec);
        free(fobj->ecm_obj.num_rec);
    }

	// then free other stuff in squfof
	mpz_clear(fobj->squfof_obj.gmp_n);
	mpz_clear(fobj->squfof_obj.gmp_f);

	// then free other stuff in qs
	mpz_clear(fobj->qs_obj.gmp_n);

	// then free other stuff in div
	mpz_clear(fobj->div_obj.gmp_n);
	mpz_clear(fobj->div_obj.gmp_f);

	// then free other stuff in nfs
	mpz_clear(fobj->nfs_obj.gmp_n);
	mpz_clear(fobj->nfs_obj.snfs_fullinput);

	//free general fobj stuff
	mpz_clear(fobj->N);
    mpz_clear(fobj->input_N);
    free(fobj->input_str);
    fobj->input_str_alloc = 0;

	clear_factor_list(fobj->factors);
	free(fobj->factors);
    free(fobj->primes);
    fobj->min_p = 0;
    fobj->max_p = 0;
    fobj->num_p = 0;

	return;
}

void alloc_factobj(fact_obj_t *fobj)
{
	
	mpz_init(fobj->N);
    mpz_init(fobj->input_N);
    mpz_set_ui(fobj->N, 0);
    mpz_set_ui(fobj->input_N, 0);
    fobj->input_str = (char*)xmalloc(1024 * sizeof(char));
    fobj->input_str_alloc = 1024;

	fobj->rho_obj.num_poly = 3;
	fobj->rho_obj.polynomials = (uint32_t *)xmalloc(fobj->rho_obj.num_poly * sizeof(uint32_t));
	fobj->rho_obj.polynomials[0] = 3;
	fobj->rho_obj.polynomials[1] = 2;
	fobj->rho_obj.polynomials[2] = 1;
	mpz_init(fobj->rho_obj.gmp_n);
	mpz_init(fobj->rho_obj.gmp_f);
    mpz_set_ui(fobj->rho_obj.gmp_n, 0);
    mpz_set_ui(fobj->rho_obj.gmp_f, 0);

	mpz_init(fobj->pm1_obj.gmp_n);
	mpz_init(fobj->pm1_obj.gmp_f);
    mpz_set_ui(fobj->pm1_obj.gmp_n, 0);
    mpz_set_ui(fobj->pm1_obj.gmp_f, 0);
	
	mpz_init(fobj->pp1_obj.gmp_n);
	mpz_init(fobj->pp1_obj.gmp_f);
    mpz_set_ui(fobj->pp1_obj.gmp_n, 0);
    mpz_set_ui(fobj->pp1_obj.gmp_f, 0);

	mpz_init(fobj->ecm_obj.gmp_n);
	mpz_init(fobj->ecm_obj.gmp_f);
    mpz_set_ui(fobj->ecm_obj.gmp_n, 0);
    mpz_set_ui(fobj->ecm_obj.gmp_f, 0);
    fobj->ecm_obj.lcg_state = (uint64_t*)xmalloc((size_t)fobj->num_threads * sizeof(uint64_t));
    
	mpz_init(fobj->squfof_obj.gmp_n);
	mpz_init(fobj->squfof_obj.gmp_f);
    mpz_set_ui(fobj->squfof_obj.gmp_n, 0);
    mpz_set_ui(fobj->squfof_obj.gmp_f, 0);

	mpz_init(fobj->qs_obj.gmp_n);
    mpz_set_ui(fobj->qs_obj.gmp_n, 0);

	mpz_init(fobj->div_obj.gmp_n);
	mpz_init(fobj->div_obj.gmp_f);
    mpz_set_ui(fobj->div_obj.gmp_n, 0);
    mpz_set_ui(fobj->div_obj.gmp_f, 0);

	mpz_init(fobj->nfs_obj.gmp_n);
	mpz_init(fobj->nfs_obj.snfs_fullinput);
    mpz_set_ui(fobj->nfs_obj.gmp_n, 0);
    mpz_set_ui(fobj->nfs_obj.snfs_fullinput, 0);

    fobj->factors = (yfactor_list_t*)xmalloc(1 * sizeof(yfactor_list_t));
    init_factor_list(fobj->factors, fobj->N);

	fobj->ecm_obj.num_factors = 0;	
	fobj->qs_obj.num_factors = 0;	
	fobj->div_obj.num_factors = 0;	
	fobj->nfs_obj.num_factors = 0;	
	fobj->factors->num_factors = 0;
    fobj->factors->total_factors = 0;

    soe_staticdata_t* sdata;
    // put a list of primes in the fobj; many algorithms use it
    sdata = soe_init(0, 1, 32768);
    fobj->primes = soe_wrapper(sdata, 0, 10000000, 0, &fobj->num_p, 0, 0);
    fobj->min_p = 2;
    fobj->max_p = fobj->primes[fobj->num_p - 1];
    soe_finalize(sdata);

	return;
}

void copy_factobj(fact_obj_t* dest, fact_obj_t* src, int parameters_only)
{
    int i;

    dest->seed1 = src->seed1;
    dest->seed2 = src->seed2;
    dest->lcg_state = src->lcg_state;
    dest->flags = src->flags;
    dest->num_threads = src->num_threads;
    strcpy(dest->flogname, src->flogname);
    dest->do_logging = src->do_logging;   // not used...
    dest->LOGFLAG = src->LOGFLAG;
    dest->NUM_WITNESSES = src->NUM_WITNESSES;
    dest->OBASE = src->OBASE;
    dest->VFLAG = src->VFLAG;
    dest->OUTPUT_TERSE = src->OUTPUT_TERSE;
    dest->THREADS = src->THREADS;
    dest->LATHREADS = src->LATHREADS;
    dest->L1CACHE = src->L1CACHE;
    dest->L2CACHE = src->L2CACHE;
    dest->L3CACHE = src->L3CACHE;

    if (!parameters_only)
    {
        copy_factor_list(dest->factors, src->factors, 0);
    }

    // initialize stuff for rho	
    dest->rho_obj.iterations = src->rho_obj.iterations;
    dest->rho_obj.curr_poly = src->rho_obj.curr_poly;
    dest->rho_obj.use_vecrho = src->rho_obj.use_vecrho;

    // initialize stuff for pm1	
    if (!parameters_only)
    {
        mpz_set(dest->pm1_obj.gmp_n, src->pm1_obj.gmp_n);
    }
    dest->pm1_obj.B1 = src->pm1_obj.B1;
    dest->pm1_obj.B2 = src->pm1_obj.B2;
    dest->pm1_obj.stg2_is_default = src->pm1_obj.stg2_is_default;
    dest->pm1_obj.pm1_exponent = src->pm1_obj.pm1_exponent;
    dest->pm1_obj.pm1_multiplier = src->pm1_obj.pm1_multiplier;
    dest->pm1_obj.pm1_tune_freq = src->pm1_obj.pm1_tune_freq;
    dest->pm1_obj.vecnum = src->pm1_obj.vecnum;
    dest->pm1_obj.use_vecppm1 = src->pm1_obj.use_vecppm1;
    dest->pm1_obj.vec_stg2_lanes = src->pm1_obj.vec_stg2_lanes;
    dest->pm1_obj.vec_stg2_fft = src->pm1_obj.vec_stg2_fft;

    // initialize stuff for pp1	
    if (!parameters_only)
    {
        mpz_set(dest->pp1_obj.gmp_n, src->pp1_obj.gmp_n);
    }
    dest->pp1_obj.B1 = src->pp1_obj.B1;
    dest->pp1_obj.B2 = src->pp1_obj.B2;
    dest->pp1_obj.stg2_is_default = src->pp1_obj.stg2_is_default;
    dest->pp1_obj.pp1_exponent = src->pp1_obj.pp1_exponent;
    dest->pp1_obj.pp1_multiplier = src->pp1_obj.pp1_multiplier;
    dest->pp1_obj.pp1_tune_freq = src->pp1_obj.pp1_tune_freq;
    dest->pp1_obj.vecnum = src->pp1_obj.vecnum;

    // initialize stuff for ecm	
    if (!parameters_only)
    {
        mpz_set(dest->ecm_obj.gmp_n, src->ecm_obj.gmp_n);
    }
    dest->ecm_obj.B1 = src->ecm_obj.B1;
    dest->ecm_obj.B2 = src->ecm_obj.B2;
    dest->ecm_obj.stg2_is_default = src->ecm_obj.stg2_is_default;
    dest->ecm_obj.sigma = src->ecm_obj.sigma;
    dest->ecm_obj.num_curves = src->ecm_obj.num_curves;
    dest->ecm_obj.curves_run = src->ecm_obj.curves_run;
    dest->ecm_obj.ecm_exponent = src->ecm_obj.ecm_exponent;
    dest->ecm_obj.ecm_multiplier = src->ecm_obj.ecm_multiplier;
    dest->ecm_obj.ecm_tune_freq = src->ecm_obj.ecm_tune_freq;
    dest->ecm_obj.bail_on_factor = src->ecm_obj.bail_on_factor;
    dest->ecm_obj.save_b1 = src->ecm_obj.save_b1;
    dest->ecm_obj.avx_stg2_fft = src->ecm_obj.avx_stg2_fft;
    dest->ecm_obj.avx_stg2_mem = src->ecm_obj.avx_stg2_mem;
    dest->ecm_obj.avx_stg2_bs = src->ecm_obj.avx_stg2_bs;
    dest->ecm_obj.avx_stg2_eds = src->ecm_obj.avx_stg2_eds;
    dest->ecm_obj.avx_curve = src->ecm_obj.avx_curve;
    dest->ecm_obj.gpucurves = src->ecm_obj.gpucurves;
    dest->ecm_obj.use_cgbn = src->ecm_obj.use_cgbn;
    dest->ecm_obj.use_gpudev = src->ecm_obj.use_gpudev;
    dest->ecm_obj.use_gpuecm = src->ecm_obj.use_gpuecm;

    // unlike ggnfs, ecm does not *require* external binaries.  
    // an empty string indicates the use of the built-in GMP-ECM hooks, while
    // a non-empty string (filled in by the user) will indicate the use of
    // an external binary
    strcpy(dest->ecm_obj.ecm_path, src->ecm_obj.ecm_path);
    dest->ecm_obj.use_external = src->ecm_obj.use_external;
#ifdef USE_AVX512F
    dest->ecm_obj.prefer_gmpecm = src->ecm_obj.prefer_gmpecm;
    dest->ecm_obj.ecm_ext_xover = src->ecm_obj.ecm_ext_xover;
#else
    dest->ecm_obj.prefer_gmpecm = src->ecm_obj.prefer_gmpecm;
    dest->ecm_obj.ecm_ext_xover = src->ecm_obj.ecm_ext_xover;
#endif

    if (!parameters_only)
    {
        dest->ecm_obj.lcg_state = (uint64_t*)xrealloc(dest->ecm_obj.lcg_state,
            (size_t)src->num_threads * sizeof(uint64_t));
        for (i = 0; i < (int)src->num_threads; i++)
        {
            dest->ecm_obj.lcg_state[i] =
                hash64(lcg_rand_64(&dest->lcg_state));
        }
    }

    // initialize stuff for squfof
    dest->squfof_obj.num_factors = src->squfof_obj.num_factors;

    // initialize stuff for qs	
    if (!parameters_only)
    {
        mpz_set(dest->qs_obj.gmp_n, src->qs_obj.gmp_n);
    }
    dest->qs_obj.gbl_override_B_flag = src->qs_obj.gbl_override_B_flag;
    dest->qs_obj.gbl_override_B = src->qs_obj.gbl_override_B;
    dest->qs_obj.gbl_override_small_cutoff_flag = src->qs_obj.gbl_override_small_cutoff_flag;
    dest->qs_obj.gbl_override_small_cutoff = src->qs_obj.gbl_override_small_cutoff;
    dest->qs_obj.gbl_override_spv_limit_flag = src->qs_obj.gbl_override_spv_limit_flag;
    dest->qs_obj.gbl_override_spv_limit = src->qs_obj.gbl_override_spv_limit;
    dest->qs_obj.gbl_override_blocks_flag = src->qs_obj.gbl_override_blocks_flag;
    dest->qs_obj.gbl_override_blocks = src->qs_obj.gbl_override_blocks;
    dest->qs_obj.gbl_override_lpmult_flag = src->qs_obj.gbl_override_lpmult_flag;
    dest->qs_obj.gbl_override_lpmult = src->qs_obj.gbl_override_lpmult;
    dest->qs_obj.gbl_override_rel_flag = src->qs_obj.gbl_override_rel_flag;
    dest->qs_obj.gbl_override_rel = src->qs_obj.gbl_override_rel;
    dest->qs_obj.gbl_override_tf_flag = src->qs_obj.gbl_override_tf_flag;
    dest->qs_obj.gbl_override_tf = src->qs_obj.gbl_override_tf;
    dest->qs_obj.gbl_override_time_flag = src->qs_obj.gbl_override_time_flag;
    dest->qs_obj.gbl_override_time = src->qs_obj.gbl_override_time;
    dest->qs_obj.gbl_override_mfbd = src->qs_obj.gbl_override_mfbd;
    dest->qs_obj.gbl_override_mfbt = src->qs_obj.gbl_override_mfbt;
    dest->qs_obj.gbl_override_lpb = src->qs_obj.gbl_override_lpb;
    dest->qs_obj.gbl_override_bdiv_flag = src->qs_obj.gbl_override_bdiv_flag;
    dest->qs_obj.gbl_override_bdiv = src->qs_obj.gbl_override_bdiv;
    dest->qs_obj.gbl_override_3lp_bat = src->qs_obj.gbl_override_3lp_bat;
    dest->qs_obj.gbl_btarget = src->qs_obj.gbl_btarget;
    dest->qs_obj.gbl_override_ssidx_flag = src->qs_obj.gbl_override_ssidx_flag;
    dest->qs_obj.gbl_override_ssidx = src->qs_obj.gbl_override_ssidx;
    dest->qs_obj.gbl_override_ssalloc_flag = src->qs_obj.gbl_override_ssalloc_flag;
    dest->qs_obj.gbl_override_ssalloc = src->qs_obj.gbl_override_ssalloc;
    dest->qs_obj.flags = src->qs_obj.flags;
    dest->qs_obj.gbl_force_DLP = src->qs_obj.gbl_force_DLP;
    dest->qs_obj.gbl_force_TLP = src->qs_obj.gbl_force_TLP;
    dest->qs_obj.qs_exponent = src->qs_obj.qs_exponent;
    dest->qs_obj.qs_multiplier = src->qs_obj.qs_multiplier;
    dest->qs_obj.qs_tune_freq = src->qs_obj.qs_tune_freq;
    dest->qs_obj.no_small_cutoff_opt = src->qs_obj.no_small_cutoff_opt;
    strcpy(dest->qs_obj.siqs_savefile, src->qs_obj.siqs_savefile);
    strcpy(dest->qs_obj.siqs_params_file, src->qs_obj.siqs_params_file);
    dest->qs_obj.no_tuned_params = src->qs_obj.no_tuned_params;
    dest->qs_obj.tune_warmup = src->qs_obj.tune_warmup;
    dest->qs_obj.gbl_siqs_kernel = src->qs_obj.gbl_siqs_kernel;
    dest->qs_obj.gbl_siqs_sparse_kernel = src->qs_obj.gbl_siqs_sparse_kernel;
    dest->qs_obj.gbl_siqs_mid = src->qs_obj.gbl_siqs_mid;
    dest->qs_obj.gbl_siqs_large = src->qs_obj.gbl_siqs_large;

    if (!parameters_only)
    {
        init_lehman();
    }

    // initialize stuff for trial division	
    if (!parameters_only)
    {
        mpz_set(dest->div_obj.gmp_n, src->div_obj.gmp_n);
    }
    dest->div_obj.print = src->div_obj.print;
    dest->div_obj.limit = src->div_obj.limit;
    dest->div_obj.fmtlimit = src->div_obj.fmtlimit;

    //initialize stuff for nfs
    if (!parameters_only)
    {
        mpz_set(dest->nfs_obj.gmp_n, src->nfs_obj.gmp_n);
        mpz_set(dest->nfs_obj.snfs_fullinput, src->nfs_obj.snfs_fullinput);
    }
    dest->nfs_obj.snfs_detection_cache = NULL;
    dest->nfs_obj.murphy_e_heuristic = src->nfs_obj.murphy_e_heuristic;
    dest->nfs_obj.snfs = src->nfs_obj.snfs;
    dest->nfs_obj.gnfs = src->nfs_obj.gnfs;
    dest->nfs_obj.gnfs_exponent = src->nfs_obj.gnfs_exponent;
    dest->nfs_obj.gnfs_multiplier = src->nfs_obj.gnfs_multiplier;
    dest->nfs_obj.gnfs_tune_freq = src->nfs_obj.gnfs_tune_freq;
    dest->nfs_obj.min_digits = src->nfs_obj.min_digits;
    dest->nfs_obj.filter_min_rels_nudge = src->nfs_obj.filter_min_rels_nudge;
    dest->nfs_obj.siever = src->nfs_obj.siever;
    dest->nfs_obj.startq = src->nfs_obj.startq;
    dest->nfs_obj.rangeq = src->nfs_obj.rangeq;
    dest->nfs_obj.polystart = src->nfs_obj.polystart;
    dest->nfs_obj.polyrange = src->nfs_obj.polyrange;
    dest->nfs_obj.np1 = src->nfs_obj.np1;
    dest->nfs_obj.nps = src->nfs_obj.nps;
    dest->nfs_obj.npr = src->nfs_obj.npr;
    strcpy(dest->nfs_obj.params_file, src->nfs_obj.params_file);
    strcpy(dest->nfs_obj.outputfile, src->nfs_obj.outputfile);
    strcpy(dest->nfs_obj.logfile, src->nfs_obj.logfile);
    strcpy(dest->nfs_obj.fbfile, src->nfs_obj.fbfile);
    strcpy(dest->nfs_obj.stage1_args, src->nfs_obj.stage1_args);
    dest->nfs_obj.sq_side = src->nfs_obj.sq_side;
    dest->nfs_obj.timeout = src->nfs_obj.timeout;
    strcpy(dest->nfs_obj.job_infile, src->nfs_obj.job_infile);
    dest->nfs_obj.poly_option = src->nfs_obj.poly_option;
    dest->nfs_obj.restart_flag = src->nfs_obj.restart_flag;
    dest->nfs_obj.nfs_phases = src->nfs_obj.nfs_phases;
    dest->nfs_obj.snfs_testsieve_threshold = src->nfs_obj.snfs_testsieve_threshold;
    dest->nfs_obj.keep_polys = src->nfs_obj.keep_polys;
    dest->nfs_obj.user_degree = src->nfs_obj.user_degree;
    dest->nfs_obj.min_degree = src->nfs_obj.min_degree;
    dest->nfs_obj.max_degree = src->nfs_obj.max_degree;
    strcpy(dest->nfs_obj.filearg, src->nfs_obj.filearg);
    dest->nfs_obj.skip_snfs_check = src->nfs_obj.skip_snfs_check;
    dest->nfs_obj.poly_percent_max = src->nfs_obj.poly_percent_max;
    dest->nfs_obj.poly_testsieve = src->nfs_obj.poly_testsieve;
    dest->nfs_obj.td = src->nfs_obj.td;
    dest->nfs_obj.batch_3lp = src->nfs_obj.batch_3lp;
    dest->nfs_obj.keep_afb = src->nfs_obj.keep_afb;

    dest->nfs_obj.polybatch = src->nfs_obj.polybatch;
    strcpy(dest->nfs_obj.ggnfs_dir, src->nfs_obj.ggnfs_dir);

    dest->nfs_obj.cadoMsieve = src->nfs_obj.cadoMsieve;
    dest->nfs_obj.cado_poly_import = src->nfs_obj.cado_poly_import;
    dest->nfs_obj.cado_poly_sqside = src->nfs_obj.cado_poly_sqside;
    strcpy(dest->nfs_obj.cado_prefix, src->nfs_obj.cado_prefix);
    dest->nfs_obj.lindep_poly_search = src->nfs_obj.lindep_poly_search;
    strcpy(dest->nfs_obj.cado_dir, src->nfs_obj.cado_dir);
    strcpy(dest->nfs_obj.convert_poly_path, src->nfs_obj.convert_poly_path);

    //initialize autofactor object
    //whether we want to output certain info to their own files...
    dest->autofact_obj.want_output_primes = src->autofact_obj.want_output_primes;
    dest->autofact_obj.want_output_factors = src->autofact_obj.want_output_factors;
    dest->autofact_obj.want_output_unfactored = src->autofact_obj.want_output_unfactored;
    dest->autofact_obj.want_output_expressions = src->autofact_obj.want_output_expressions;

    if (src->autofact_obj.want_output_primes && 
        (strlen(src->autofact_obj.op_str) > 0) &&
        (strlen(src->autofact_obj.op_str) < 256))
    {
        strcpy(dest->autofact_obj.op_str, src->autofact_obj.op_str);
    }

    if (src->autofact_obj.want_output_factors &&
        (strlen(src->autofact_obj.of_str) > 0) &&
        (strlen(src->autofact_obj.of_str) < 256))
    {
        strcpy(dest->autofact_obj.of_str, src->autofact_obj.of_str);
    }

    if (src->autofact_obj.want_output_unfactored &&
        (strlen(src->autofact_obj.ou_str) > 0) &&
        (strlen(src->autofact_obj.ou_str) < 256))
    {
        strcpy(dest->autofact_obj.ou_str, src->autofact_obj.ou_str);
    }

    dest->autofact_obj.qs_gnfs_xover = src->autofact_obj.qs_gnfs_xover;
    dest->autofact_obj.qs_snfs_xover = src->autofact_obj.qs_snfs_xover;
    // use xover even when timing info is available
    dest->autofact_obj.prefer_xover = src->autofact_obj.prefer_xover;
    dest->autofact_obj.want_only_1_factor = src->autofact_obj.want_only_1_factor;
    dest->autofact_obj.no_ecm = src->autofact_obj.no_ecm;
    dest->autofact_obj.target_pretest_ratio = src->autofact_obj.target_pretest_ratio;
    dest->autofact_obj.initial_work = src->autofact_obj.initial_work;
    dest->autofact_obj.has_snfs_form = src->autofact_obj.has_snfs_form;
    dest->autofact_obj.stopbase = src->autofact_obj.stopbase;
    dest->autofact_obj.stopge = src->autofact_obj.stopge;
    dest->autofact_obj.stopgt = src->autofact_obj.stopgt;
    dest->autofact_obj.stopeq = src->autofact_obj.stopeq;
    dest->autofact_obj.stoplt = src->autofact_obj.stoplt;
    dest->autofact_obj.stople = src->autofact_obj.stople;
    dest->autofact_obj.stopprime = src->autofact_obj.stopprime;
    dest->autofact_obj.check_stop_conditions = src->autofact_obj.check_stop_conditions;
    dest->autofact_obj.max_siqs = src->autofact_obj.max_siqs;
    dest->autofact_obj.max_nfs = src->autofact_obj.max_nfs;
    dest->autofact_obj.initial_work = src->autofact_obj.initial_work;
    dest->autofact_obj.ecm_total_work_performed = src->autofact_obj.ecm_total_work_performed;

    //pretesting plan used by factor()
    dest->autofact_obj.yafu_pretest_plan = src->autofact_obj.yafu_pretest_plan;
    dest->autofact_obj.bayes_prior = src->autofact_obj.bayes_prior;
    strcpy(dest->autofact_obj.plan_str, src->autofact_obj.plan_str);
    dest->autofact_obj.only_pretest = src->autofact_obj.only_pretest;
    dest->autofact_obj.autofact_active = src->autofact_obj.autofact_active;

    // if a number is <= aprcl_prove_cutoff, we will prove it prime or composite
    dest->factors->aprcl_prove_cutoff = src->factors->aprcl_prove_cutoff;
    // if a number is >= aprcl_display_cutoff, we will show the APRCL progress
    dest->factors->aprcl_display_cutoff = src->factors->aprcl_display_cutoff;

    dest->MEAS_CPU_FREQUENCY = 42;  // not used anymore
    strcpy(dest->CPU_ID_STR, src->CPU_ID_STR);
    dest->HAS_AVX2 = src->HAS_AVX2;
    dest->HAS_AVX = src->HAS_AVX;
    dest->HAS_SSE41 = src->HAS_SSE41;
    dest->NUM_WITNESSES = src->NUM_WITNESSES;
    dest->cache_size1 = src->cache_size1;
    dest->cache_size2 = src->cache_size2;
    dest->LOGFLAG = src->LOGFLAG;
    dest->THREADS = src->THREADS;
    dest->HAS_BMI2 = src->HAS_BMI2;
    dest->HAS_AVX512F = src->HAS_AVX512F;
    dest->HAS_AVX512BW = src->HAS_AVX512BW;
    dest->HAS_NEON = src->HAS_NEON;
    dest->VFLAG = src->VFLAG;
    dest->LATHREADS = src->LATHREADS;

    return;
}

void reset_factobj(fact_obj_t *fobj)
{
	// do an init/free cycle on all
	// allocated structures.  calling alloc will preserve the
    // options/settings that are stored in fobj, but some
    // variables in fobj track progress and those need to be
    // reset (below).
	free_factobj(fobj);
	alloc_factobj(fobj);

    // now reset progress variables in fobj
    int i;

    // start fresh set of ecm curve statistics
    fobj->ecm_obj.num_records = 0;

    for (i = 0; i < ECMPROB_NDIG; i++)
    {
        fobj->ecm_obj.twork[i] = 0.0;
        fobj->ecm_obj.pm1work[i] = 0.0;
    }
    for (i = 0; i < NUM_ECM_LEVELS; i++)
    {
        fobj->ecm_obj.tlevels[i] = 0.0;
    }
    fobj->ecm_obj.total_work = 0.0;

    // continue the lcg state from the current global lcg_state
    for (i = 0; i < (int)fobj->num_threads; i++)
    {
        fobj->ecm_obj.lcg_state[i] =
            hash64(lcg_rand_64(&fobj->lcg_state));
    }

    fobj->nfs_obj.poly_time = 0.0;
    fobj->nfs_obj.filter_time = 0.0;
    fobj->nfs_obj.sieve_time = 0.0;
    fobj->nfs_obj.la_time = 0.0;
    fobj->nfs_obj.sqrt_time = 0.0;
    fobj->nfs_obj.ttime = 0.0;

    fobj->pm1_obj.ttime = 0.0;
    fobj->pp1_obj.ttime = 0.0;
    fobj->ecm_obj.ttime = 0.0;
    fobj->rho_obj.curr_poly = 0;

    fobj->ecm_obj.num_factors = 0;
    fobj->qs_obj.num_factors = 0;
    fobj->div_obj.num_factors = 0;
    fobj->nfs_obj.num_factors = 0;
    fobj->factors->num_factors = 0;
    fobj->factors->total_factors = 0;

	return;
}

int check_tune_params(fact_obj_t* fobj)
{
    if (fobj->qs_obj.qs_multiplier == 0 ||
        fobj->qs_obj.qs_exponent == 0 ||
        fobj->qs_obj.qs_tune_freq == 0 ||
        fobj->nfs_obj.gnfs_multiplier == 0 ||
        fobj->nfs_obj.gnfs_exponent == 0 ||
        fobj->nfs_obj.gnfs_tune_freq == 0)
    {
        if (fobj->VFLAG > 0)
        {
            printf("fac: check tune params contained invalid parameter(s), ignoring tune info.\n");
        }

        if (fobj->VFLAG > 2)
        {
            printf("\tqs_mult = %e\n", fobj->qs_obj.qs_multiplier);
            printf("\tqs_exp = %e\n", fobj->qs_obj.qs_exponent);
            printf("\tqs_freq = %e\n", fobj->qs_obj.qs_tune_freq);
            printf("\tnfs_mult = %e\n", fobj->nfs_obj.gnfs_multiplier);
            printf("\tnfs_exp = %e\n", fobj->nfs_obj.gnfs_exponent);
            printf("\tnfs_freq = %e\n", fobj->nfs_obj.gnfs_tune_freq);
        }
        return 0;
    }

    return 1;
}

// -------------------------------------------------------------------------
// factor and factor-list management
// -------------------------------------------------------------------------
int find_in_factor_list(yfactor_list_t* flist, mpz_t n)
{
    int i;

    // look to see if this factor is already in the list
    for (i = 0; i < flist->num_factors; i++)
    {
        if (mpz_cmp(n, flist->factors[i].factor) == 0)
        {
            return i;
        }
    }
    return -1;
}

// The factor list tracks a factorization of flist->N: a set of
// entries f_i with multiplicities c_i.  add_to_factor_list keeps the
// entries pairwise coprime by splitting entries on common gcds, so that
// a factor found by any method refines the list.  Two kinds of addition:
//
//   force == 0: n is a divisor of the number being tracked (e.g., a
//      factor just found by some method).  The list is refined by n, but
//      the product of the list does not change.  If n is coprime to every
//      entry (e.g., the initial input to an empty list) it is appended
//      with count 1.
//
//   force == 1: n is a new multiplicative piece: the product of the
//      list is multiplied by n.  Used internally when an entry is split,
//      and by callers that have removed an entry and are adding back
//      its pieces.
//
// The helper below takes a multiplicity 'mult' so that splits of
// entries with count > 1, and powers found by mpz_remove, are added in
// one step instead of by deep recursion.
static void add_to_factor_list_r(yfactor_list_t* flist, mpz_t n, int mult,
    int VFLAG, int force)
{
    int i;
    mpz_t g, a;

    if (mpz_cmp_ui(n, 1) <= 0)
        return;

    mpz_init(g);
    mpz_init(a);

    for (i = 0; i < flist->num_factors; i++)
    {
        if (mpz_cmp(n, flist->factors[i].factor) == 0)
        {
            if (force)
            {
                flist->factors[i].count += mult;
                if (VFLAG > 2)
                    gmp_printf("forced increased count of existing factor %Zd\n", n);
            }
            else if (VFLAG > 2)
            {
                gmp_printf("ignoring addition of existing factor %Zd\n", n);
            }
            goto done;
        }

        mpz_gcd(g, n, flist->factors[i].factor);
        if (mpz_cmp_ui(g, 1) == 0)
            continue;

        if (VFLAG > 2)
        {
            gmp_printf("add_factor(%Zd): non-trivial factor %Zd in common with existing factor %Zd\n",
                n, g, flist->factors[i].factor);
        }

        if (mpz_cmp(g, flist->factors[i].factor) == 0)
        {
            // this entry divides n (perhaps to a power).  Divide it
            // out and continue with what remains of n.
            int e = (int)mpz_remove(a, n, flist->factors[i].factor);

            if (force)
            {
                flist->factors[i].count += e * mult;
                if (VFLAG > 2)
                    gmp_printf("forced increased count of existing factor %Zd by %d\n",
                        flist->factors[i].factor, e * mult);
            }

            if (VFLAG > 2)
                gmp_printf("existing factor divides input, continuing with %Zd\n", a);

            add_to_factor_list_r(flist, a, mult, VFLAG, force);
        }
        else
        {
            // g is a proper divisor of this entry: the entry has been
            // factored.  Replace it by its pieces, g^e and the cofactor,
            // each with the entry's multiplicity.  The pieces may still
            // share factors with each other or with other entries, which
            // the recursive (forced) additions sort out.
            mpz_t t;
            int count = flist->factors[i].count;
            int e;

            mpz_init_set(t, flist->factors[i].factor);
            delete_from_factor_list(flist, t);
            e = (int)mpz_remove(a, t, g);

            if (VFLAG > 2)
            {
                gmp_printf("current factor %Zd with count = %d has been factored by input %Zd\n"
                    "adding factors %Zd^%d and %Zd\n", t, count, n, g, e, a);
            }

            add_to_factor_list_r(flist, g, count * e, VFLAG, 1);
            add_to_factor_list_r(flist, a, count, VFLAG, 1);
            mpz_clear(t);

            // now the input itself still needs to be accounted for: when
            // forced, all of it is a new piece; otherwise it may carry
            // more information than g, e.g., a composite input that shares
            // one prime with this entry and another with a different entry.
            // The list has been strictly refined, so this terminates.
            add_to_factor_list_r(flist, n, mult, VFLAG, force);
        }
        goto done;
    }

    // n is coprime to everything in the list: append it.
    {
        int fid = flist->num_factors;
        if (flist->num_factors >= flist->alloc_factors)
        {
            flist->alloc_factors *= 2;
            flist->factors = (yfactor_t*)realloc(flist->factors,
                (size_t)flist->alloc_factors * sizeof(yfactor_t));
        }

        memset(&flist->factors[fid], 0, sizeof(yfactor_t));
        mpz_init_set(flist->factors[fid].factor, n);
        flist->factors[fid].count = force ? mult : 1;
        flist->factors[fid].type = compute_factor_type(flist, n, VFLAG);
        flist->num_factors++;

        if (VFLAG > 2)
            gmp_printf("added new factor %Zd\n", n);
    }

done:
    mpz_clear(g);
    mpz_clear(a);
    return;
}

int add_to_factor_list(yfactor_list_t *flist, mpz_t n, int VFLAG, int NUM_WITNESSES, int force)
{
    // stick the number n into the provided factor list (see notes above).
    // return the index of n in the list if it is there, otherwise the
    // index of the first entry sharing a factor with n (n was a composite
    // that got split up), or -1 if n is 1.
    int i;
    mpz_t g;

    if (mpz_cmp_ui(n, 1) <= 0)
        return -1;

    if (VFLAG > 2)
    {
        gmp_printf("adding %Zd to factor list\n", n);
    }

    add_to_factor_list_r(flist, n, 1, VFLAG, force);

    // keep the total count of factors exact
    flist->total_factors = 0;
    for (i = 0; i < flist->num_factors; i++)
        flist->total_factors += flist->factors[i].count;

    if (VFLAG > 2)
    {
        print_current_factors(flist, VFLAG, 10);
    }

    i = find_in_factor_list(flist, n);
    if (i >= 0)
        return i;

    mpz_init(g);
    for (i = 0; i < flist->num_factors; i++)
    {
        mpz_gcd(g, n, flist->factors[i].factor);
        if (mpz_cmp_ui(g, 1) > 0)
            break;
    }
    mpz_clear(g);

    return (i < flist->num_factors) ? i : -1;
}

void delete_from_factor_list(yfactor_list_t* flist, mpz_t n)
{
	// remove the number n from the global factor list
	int i;

	// find the factor
    for (i = 0; i < flist->num_factors; i++)
    {
        if (mpz_cmp(n, flist->factors[i].factor) == 0)
        {
            flist->total_factors -= flist->factors[i].count;

            // free this entry and move everything above it back one
            // position (whole structs, so how-found info moves with each
            // factor; moving an mpz_t by value is fine since it is
            // just a handle to its limbs).
            mpz_clear(flist->factors[i].factor);
            memmove(&flist->factors[i], &flist->factors[i + 1],
                (size_t)(flist->num_factors - 1 - i) * sizeof(yfactor_t));

            flist->num_factors--;
            break;
        }
    }

	return;
}

void copy_factor_list(yfactor_list_t* dest, yfactor_list_t* src, int alloc_dest)
{
    dest->alloc_factors = src->alloc_factors;
    dest->aprcl_display_cutoff = src->aprcl_display_cutoff;
    dest->aprcl_prove_cutoff = src->aprcl_prove_cutoff;
    if (alloc_dest)
    {
        dest->factorization_str = (char*)xmalloc((size_t)src->str_alloc * sizeof(char));
    }
    strcpy(dest->factorization_str, src->factorization_str);

    if (alloc_dest)
    {
        mpz_init(dest->N);
    }
    mpz_set(dest->N, src->N);
    dest->num_factors = src->num_factors;
    dest->str_alloc = src->str_alloc;
    dest->total_factors = src->total_factors;

    if (alloc_dest)
    {
        dest->factors = (yfactor_t*)xmalloc((size_t)src->alloc_factors * sizeof(yfactor_t));
    }

    int i;
    for (i = 0; i < src->num_factors; i++)
    {
        if (alloc_dest)
        {
            mpz_init(dest->factors[i].factor);
        }
        mpz_set(dest->factors[i].factor, src->factors[i].factor);
        dest->factors[i].count = src->factors[i].count;
        dest->factors[i].curve_num = src->factors[i].curve_num;
        dest->factors[i].method = src->factors[i].method;
        dest->factors[i].sigma = src->factors[i].sigma;
        dest->factors[i].tid = src->factors[i].tid;
        dest->factors[i].type = src->factors[i].type;
        dest->factors[i].vid = src->factors[i].vid;
    }

    return;
}

char* append_factor(char* in, mpz_t factor)
{
    int numb = (int)((size_t)(strlen(in) + (size_t)gmp_base10(factor)) + 4);
    char* out = (char*)xmalloc((size_t)numb * sizeof(char));
    if (out == NULL)
    {
        printf("could not allocate %d bytes for output buffer\n", numb);
        exit(1);
    }
    gmp_sprintf(out, "%s%Zd*", in, factor);
    free(in);
    return out;
}

void init_factor_list(yfactor_list_t* flist, mpz_t n)
{
    // allocate and prepare a factor list for a new input 'n'
    mpz_init(flist->N);
    mpz_set(flist->N, n);
    flist->alloc_factors = 2;
    flist->num_factors = 0;
    flist->total_factors = 0;
    flist->factors = (yfactor_t*)xmalloc((size_t)flist->alloc_factors * sizeof(yfactor_t));
    int i;
    for (i = 0; i < flist->alloc_factors; i++)
    {
        mpz_init(flist->factors[i].factor);
        flist->factors[i].type = UNKNOWN;
        flist->factors[i].count = 0;
        flist->factors[i].method = -1;
        flist->factors[i].curve_num = 0;
        flist->factors[i].tid = -1;
        flist->factors[i].vid = -1;
    }
    flist->factorization_str = NULL;
    flist->str_alloc = 0;
    return;
}

void clear_factor_list(yfactor_list_t * flist)
{
	int i;

    for (i = 0; i < flist->num_factors; i++)
    {
        mpz_clear(flist->factors[i].factor);
    }
    free(flist->factors);
    flist->alloc_factors = 0;
    flist->num_factors = 0;
    flist->total_factors = 0;

    if ((flist->str_alloc > 0) && (flist->factorization_str != NULL))
    {
        free(flist->factorization_str);
    }

    mpz_clear(flist->N);

	return;
}

void generate_factorization_str(yfactor_list_t* flist)
{
    int i;
    int j;
    mpz_t prod;
    char* tersebuf = NULL;
    int maxlen = 0;

    if (flist->num_factors == 0)
    {
        if (flist->factorization_str != NULL)
        {
            free(flist->factorization_str);
        }

        flist->factorization_str = (char*)xmalloc(2 * sizeof(char));
        flist->str_alloc = 2;   // so clear_factor_list frees it
        strcpy(flist->factorization_str, "");
        return;
    }

    mpz_init(prod);

    get_prod_of_factors(flist, prod);

    maxlen = 3 * gmp_base10(prod) + 4;
    tersebuf = (char*)xmalloc((size_t)maxlen);
    strcpy(tersebuf, "");

    for (i = 0; i < flist->num_factors; i++)
    {
        for (j = 0; j < flist->factors[i].count; j++)
        {
            tersebuf = append_factor(tersebuf, flist->factors[i].factor);
        }
    }

    // we know we have at least one factor... remove the last '*' symbol
    tersebuf[strlen(tersebuf) - 1] = '\0';

    if (flist->factorization_str != NULL)
    {
        free(flist->factorization_str);
    }

    flist->factorization_str = (char*)xmalloc(((size_t)gmp_base10(prod) + strlen(tersebuf) + 10) * sizeof(char));
    
    flist->str_alloc = gmp_sprintf(flist->factorization_str, "%Zd=%s", prod, tersebuf) + 1;
    free(tersebuf);

    mpz_clear(prod);

    return;
}

void get_prod_of_factors(yfactor_list_t* flist, mpz_t prod)
{
    int i;
    mpz_set_ui(prod, 1);
    for (i = 0; i < flist->num_factors; i++)
    {
        int j;
        for (j = 0; j < flist->factors[i].count; j++)
        {
            mpz_mul(prod, prod, flist->factors[i].factor);
        }
    }

    return;
}

int contains_any_composite_factor(yfactor_list_t* flist, int num_witnesses)
{
    int p = 0;
    int i;

    for (i = 0; i < flist->num_factors; i++)
    {
        if (flist->factors[i].type == UNKNOWN)
        {
            int status = is_mpz_prp(flist->factors[i].factor, num_witnesses);
            if (status)
            {
                flist->factors[i].type = PRP;
            }
            else
            {
                flist->factors[i].type = COMPOSITE;
                p = 1;
                break;
            }
        }
        else if (flist->factors[i].type == COMPOSITE)
        {
            p = 1;
            break;
        }
    }

    return p;
}

int get_composite(yfactor_list_t* flist, mpz_t n)
{
    int p = 0;
    int i;

    mpz_set_ui(n, 1);

    for (i = 0; i < flist->num_factors; i++)
    {
        if (flist->factors[i].type == UNKNOWN)
        {
            int status = is_mpz_prp(flist->factors[i].factor, 1);
            if (status)
            {
                flist->factors[i].type = PRP;
            }
            else
            {
                flist->factors[i].type = COMPOSITE;
                mpz_set(n, flist->factors[i].factor);
                p = 1;
                break;
            }
        }
        else if (flist->factors[i].type == COMPOSITE)
        {
            mpz_set(n, flist->factors[i].factor);
            p = 1;
            break;
        }
    }

    return p;

}

int resume_check_input_match(mpz_t file_n, mpz_t input_n, mpz_t common_fact, int VFLAG)
{
	// see if the value we
	// read from the file is really the same as the input number.
	// if the gcd of the two is a divisor of the file, then
	// this is a resume.  if the gcd is non-trival,
	// set the input to the value found in the file.

	mpz_t r;
	int retval;

	mpz_init(r);
	if (VFLAG > 1)
	{
		gmp_printf("input from file = %Zd\n", file_n);
		gmp_printf("input to yafu = %Zd\n", input_n);
	}

	//mpz_gcd(common_fact, file_n, input_n);	
	if (mpz_cmp_ui(file_n, 0) == 0)
	{
		mpz_clear(r);
		return 0;
	}

	mpz_tdiv_qr(common_fact, r, input_n, file_n);	

	if (mpz_cmp_ui(r, 0) == 0)
	{
		retval = 1;
		if (VFLAG > 1)
		{
			gmp_printf("input matches with multiple of %Zd\n", common_fact);
		}
	}
	else 
	{
		retval = 0;
		mpz_set_ui(common_fact, 1);
	}
		
	mpz_clear(r);
	return retval;
}

int compute_factor_type(yfactor_list_t* flist, mpz_t n, int verbose)
{
    if (gmp_base10(n) <= flist->aprcl_prove_cutoff) /* prove primality of numbers <= aprcl_prove_cutoff digits */
    {
        int ret = 0;
        int v;

        if (verbose > 0)
            v = (gmp_base10(n) < flist->aprcl_display_cutoff) ? APRTCLE_VERBOSE0 : APRTCLE_VERBOSE1;
        else
            v = APRTCLE_VERBOSE0;

        if (v == APRTCLE_VERBOSE1)
            printf("\n");

        ret = mpz_aprtcle(n, v);

        if (v == APRTCLE_VERBOSE1)
            printf("\n");

        if (ret == APRTCLE_PRIME)
        {
            return PRIME;
        }
        else if (ret == PRP_PRP)
        {
            return PRP;
        }
        else
        {
            return COMPOSITE;
        }
    }
    else
    {
        if (mpz_bpsw_prp(n))
        {
            return PRP;
        }
        else
        {
            return COMPOSITE;
        }
    }
    return UNKNOWN;
}

void compute_factor_types(yfactor_list_t* flist, int verbose, int force)
{
    int i;

    for (i = 0; i < flist->num_factors; i++)
    {
        switch (flist->factors[i].type)
        {
        case PRIME:
        case PRP:
        case COMPOSITE:
            if (force)
            {
                // recompute the type
            }
            else
            {
                break;
            }
        case UNKNOWN:
            // compute the type
            flist->factors[i].type = compute_factor_type(flist, flist->factors[i].factor, verbose);

            break;
        }
    }
    return;
}

void print_factor(const char* prefix, mpz_t factor, int OBASE)
{
    // print the size in base-10 digits and the factor in the requested base.
    // could also print the size in base-X digits but that doesn't seem right...
    if (OBASE == 8)
    {
        gmp_printf("%s%do = 0o%Zo\n", prefix, mpz_sizeinbase(factor, 8), factor);
    }
    else if (OBASE == 10)
    {
        gmp_printf("%s%d = %Zd\n", prefix, gmp_base10(factor), factor);
    }
    else if (OBASE == 16)
    {
        gmp_printf("%s%dx = 0x%Zx\n", prefix, mpz_sizeinbase(factor, 16), factor);
    }
    else if (OBASE == 2)
    {
        int i;
        printf("%s%zub = 0b", prefix, mpz_sizeinbase(factor, 2));
        for (i = (int)(mpz_sizeinbase(factor, 2) - 1); i >= 0; i--)
        {
            printf("%d", mpz_tstbit(factor, (mp_bitcnt_t)i));
        }
        printf("\n");
    }
    return;
}

void print_factors(fact_obj_t *fobj)
{
    yfactor_list_t* flist = fobj->factors;
    int VFLAG = fobj->VFLAG;
    int NUM_WITNESSES = fobj->NUM_WITNESSES;
    int OBASE = fobj->OBASE;
	uint32_t i;
	int j;
	mpz_t prod, remainder;
    int print_terse = fobj->OUTPUT_TERSE;

    mpz_init(prod);
    mpz_init(remainder);
    get_prod_of_factors(flist, prod);
    compute_factor_types(flist, VFLAG, 0);      // make sure everything has a type

    // A zero product means the list holds a bogus (zero-valued) factor.  GMP
    // raises SIGFPE on the division by zero below, which takes the whole
    // program down with no diagnostic; report it and skip the remainder
    // bookkeeping instead.  (An empty list is not affected: prod is 1 then.)
    if (mpz_cmp_ui(prod, 0) == 0)
    {
        printf("err: product of factors is zero - bogus factor list, skipping consistency check\n");
        logprint_oc(fobj->flogname, "a", "err: product of factors is zero\n");
    }
    else
    {
        mpz_tdiv_r(remainder, flist->N, prod);

        if (mpz_cmp_ui(remainder, 0) != 0)
        {
            // what to do if the product of factors doesn't equal the input?
            // clearly something went wrong somewhere, log the error.
            gmp_printf("err: product of factors %Zd doesn't equal input %Zd\n", prod, flist->N);
            logprint_oc(fobj->flogname, "a", "err: product of factors doesn't equal input\n");
        }

        mpz_tdiv_q(remainder, flist->N, prod);

        // put anything left over in the list
        if (mpz_cmp_ui(remainder, 1) > 0)
        {
            add_to_factor_list(flist, remainder, VFLAG, NUM_WITNESSES, 0);
        }
    }

	// always print factors unless complete silence is requested
    if (VFLAG >= 0)
    {
        if (VFLAG >= 0) printf("\n\n***factors found***\n");

        char typestr[8];

        for (i = 0; i < flist->num_factors; i++)
        {
            if (flist->factors[i].type == PRIME)
            {
                strcpy(typestr, "P");
            }
            else if (flist->factors[i].type == PRP)
            {
                strcpy(typestr, "PRP");
            }
            else if (flist->factors[i].type == COMPOSITE)
            {
                strcpy(typestr, "C");
            }
            else
            {
                strcpy(typestr, "U");
            }

            for (j = 0; j < flist->factors[i].count; j++)
            {
                print_factor(typestr, flist->factors[i].factor, OBASE);
            }
        }
    }

    if (print_terse)
    {
        generate_factorization_str(flist);
        gmp_printf("\n***factorization:***\n%s\n", flist->factorization_str);
        logprint_oc(fobj->flogname, "a", "factorization: %s\n", flist->factorization_str);
    }

    mpz_clear(prod);
    mpz_clear(remainder);

	return;
}

void print_current_factors(yfactor_list_t* flist, int verbose, int base)
{
    int VFLAG = verbose;
    int OBASE = base;
    uint32_t i;
    int j;

    // always print factors unless complete silence is requested
    if (VFLAG >= 0)
    {
        if (VFLAG >= 0) printf("\n\n***factors found***\n");

        char typestr[8];

        for (i = 0; i < flist->num_factors; i++)
        {
            if (flist->factors[i].type == PRIME)
            {
                strcpy(typestr, "P");
            }
            else if (flist->factors[i].type == PRP)
            {
                strcpy(typestr, "PRP");
            }
            else if (flist->factors[i].type == COMPOSITE)
            {
                strcpy(typestr, "C");
            }
            else
            {
                strcpy(typestr, "U");
            }

            for (j = 0; j < flist->factors[i].count; j++)
            {
                print_factor(typestr, flist->factors[i].factor, OBASE);
            }
        }
    }

    return;
}
