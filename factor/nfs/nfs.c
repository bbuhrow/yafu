/*----------------------------------------------------------------------
This source distribution is placed in the public domain by its author,
Ben Buhrow. You may use it for any purpose, free of charge,
without having to notify anyone. I disclaim any responsibility for any
errors.

Optionally, please be nice and tell me if you find this source to be
useful. Again optionally, if you add to the functionality present here
please consider making those additions public too, so that others may 
benefit from your work.	

       				   --bbuhrow@gmail.com 12/6/2012
----------------------------------------------------------------------*/

#include <stdio.h>
#include "nfs.h"
#include "nfs_impl.h"
#include "gmp_xface.h"
#include <signal.h>
#include <stdlib.h>
#include <errno.h>
#include <string.h>
#include "ytools.h"
#include "threadpool.h"
#include <math.h>
#include <ctype.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#include <direct.h>
#else
#include <dirent.h>
#include <unistd.h>
#include <sys/stat.h>
#endif

#ifdef __MINGW32__
#include <sys/time.h>
#endif

#ifdef USE_NFS

// Smallest input that GNFS polynomial search can handle.  The degree-4
// parameter table in nfs_poly.c starts at 80 digits and the search compares
// log10(n) against that bound, so an 81-digit input is the first one that
// clears it.  Keep in sync with params_deg4[0].digits.
#define NFS_GNFS_POLY_MIN_DIGITS 81

int NFS_ABORT;
int IGNORE_NFS_ABORT;
msieve_obj *obj_ptr;

void set_ggnfs_tables(fact_obj_t *fobj);

void nfsexit(int sig)
{

// idea and following comment "borrowed" from Oliver Weihe's mfaktc...
#ifdef _WIN32
	/* Windows resets the signal handler to the default action once it is
	invoked so we just register it again. */
  	signal(sig, nfsexit);
#endif

	if (IGNORE_NFS_ABORT)
		return;

	if( NFS_ABORT < 1 )
	{
		printf("\nReceived signal %d... please wait\n",sig);
		printf("If you quit again, YAFU will exit immediately but you will LOSE ALL UNSAVED PROGRESS.\n");
	}
	else
		printf("\tStopping immediately!\n");

	NFS_ABORT++;

	if (obj_ptr != NULL)
	{
		printf("setting flag\n");
		obj_ptr->flags |= MSIEVE_FLAG_STOP_SIEVING;
	}
	
	if (NFS_ABORT > 1) exit(1);

	return;
}

int nfs_check_special_case(fact_obj_t *fobj)
{
	// we no longer check sizes and do other things besides nfs.
	// if nfs() is called then we have good reason to do nfs, either:
	// 1) user called nfs() or snfs() function or
	// 2) autofactor determined that nfs() is the right thing to do.
	// in either case it doesn't make sense to do siqs()

	// we look for the input being a prime or prime power, or having
	// small divisors, any of which might cause nfs() to not function properly.

	if (is_mpz_prp(fobj->nfs_obj.gmp_n, fobj->NUM_WITNESSES))
	{
		add_to_factor_list(fobj->factors, fobj->nfs_obj.gmp_n,
            fobj->VFLAG, fobj->NUM_WITNESSES, 0);
		
		if (fobj->VFLAG >= 0)
		{
			gmp_printf("nfs: input %Zd is a prp%d\n", 
				fobj->nfs_obj.gmp_n, gmp_base10(fobj->nfs_obj.gmp_n));
		}
		
        char* s = mpz_get_str(NULL, 10, fobj->nfs_obj.gmp_n);
		logprint_oc(fobj->flogname, "a", "PRP%d = %s\n",
			gmp_base10(fobj->nfs_obj.gmp_n), s);	
        free(s);

		mpz_set_ui(fobj->nfs_obj.gmp_n, 1);
		return 1;
	}

	if (mpz_perfect_square_p(fobj->nfs_obj.gmp_n))
	{
		mpz_sqrt(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n);

		add_to_factor_list(fobj->factors, fobj->nfs_obj.gmp_n, 
            fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        char* s = mpz_get_str(NULL, 10, fobj->nfs_obj.gmp_n);
		logprint_oc(fobj->flogname, "a", "prp%d = %s\n",
			gmp_base10(fobj->nfs_obj.gmp_n), s);
		logprint_oc(fobj->flogname, "a", "prp%d = %s\n",
			gmp_base10(fobj->nfs_obj.gmp_n), s);
        free(s);

		mpz_set_ui(fobj->nfs_obj.gmp_n, 1);
		return 1;
	}

	if (mpz_perfect_power_p(fobj->nfs_obj.gmp_n))
	{
		uint32_t j;

		if (fobj->VFLAG > 0)
			printf("nfs: input is a perfect power\n");
		
		factor_perfect_power(fobj, fobj->nfs_obj.gmp_n);

		logprint_oc(fobj->flogname, "a", "input is a perfect power\n");

		for (j=0; j<fobj->factors->num_factors; j++)
		{
			uint32_t k;
            char* s = mpz_get_str(NULL, 10, fobj->factors->factors[j].factor);
			for (k=0; k<fobj->factors->factors[j].count; k++)
			{
				logprint_oc(fobj->flogname, "a", "prp%d = %s\n",
                    gmp_base10(fobj->factors->factors[j].factor), s);
			}
            free(s);
		}

		return 1;
	}

	// check for small factors
	mpz_set(fobj->div_obj.gmp_n, fobj->nfs_obj.gmp_n);
	zTrial(fobj);
	// if trial division removed some factors, just proceed with the reduced input
	mpz_set(fobj->nfs_obj.gmp_n, fobj->div_obj.gmp_n);

	return 0;
}


// other stuff to look into:
// poly spinning: https://mersenneforum.org/showthread.php?p=565598
// skew optimization (iteration around theoretical skew to find local max of E-score)
// gnfs poly select should probably always be "fast", and min/avg/good/ should apply after that.
// more options to control test sieving (number of points, q-range for each, number to test)

void checkFp(FILE* fp, char* name) {
	if (fp == NULL)
	{
		printf("fopen error: %s\n", strerror(errno));
		printf("could not find %s, bailing\n", name);
		exit(-1);
	}
}

void checkFilePresence(char* name) {
	FILE *fp = fopen(name, "rb");
	checkFp(fp, name);
	fclose(fp);
}

void copy_file(const char *source, const char *destination) {
	FILE *src = fopen(source, "rb");
	FILE *dst;
	char buffer[65536];
	size_t bytes;

	if (src == NULL) {
		printf("nfs: unable to open %s: %s\n", source, strerror(errno));
		exit(-1);
	}
	dst = fopen(destination, "wb");
	if (dst == NULL) {
		printf("nfs: unable to open %s: %s\n", destination,
				strerror(errno));
		fclose(src);
		exit(-1);
	}

	while ((bytes = fread(buffer, 1, sizeof(buffer), src)) > 0) {
		if (fwrite(buffer, 1, bytes, dst) != bytes) {
			printf("nfs: unable to write %s\n", destination);
			fclose(src);
			fclose(dst);
			exit(-1);
		}
	}
	if (ferror(src)) {
		printf("nfs: unable to read %s\n", source);
		fclose(src);
		fclose(dst);
		exit(-1);
	}
	{
		int src_status = fclose(src);
		int dst_status = fclose(dst);
		if (src_status != 0 || dst_status != 0) {
			printf("nfs: error closing replay cycle file\n");
			exit(-1);
		}
	}
}

// Recursively deletes a directory and all its contents
void remove_dir_recursive(const char *dir) {
    char path[1024];
#ifdef _WIN32
    char pattern[1024];
    snprintf(pattern, sizeof(pattern), "%s/*", dir);
    WIN32_FIND_DATAA ffd;
    HANDLE hFind = FindFirstFileA(pattern, &ffd);
    if (hFind != INVALID_HANDLE_VALUE) {
        do {
            if (strcmp(ffd.cFileName, ".") == 0 || strcmp(ffd.cFileName, "..") == 0) continue;
            snprintf(path, sizeof(path), "%s/%s", dir, ffd.cFileName);
            if (ffd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) remove_dir_recursive(path);
			else DeleteFileA(path);
        } while (FindNextFileA(hFind, &ffd) != 0);
        FindClose(hFind);
    }
    _rmdir(dir);
#else
    DIR *dp = opendir(dir);
    if (dp) {
        struct dirent *entry;
        struct stat st;
        while ((entry = readdir(dp)) != NULL) {
            if (strcmp(entry->d_name, ".") == 0 || strcmp(entry->d_name, "..") == 0) continue;
            snprintf(path, sizeof(path), "%s/%s", dir, entry->d_name);
            if (stat(path, &st) == 0 && S_ISDIR(st.st_mode)) remove_dir_recursive(path);
            else unlink(path);
        }
        closedir(dp);
    }
    rmdir(dir);
#endif
}

typedef struct
{
    int degree;
    mpz_t c[MAX_POLY_DEGREE + 1];
    mpz_t y0, y1, m;
    int have_y0, have_y1, have_m;
} cado_poly_file_t;

static void cado_poly_file_init(cado_poly_file_t *p)
{
    int i;
    p->degree = 0;
    p->have_y0 = p->have_y1 = p->have_m = 0;
    for (i = 0; i <= MAX_POLY_DEGREE; i++)
        mpz_init_set_ui(p->c[i], 0);
    mpz_init_set_ui(p->y0, 0);
    mpz_init_set_ui(p->y1, 0);
    mpz_init_set_ui(p->m, 0);
}

static void cado_poly_file_clear(cado_poly_file_t *p)
{
    int i;
    for (i = 0; i <= MAX_POLY_DEGREE; i++)
        mpz_clear(p->c[i]);
    mpz_clear(p->y0);
    mpz_clear(p->y1);
    mpz_clear(p->m);
}

static int read_cado_poly_file(const char *filepath, cado_poly_file_t *p)
{
    FILE *fp = fopen(filepath, "r");
    char line[4096];
    int found_coeff = 0;

    if (fp == NULL)
        return 0;

    while (fgets(line, sizeof(line), fp))
    {
        char *key = line;
        char *colon, *val, *end;
        char *digit_end;
        long idx;

        while (*key == ' ' || *key == '\t')
            key++;
        if (*key == '#' || *key == '\0' || *key == '\r' || *key == '\n')
            continue;
        colon = strchr(key, ':');
        if (colon == NULL)
            continue;
        end = colon - 1;
        while (end >= key && (*end == ' ' || *end == '\t'))
            *end-- = '\0';
        *colon = '\0';
        val = colon + 1;
        while (*val == ' ' || *val == '\t')
            val++;
        val[strcspn(val, "\r\n")] = '\0';

        if (strcmp(key, "Y0") == 0)
        {
            if (mpz_set_str(p->y0, val, 10) == 0)
                p->have_y0 = 1;
        }
        else if (strcmp(key, "Y1") == 0)
        {
            if (mpz_set_str(p->y1, val, 10) == 0)
                p->have_y1 = 1;
        }
        else if (strcmp(key, "m") == 0)
        {
            if (mpz_set_str(p->m, val, 10) == 0)
                p->have_m = 1;
        }
        else if (key[0] == 'c' && isdigit((unsigned char)key[1]))
        {
            idx = strtol(key + 1, &digit_end, 10);
            if (*digit_end != '\0' || idx < 0 || idx > MAX_POLY_DEGREE)
                continue;
            if (mpz_set_str(p->c[idx], val, 10) == 0)
            {
                found_coeff = 1;
                if (idx > p->degree && mpz_sgn(p->c[idx]) != 0)
                    p->degree = (int)idx;
            }
        }
    }
    fclose(fp);
    return found_coeff;
}

static double mpz_log10_abs(mpz_srcptr x)
{
    mpz_t a;
    signed long exp;
    double mant, v;

    if (mpz_sgn(x) == 0)
        return 0.0;
    mpz_init(a);
    mpz_abs(a, x);
    mant = mpz_get_d_2exp(&exp, a);
    v = log10(fabs(mant)) + (double)exp * log10(2.0);
    mpz_clear(a);
    return v;
}

// A polynomial is considered SNFS when the sum of the squares of its
// algebraic coefficients is smaller than (d+1) * log^2(N).  GNFS
// polynomials have at least one very large coefficient, while SNFS
// polynomials have small coefficients.
int nfs_poly_file_is_snfs(const char *filepath, mpz_srcptr n, double *difficulty)
{
    cado_poly_file_t p;
    mpz_t sum, tmp;
    int i, is_snfs = 0;
    size_t bits;
    uint64_t bound;
    int have_poly;

    if (difficulty != NULL)
        *difficulty = 0.0;
    if (mpz_cmp_ui(n, 1) <= 0)
        return 0;

    cado_poly_file_init(&p);
    have_poly = read_cado_poly_file(filepath, &p);
    if (have_poly && p.degree >= 1)
    {
        bits = mpz_sizeinbase(n, 2);
        bound = (uint64_t)(p.degree + 1) * (uint64_t)bits * (uint64_t)bits;
        mpz_init_set_ui(sum, 0);
        mpz_init_set_ui(tmp, 0);
        is_snfs = 1;
        for (i = 0; i <= p.degree; i++)
        {
            mpz_mul(tmp, p.c[i], p.c[i]);
            mpz_add(sum, sum, tmp);
            if (mpz_cmp_ui(sum, (unsigned long)bound) >= 0)
            {
                is_snfs = 0;
                break;
            }
        }
        if (is_snfs && (difficulty != NULL))
        {
            double logy = 0.0;
            double logc;

            if (p.have_y0)
                logy = MAX(logy, mpz_log10_abs(p.y0));
            if (p.have_y1)
                logy = MAX(logy, mpz_log10_abs(p.y1));
            if (p.have_m)
                logy = MAX(logy, mpz_log10_abs(p.m));
            logc = mpz_log10_abs(p.c[p.degree]);
            if (logy > 0.0)
                *difficulty = (double)p.degree * logy + logc;
        }
        mpz_clear(sum);
        mpz_clear(tmp);
    }
    cado_poly_file_clear(&p);
    return is_snfs;
}

void nfs_cache_cado_prefix(fact_obj_t *fobj, const char *poly_path)
{
    size_t len;

    if (poly_path == NULL)
    {
        fobj->nfs_obj.cado_prefix[0] = '\0';
        return;
    }
    snprintf(fobj->nfs_obj.cado_prefix, sizeof(fobj->nfs_obj.cado_prefix),
        "%s", poly_path);
    len = strlen(fobj->nfs_obj.cado_prefix);
    if (len > 5 && strcmp(fobj->nfs_obj.cado_prefix + len - 5, ".poly") == 0)
        fobj->nfs_obj.cado_prefix[len - 5] = '\0';
}

int poly_matches_input(const char *filepath, mpz_ptr target_n) {
    FILE *fp = fopen(filepath, "r");
    if (!fp) return 0;
    char line[4096];
    int found = 0;
	mpz_t N_val;
	mpz_init_set_ui(N_val, 0);
    while (fgets(line, sizeof(line), fp)) {
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (strncmp(p, "n:", 2) == 0) {
            char *val = p + 2;
            while (*val == ' ' || *val == '\t') val++;
            val[strcspn(val, "\r\n")] = '\0';
			if (mpz_set_str(N_val, val, 10) == 0 &&
				mpz_sgn(N_val) > 0 && mpz_cmp_ui(target_n, 0) > 0 &&
				mpz_divisible_p(target_n, N_val)) {
				found = 1;
				mpz_set(target_n, N_val);
			}
            break;
        }
    }
    fclose(fp);
	mpz_clear(N_val);
    return found;
}

// Returns 1 if exact single matching .poly found (path written to matched_path), 0 otherwise.
// Wipes cadoWorkdir if >1 c*.poly files exist.
int check_cadoWorkdir(mpz_ptr target_n, char** candidate_path) {
    const char *dir = "cadoWorkdir";
	int self_allocated = 0;
    if (*candidate_path == NULL) {
		*candidate_path = (char*)malloc(1024);
		self_allocated = 1;
	}
    int poly_count = 0;
#ifdef _WIN32
    WIN32_FIND_DATAA ffd;
    HANDLE hFind = FindFirstFileA("cadoWorkdir/c*.poly", &ffd);
    if (hFind == INVALID_HANDLE_VALUE) {
		if (self_allocated) { free(*candidate_path); *candidate_path = NULL; }
		return 0;
	}
    do {
        if (!(ffd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY)) {
            poly_count++;
            if (poly_count == 1) {
                snprintf(*candidate_path, 1024, "%s/%s", dir, ffd.cFileName);
            } else {
                break; // Already > 1, stop scanning early
            }
        }
    } while (FindNextFileA(hFind, &ffd) != 0);
    FindClose(hFind);
#else
    DIR *dp = opendir(dir);
    if (!dp) {
		if (self_allocated) { free(*candidate_path); *candidate_path = NULL; }
		return 0;
	}
    struct dirent *entry;
    while ((entry = readdir(dp)) != NULL) {
        const char *name = entry->d_name;
        size_t len = strlen(name);
        if (len > 6 && name[0] == 'c' && strcmp(name + len - 5, ".poly") == 0) {
            poly_count++;
            if (poly_count == 1) {
                snprintf(*candidate_path, 1024, "%s/%s", dir, name);
            }
			else break;
        }
    }
    closedir(dp);
#endif
    if (poly_count != 1) {
        remove_dir_recursive(dir);
		if (self_allocated) { free(*candidate_path); *candidate_path = NULL; }
        return 0;
    }
    if (poly_count == 1 && poly_matches_input(*candidate_path, target_n)) return 1;
	if (self_allocated) { free(*candidate_path); *candidate_path = NULL; }
    return 0;
}


//----------------------- NFS ENTRY POINT ------------------------------------//
static void nfs_run(fact_obj_t *fobj);

void nfs(fact_obj_t *fobj)
{
	// nfs_run() sets nfs_obj.snfs = 1 once it commits to an snfs job.  That
	// flag otherwise means "the user asked for snfs" (snfs() function), and
	// leaving it set made every later input of a factor() run (and later
	// statements on the same line) force snfs, or exit when no snfs
	// polynomial exists.  Restore the caller's value on the way out.
	int user_snfs = fobj->nfs_obj.snfs;
	int user_gnfs = fobj->nfs_obj.gnfs;

	// check to see if a nfs job file exists for this input	
	fobj->nfs_obj.cado_poly_import = 0;
	if (fobj->nfs_obj.cadoMsieve)
		fobj->nfs_obj.cado_prefix[0] = '\0';
	{
		int ignore_nfs_job = 0;
		FILE *data;
		char tmpstr[1024];

		if (fobj->nfs_obj.cadoMsieve)
		{
			struct stat cado_workdir_stat;
			if (stat("cadoWorkdir", &cado_workdir_stat) == 0)
			{
				ignore_nfs_job = 1;
				if (fobj->VFLAG > 0)
					printf("nfs: found CADO work directory, ignoring nfs job file\n");

				mpz_t g;
				mpz_init_set(g, fobj->nfs_obj.gmp_n);
				char* candidate_path = NULL;
				if (check_cadoWorkdir(g, &candidate_path)) { // match
					mpz_set(fobj->nfs_obj.gmp_n, g);
					mpz_set(fobj->N, g);
					nfs_cache_cado_prefix(fobj, candidate_path);
					if (nfs_poly_file_is_snfs(candidate_path, g, NULL)) {
						fobj->nfs_obj.snfs = 1;
						fobj->nfs_obj.gnfs = 0;
					}
					copy_file(candidate_path, "nfs.poly"); // so cado can import
					copy_file(candidate_path, "nfs.job"); // so parse_job_file inside nfs_run succeeds
					fobj->nfs_obj.cado_poly_import = 1;
					fobj->nfs_obj.cado_poly_sqside = NEITHER_SPQ;
					free(candidate_path);
				}
				else
				{
					ignore_nfs_job = 0;
				}
				mpz_clear(g);
			}
			else if (errno != ENOENT)
			{
				ignore_nfs_job = 1;
				printf("nfs: unable to check CADO work directory: %s; ignoring nfs job file\n",
					strerror(errno));
			}
		}

		data = ignore_nfs_job ? (FILE*)-1 : fopen(fobj->nfs_obj.job_infile, "r");

		if (data != NULL && data != (FILE*)-1)
		{
			char *substr;
			mpz_t tmpz;
			mpz_t g;

			//read in the number from the job file
			mpz_init(tmpz);
			mpz_init(g);

			// may not be sufficient, in extreme cases...
			if (fgets(tmpstr, 1024, data) == NULL)
				strcpy(tmpstr, "N 0");	// empty savefile: matches no input
			substr = tmpstr + 2;
			mpz_set_str(tmpz, substr, 0);	//auto detect the base

			if (resume_check_input_match(tmpz, fobj->nfs_obj.gmp_n, g, fobj->VFLAG))
			{
				if (fobj->VFLAG > 0)
					printf("nfs: found nfs job file, resuming nfs\n");

				if (fobj->nfs_obj.cadoMsieve)
				{
					int sqside;
					if (ggnfs_to_cado(fobj, tmpz, &sqside))
					{
						fobj->nfs_obj.cado_poly_import = 1;
						fobj->nfs_obj.cado_poly_sqside = sqside;
						if (nfs_poly_file_is_snfs("nfs.poly", tmpz, NULL)) {
							fobj->nfs_obj.snfs = 1;
							fobj->nfs_obj.gnfs = 0;
						}
					}
					else
					{
						printf("nfs: could not import the saved polynomial; CADO-NFS will select one\n");
					}
				}

				// remove any common factor so the input exactly matches
				// the file
				mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, g);
				mpz_set(fobj->N, fobj->nfs_obj.gmp_n);
			}
			mpz_clear(tmpz);
			mpz_clear(g);
			fclose(data);
		}
		else if (data == NULL) {
			data = fopen("nfs.poly", "r");
			if (data != NULL) {
				char *substr;
				mpz_t tmpz;
				mpz_t g;

				//read in the number from the job file
				mpz_init(tmpz);
				mpz_init(g);

				// may not be sufficient, in extreme cases...
				if (fgets(tmpstr, 1024, data) == NULL)
					strcpy(tmpstr, "n: 0");	// empty savefile: matches no input
				substr = tmpstr + 2;
				mpz_set_str(tmpz, substr, 0);	//auto detect the base

				if (resume_check_input_match(tmpz, fobj->nfs_obj.gmp_n, g, fobj->VFLAG))
				{
					if (fobj->VFLAG > 0)
						printf("nfs: found nfs.poly file, resuming nfs\n");

					if (fobj->nfs_obj.cadoMsieve)
					{
						fobj->nfs_obj.cado_poly_import = 1;
						fobj->nfs_obj.cado_poly_sqside = NEITHER_SPQ;
					}
					if (nfs_poly_file_is_snfs("nfs.poly", tmpz, NULL)) {
						fobj->nfs_obj.snfs = 1;
						fobj->nfs_obj.gnfs = 0;
					}

					// remove any common factor so the input exactly matches
					// the file
					mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, g);
					mpz_set(fobj->N, fobj->nfs_obj.gmp_n);
				}
				mpz_clear(tmpz);
				mpz_clear(g);
				fclose(data);
			}
		}
	}

	nfs_run(fobj);

	fobj->nfs_obj.snfs = user_snfs;
	fobj->nfs_obj.gnfs = user_gnfs;
	snfs_clear_detection_cache(fobj);
	return;
}

static void nfs_run(fact_obj_t *fobj)
{
	// expect the input in fobj->nfs_obj.gmp_n
	char *input;
	msieve_obj *obj = NULL;
	char *nfs_args = NULL;
	UNUSED_VAR enum cpu_type cpu = ytools_get_cpu_type();
	mp_t mpN;
	factor_list_t factor_list;
	uint32_t flags = 0;
	nfs_job_t job;
	uint32_t relations_needed = 1;
	uint32_t last_specialq = 0;
	struct timeval stop;	// stop time of this job
	struct timeval start;	// start time of this job
	struct timeval bstop;	// stop time of sieving batch
	struct timeval bstart;	// start time of sieving batch
	struct timeval ustop;	// utility stop time 
	struct timeval ustart;	// utility start time
	double t_time;
	uint32_t pre_batch_rels = 0;
	char tmpstr[GSTR_MAXSIZE];
	char cado_savefile[GSTR_MAXSIZE] = "";
	int process_done;
	enum nfs_state_e nfs_state;
	int initial_cado = 1;

	// clear the job
	memset(&job, 0, sizeof(nfs_job_t));

	obj_ptr = NULL;

	if (nfs_check_special_case(fobj))
	{
		return;
	}

	set_ggnfs_tables(fobj);

	if (fobj->nfs_obj.filearg[0] != '\0')
	{
		if (fobj->VFLAG > 0) printf("test: starting trial sieving\n");
		trial_sieve(fobj);
		return;
	}

	// initialize the flag to watch for interrupts, and set the
	// pointer to the function to call if we see a user interrupt
	NFS_ABORT = 0;
	signal(SIGINT,nfsexit);

	// start a counter for the whole job
	gettimeofday(&start, NULL);
	gettimeofday(&job.jobstart, NULL);
	job.filenumber = 0;

	// nfs state machine:
	input = (char *)malloc(GSTR_MAXSIZE * sizeof(char));
	nfs_state = NFS_STATE_INIT;
	process_done = 0;

	// if there is a supplied snfs cofactor, then that is our main input.  But we 
	// need to keep the original input around because snfs poly generation usually
	// needs to know the original (full) input.
	//if (mpz_cmp_ui(fobj->nfs_obj.snfs_cofactor, 0) > 0)
	//{
	//	mpz_set(fobj->nfs_obj.full_n, fobj->nfs_obj.gmp_n);
	//	mpz_set(fobj->nfs_obj.gmp_n, fobj->nfs_obj.snfs_cofactor);
	//}

	// Used to predict CADO work file names
	// https://gitlab.inria.fr/cado-nfs/cado-nfs/-/blob/master/scripts/cadofactor/toplevel.py?ref_type=heads#L169
	int sizeOfN = gmp_base10(fobj->nfs_obj.gmp_n);
	int cadoPower;
	if (sizeOfN < 200) {
		cadoPower = ((sizeOfN + 2) / 5) * 5;
	} else {
		cadoPower = ((sizeOfN + 5) / 10) * 10;
	}

	while (!process_done)
	{
        char* s;

		switch (nfs_state)
		{
		case NFS_STATE_INIT:
            s = mpz_get_str(NULL, 10, fobj->nfs_obj.gmp_n);
            strcpy(input, s);
            free(s);
			// create an msieve_obj
			// this will initialize the savefile to the outputfile name provided
			obj = msieve_obj_new(input, flags, fobj->nfs_obj.outputfile, fobj->nfs_obj.logfile,
				fobj->nfs_obj.fbfile, fobj->seed1, fobj->seed2, (uint32_t)0, 9,
				(uint32_t)fobj->L1CACHE, (uint32_t)fobj->L2CACHE, 
                (uint32_t)fobj->THREADS, (uint32_t)0, nfs_args);
			fobj->nfs_obj.mobj = obj;
			gmp2mp_t(fobj->nfs_obj.gmp_n, &mpN);
			factor_list_init(&factor_list);
			factor_list_add(obj, &factor_list, &mpN);

			// initialize these before checking existing files.  If poly
			// select is resumed they will be changed by check_existing_files.
			job.last_leading_coeff = 0;
			job.poly_time = 0;
			job.use_max_rels = 0;
			job.snfs = NULL;

			if (fobj->nfs_obj.cadoMsieve) {
				// CADO-NFS takes care of resuming progress
				nfs_state = fobj->nfs_obj.cado_poly_import ?
					NFS_STATE_CADO : NFS_STATE_POLY;
				if (nfs_state == NFS_STATE_CADO) { // read again
					double poly_difficulty = 0.0;
					int poly_is_snfs;

					job.poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
					mpz_poly_init(&job.poly->alg);
					mpz_poly_init(&job.poly->rat);
					mpz_init(job.poly->m);
					parse_job_file(fobj, &job); // this may set job.snfs from a type line
					poly_is_snfs = nfs_poly_file_is_snfs("nfs.poly",
						fobj->nfs_obj.gmp_n, &poly_difficulty);
					if (!fobj->nfs_obj.snfs && poly_is_snfs) {
						fobj->nfs_obj.snfs = 1;
						fobj->nfs_obj.gnfs = 0;
					}
					if (fobj->nfs_obj.snfs || job.snfs != NULL) {
						if (job.snfs == NULL) {
							job.snfs = (snfs_t*)malloc(sizeof(snfs_t));
							snfs_init(job.snfs);
						}
						if (job.snfs->poly != job.poly) {
							mpz_polys_free(job.snfs->poly);
							free(job.snfs->poly);
							job.snfs->poly = job.poly;
						}
						mpz_set(job.snfs->n, fobj->nfs_obj.gmp_n);
						if (job.snfs->difficulty <= 0.0) {
							if (poly_is_snfs && poly_difficulty > 0.0)
								job.snfs->difficulty = poly_difficulty;
							else
								job.snfs->difficulty =
									(double)gmp_base10(fobj->nfs_obj.gmp_n);
							job.snfs->sdifficulty = job.snfs->difficulty;
						}
						{
							int coeff;
							for (coeff = (int)job.poly->alg.degree;
								coeff >= 0; coeff--)
								mpz_set(job.snfs->c[coeff],
									job.poly->alg.coeff[coeff]);
						}
					}
				}
				break;
			} else {
				// determine what to do next based on the state of various files.
				// this will set job.current_rels if it finds any
				nfs_state = check_existing_files(fobj, &last_specialq, &job);
			}

			// before we get started, check to make sure we can find ggnfs sievers
			// if we are going to be doing sieving
            if (!fobj->nfs_obj.cadoMsieve && check_for_sievers(fobj, 1) == 1)
            {
                nfs_state = NFS_STATE_DONE;
            }

            if ((fobj->VFLAG >= 0) && (nfs_state != NFS_STATE_DONE))
            {
                gmp_printf("nfs: commencing nfs on c%d: %Zd\n",
                    gmp_base10(fobj->nfs_obj.gmp_n), fobj->nfs_obj.gmp_n);
				//if (mpz_cmp_ui(fobj->nfs_obj.snfs_cofactor, 0) > 0)
				//{
				//	gmp_printf("nfs: snfs full input is c%d: %Zd\n",
				//		gmp_base10(fobj->nfs_obj.full_n), fobj->nfs_obj.full_n);
				//}
            }

            if (nfs_state != NFS_STATE_DONE)
            {
                char* s_in = mpz_get_str(NULL, 10, fobj->nfs_obj.gmp_n);
                logprint_oc(fobj->flogname, "a", "nfs: commencing nfs on c%d: %s\n",
                    gmp_base10(fobj->nfs_obj.gmp_n), s_in);

				free(s_in);

				//if (mpz_cmp_ui(fobj->nfs_obj.snfs_cofactor, 0) > 0)
				//{
				//	s = mpz_get_str(NULL, 10, fobj->nfs_obj.full_n);
				//	logprint_oc(fobj->flogname, "a", "nfs: snfs full input is c%d: %Zd\n",
				//		gmp_base10(fobj->nfs_obj.full_n), s);
				//
				//	free(s);
				//}
            }

			break;
		case NFS_STATE_POLY:

			logprint_oc(fobj->flogname, "a", "Entering nfs phase: NFS_STATE_POLY;  "
				"nfs_phases = %u, gnfs flag = %u, snfs flag = %u\n", fobj->nfs_obj.nfs_phases,
				fobj->nfs_obj.gnfs, fobj->nfs_obj.snfs);

			if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_POLY))
			{
				mpz_t orig_n;
				int snfs_status = 0;
				int check_gnfs = 0;
				int use_snfs = 0;

				mpz_init(orig_n);
				mpz_set(orig_n, fobj->nfs_obj.gmp_n);

				// if gnfs was not specifically called for
				if (!fobj->nfs_obj.gnfs)
				{
					// try to build and optimize (if found) a SNFS poly
					snfs_status = snfs_choose_poly(fobj, &job, NULL, 1);
				}
				snfs_clear_detection_cache(fobj);

				if (mpz_cmp(orig_n, fobj->nfs_obj.gmp_n) != 0)
				{
					// the number changed during snfs poly detection,
					// i.e., it was algebraically factored.  Need
					// to reevaluate the input against GNFS/SIQS xovers.
					check_gnfs = 1;
				}

				mpz_clear(orig_n);

				if (snfs_status == -2)
				{
					// primitive factor detection reduced the input
					// to a (probable) prime number.  We are done.
					nfs_state = NFS_STATE_CLEANUP;
					break;
				}

				if (fobj->VFLAG > 1)
				{
					printf("nfs: snfs poly find flags are\n\tsnfs found = %d\n"
						"\tgnfs specified = %d\n\tsnfs found, better by gnfs = %d\n"
						"\tsnfs specified = %d\n\tsnfs algebraic factor removed, recheck xovers = %d\n",
						(job.snfs != NULL), fobj->nfs_obj.gnfs, snfs_status == -1,
						fobj->nfs_obj.snfs, check_gnfs);
				}

				// sort out what kind of job this is going to be.
				if ((job.snfs == NULL) || (snfs_status == 0) || fobj->nfs_obj.gnfs)
				{
					// for sure not snfs.
					if (fobj->nfs_obj.snfs)
					{
						// if the user explicitly wants to run snfs then this is an error.
						{
							printf("nfs: failed to find snfs polynomial!\n");
							printf("nfs: removing the -snfs option could allow the number to be "
								"completed by GNFS or SIQS\n");
							exit(-1);
						}
					}

					// for sure not snfs.  check if siqs or gnfs.
					// The polynomial-search parameter tables start at 80
					// digits (params_deg4 in nfs_poly.c) and the search
					// compares log10(n) against that, so an input needs at
					// least 81 decimal digits.  Below that there are no norm
					// bounds to search with and the code underneath aborts
					// the whole program; send these to SIQS instead of the
					// crossover, which is only about which method is faster.
					if (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) < NFS_GNFS_POLY_MIN_DIGITS)
					{
						if (fobj->VFLAG >= 0)
						{
							printf("nfs: input of size %d is below the GNFS polynomial-search "
								"minimum of %d digits, using siqs\n",
								(int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10),
								NFS_GNFS_POLY_MIN_DIGITS);
							fflush(stdout);
						}

						logprint_oc(fobj->flogname, "a",
							"nfs: input of size %d is below the GNFS polynomial-search "
							"minimum of %d digits, using siqs\n",
							(int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10),
							NFS_GNFS_POLY_MIN_DIGITS);

						mpz_set(fobj->qs_obj.gmp_n, fobj->nfs_obj.gmp_n);
						SIQS(fobj);
						mpz_set(fobj->nfs_obj.gmp_n, fobj->qs_obj.gmp_n);

						nfs_state = NFS_STATE_CLEANUP;
						break;
					}

					if (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) < fobj->autofact_obj.qs_gnfs_xover)
					{
						if (fobj->VFLAG >= 0)
						{
							printf("nfs: non-snfs input of size %d is better done by siqs\n",
								(int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));
							fflush(stdout);
						}

						logprint_oc(fobj->flogname, "a",
							"nfs: non-snfs input of size %d is better done by siqs\n",
							(int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));

						mpz_set(fobj->qs_obj.gmp_n, fobj->nfs_obj.gmp_n);
						SIQS(fobj);
						mpz_set(fobj->nfs_obj.gmp_n, fobj->qs_obj.gmp_n);

						nfs_state = NFS_STATE_CLEANUP;
						break;
					}
				}
				else if (snfs_status == -1)
				{
					// found snfs poly but gnfs seems better according to snfs_choose_poly.
					if (fobj->VFLAG >= 0)
					{
						printf("nfs: input snfs form is better done by gnfs: "
							"difficulty = %1.2f, size = %d, actual size = %d\n",
							job.snfs->difficulty, est_gnfs_size(&job),
							(int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));
						fflush(stdout);
					}

					logprint_oc(fobj->flogname, "a", "nfs: input snfs form is better done by gnfs"
						": difficulty = %1.2f, size = %d, actual size = %d\n",
						job.snfs->difficulty, est_gnfs_size(&job), (int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));

					// get rid of the snfs poly since we'll be proceeding with gnfs.
					snfs_clear(job.snfs);
					free(job.snfs);
					job.snfs = NULL;

					// choose between qs and gnfs
					if (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) < fobj->autofact_obj.qs_gnfs_xover)
					{
						mpz_set(fobj->qs_obj.gmp_n, fobj->nfs_obj.gmp_n);
						SIQS(fobj);
						mpz_set(fobj->nfs_obj.gmp_n, fobj->qs_obj.gmp_n);

						nfs_state = NFS_STATE_CLEANUP;
						break;
					}
				}
				else if (check_gnfs)
				{
					// found snfs polynomial but algebraic factors were removed.
					// check if what's left is better by gnfs or siqs.

					// check if this is really a siqs job (unless snfs was requested)
					if (!fobj->nfs_obj.snfs &&
						(mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) < fobj->autofact_obj.qs_snfs_xover))
					{
						if (fobj->VFLAG >= 0)
						{
							printf("nfs: input snfs form is better done by siqs: "
								"difficulty = %1.2f, size = %d, actual size = %d\n",
								job.snfs->difficulty, est_gnfs_size(&job),
								(int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));
							fflush(stdout);
						}

						logprint_oc(fobj->flogname, "a", "nfs: input snfs form is better done by siqs"
							": difficulty = %1.2f, size = %d, actual size = %d\n",
							job.snfs->difficulty, est_gnfs_size(&job), (int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));

						mpz_set(fobj->qs_obj.gmp_n, fobj->nfs_obj.gmp_n);
						SIQS(fobj);
						mpz_set(fobj->nfs_obj.gmp_n, fobj->qs_obj.gmp_n);

						nfs_state = NFS_STATE_CLEANUP;
						break;
					}
					else if (!fobj->nfs_obj.snfs &&
						(est_gnfs_size(&job) > (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) + 3)))
					{
						if (fobj->VFLAG >= 0)
						{
							printf("nfs: input snfs form is better done by gnfs after algebraic reduction: "
								"difficulty = %1.2f, size = %d, actual size = %d\n",
								job.snfs->difficulty, est_gnfs_size(&job), (int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));
						}
						logprint_oc(fobj->flogname, "a", "nfs: input snfs form is better done by gnfs after algebraic reduction"
							": difficulty = %1.2f, size = %d, actual size = %d\n",
							job.snfs->difficulty, est_gnfs_size(&job), (int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));

						// get rid of the snfs poly since we'll be proceeding with gnfs.
						snfs_clear(job.snfs);
						free(job.snfs);
						job.snfs = NULL;
					}
					else
					{
						// algebraic factors were removed and snfs is still the
						// best method for what is left.  (This case used to fall
						// through without marking the job as snfs, which started
						// gnfs poly selection after the snfs poly was chosen.)
						use_snfs = 1;
					}
				}
				else
				{
					use_snfs = 1;
				}

				if (use_snfs)
				{
					// this will be a snfs job.
					fobj->nfs_obj.snfs = 1;
					mpz_set(fobj->nfs_obj.gmp_n, job.snfs->n);

					// copy snfs->n to the input string
					s = mpz_get_str(NULL, 10, fobj->nfs_obj.gmp_n);
					strcpy(input, s);
					free(s);
				}

				// snfs form detection may have reduced the input by removing
				// algebraic factors.  msieve's view of the number (the obj,
				// mpN and its factor list, all set up in NFS_STATE_INIT) must
				// follow, or gnfs poly selection runs on the original number.
				s = mpz_get_str(NULL, 10, fobj->nfs_obj.gmp_n);
				if ((obj != NULL) && (strcmp(s, obj->input) != 0))
				{
					strcpy(input, s);
					msieve_obj_free(obj);
					obj = msieve_obj_new(input, flags, fobj->nfs_obj.outputfile, fobj->nfs_obj.logfile,
						fobj->nfs_obj.fbfile, fobj->seed1, fobj->seed2, (uint32_t)0, 9,
						(uint32_t)fobj->L1CACHE, (uint32_t)fobj->L2CACHE,
						(uint32_t)fobj->THREADS, (uint32_t)0, nfs_args);
					fobj->nfs_obj.mobj = obj;
					gmp2mp_t(fobj->nfs_obj.gmp_n, &mpN);
					factor_list_init(&factor_list);
					factor_list_add(obj, &factor_list, &mpN);
				}
				free(s);

				if (fobj->nfs_obj.snfs == 0)
				{
					// prepare for gnfs polyselect
					job.alambda = 0.0;
					job.rlambda = 0.0;
					job.lpba = 0;
					job.lpbr = 0;
					job.mfba = 0;
					job.mfbr = 0;
					job.alim = 0;
					job.rlim = 0;
					fobj->nfs_obj.siever = 0;

					if (fobj->nfs_obj.cadoMsieve) {
						// Let CADO-NFS find the poly
						nfs_state = NFS_STATE_CADO;
						break;
					}

					// init job.poly for gnfs
					job.poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
					if (job.poly == NULL)
					{
						printf("nfs: couldn't allocate memory!\n");
						exit(-1);
					}
					mpz_polys_init(job.poly);
					job.poly->rat.degree = 1; // maybe way off in the future this isn't true
					// assume gnfs for now
					job.poly->side = ALGEBRAIC_SPQ;
					job.poly->size = (double)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10);

					gettimeofday(&ustart, NULL);
					do_msieve_polyselect(fobj, obj, &job, &mpN, &factor_list);
					gettimeofday(&ustop, NULL);
					t_time = ytools_difftime(&ustart, &ustop);
					fobj->nfs_obj.poly_time += t_time;
				}
			}

			nfs_state = NFS_STATE_SIEVE;
			break;

		case NFS_STATE_SIEVE:
			if (fobj->nfs_obj.cadoMsieve) {
				nfs_state = NFS_STATE_CADO;
				break;
			}

			logprint_oc(fobj->flogname, "a", "Entering nfs phase: NFS_STATE_SIEVE with "
				"nfs_phases = %u\n", fobj->nfs_obj.nfs_phases);

			pre_batch_rels = job.current_rels;
			gettimeofday(&bstart, NULL);

			// sieve if the user has requested to (or by default).  else,
			// set the done sieving flag.  this will prevent some infinite loops,
			// for instance if we only want to post-process, but filtering 
			// doesn't produce a matrix.  if we don't want to sieve in that case,
			// then we're done.
            if (((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
                (fobj->nfs_obj.nfs_phases & NFS_PHASE_SIEVE)) &&
                !(fobj->nfs_obj.nfs_phases & NFS_DONE_SIEVING))
            {
                // this is not a threadpool, so there can be imbalances between
                // threads on multi-threaded runs where we end up waiting
                // for the last one to finish.
                // todo: make do_sieving a threadpool that incorporates the 
                // logic below (including timeout!) and the logic of NFS_STATE_FILTCHECK 
                // so that we can keep sieving until it is actually time to
                // filter.

				gettimeofday(&ustart, NULL);
                do_sieving_nfs(fobj, &job);
				gettimeofday(&ustop, NULL);
				t_time = ytools_difftime(&ustart, &ustop);
				fobj->nfs_obj.sieve_time += t_time;
            }
            else
            {
                fobj->nfs_obj.nfs_phases |= NFS_DONE_SIEVING;
            }

			// if this has been previously marked, then go ahead and exit.
            if (fobj->nfs_obj.nfs_phases & NFS_DONE_SIEVING)
            {
                process_done = 1;
            }
			
			// if user specified -ns with a fixed start and range,
			// then mark that we're done sieving.  
			if (fobj->nfs_obj.rangeq > 0)
			{
				// we're done sieving the requested range, but there may be
				// more phases to check, so don't exit yet
				fobj->nfs_obj.nfs_phases |= NFS_DONE_SIEVING;
			}
				
			// then move on to the next phase
			nfs_state = NFS_STATE_FILTCHECK;

			break;

		case NFS_STATE_CADO: {

			gmp_printf("nfs: commencing cado-msieve nfs on c%d: %s\n", strlen(input), input);

#if defined(WIN32) || defined(_WIN64)
			printf("cadoMsieve is not available on Windows! Bailing\n");
			exit(-1);
#else
			char cado_root[GSTR_MAXSIZE];
			char cado_script[GSTR_MAXSIZE];
			char cado_replay[GSTR_MAXSIZE];
			char workdir[4097];
			char cwdBuf[4097];
			char hostname[256];
			char cado_prefix[GSTR_MAXSIZE];
			char cado_poly[GSTR_MAXSIZE];
			char cado_purged[GSTR_MAXSIZE];
			char cado_history[GSTR_MAXSIZE];
			char cado_index[GSTR_MAXSIZE];
			char cado_cycle[GSTR_MAXSIZE];
			char replay_cycle[GSTR_MAXSIZE];
			char syscmd[8192];
			char buffer[1024];
			struct stat purge_stat;
			struct stat prefix_stat;
			struct stat cycle_stat;
			int nrclients;
			int n;
			int cado_sqside;

			if (fobj->nfs_obj.cado_prefix[0] != '\0') {
				const char *base;
				n = snprintf(cado_prefix, sizeof(cado_prefix), "%s",
						fobj->nfs_obj.cado_prefix);
				if (n < 0 || (size_t)n >= sizeof(cado_prefix)) {
					printf("nfs: CADO prefix path is too long\n");
					exit(-1);
				}
				base = strrchr(cado_prefix, '/');
				base = (base != NULL) ? base + 1 : cado_prefix;
				if (base[0] == 'c' && isdigit((unsigned char)base[1]))
					cadoPower = atoi(base + 1);
			}
			else {
				if (job.snfs != NULL) {
					int equiv = est_gnfs_size(&job);
					if (equiv > 0 && equiv < 999999) {
						cadoPower = equiv;
						cadoPower -= cadoPower % 5;
					}
				}
				n = snprintf(cado_prefix, sizeof(cado_prefix),
						"cadoWorkdir/c%d", cadoPower);
				if (n < 0 || (size_t)n >= sizeof(cado_prefix)) {
					printf("nfs: CADO prefix path is too long\n");
					exit(-1);
				}
			}

			n = snprintf(cado_root, sizeof(cado_root), "%s",
					fobj->nfs_obj.cado_dir);
			if (n < 0 || (size_t)n >= sizeof(cado_root)) {
				printf("nfs: CADO directory path is too long\n");
				exit(-1);
			}
			while (n > 1 && cado_root[n - 1] == '/')
				cado_root[--n] = '\0';

			if (snprintf(cado_script, sizeof(cado_script),
					"%s/cado-nfs.py", cado_root) >=
							(int)sizeof(cado_script) ||
			    snprintf(cado_poly, sizeof(cado_poly), "%s.poly",
					cado_prefix) >= (int)sizeof(cado_poly) ||
			    snprintf(cado_purged, sizeof(cado_purged),
					"%s.purged", cado_prefix) >=
							(int)sizeof(cado_purged) ||
			    snprintf(cado_history, sizeof(cado_history),
					"%s.history", cado_prefix) >=
							(int)sizeof(cado_history) ||
			    snprintf(cado_index, sizeof(cado_index), "%s.index",
					cado_prefix) >= (int)sizeof(cado_index) ||
			    snprintf(cado_savefile, sizeof(cado_savefile), "%s",
					cado_prefix) >= (int)sizeof(cado_savefile) ||
			    snprintf(cado_cycle, sizeof(cado_cycle), "%s.cyc",
					cado_prefix) >= (int)sizeof(cado_cycle) ||
			    snprintf(replay_cycle, sizeof(replay_cycle), "%s.cyc",
					fobj->nfs_obj.outputfile) >=
							(int)sizeof(replay_cycle)) {
				printf("nfs: CADO output path is too long\n");
				exit(-1);
			}
			if (getcwd(cwdBuf, sizeof(cwdBuf)) == NULL ||
			    gethostname(hostname, sizeof(hostname)) != 0) {
				printf("nfs: unable to determine CADO work paths\n");
				exit(-1);
			}
			hostname[sizeof(hostname) - 1] = '\0';
			if (snprintf(workdir, sizeof(workdir),
					"%s/cadoWorkdir", cwdBuf) >=
							(int)sizeof(workdir) ||
			    snprintf(cado_replay, sizeof(cado_replay),
					"%s/build/%s/filter/replay", cado_root,
					hostname) >= (int)sizeof(cado_replay)) {
				printf("nfs: CADO work path is too long\n");
				exit(-1);
			}

			checkFilePresence(cado_script);
			checkFilePresence(fobj->nfs_obj.convert_poly_path);
			checkFilePresence(cado_replay);

			nrclients = (int)(((uint32_t)fobj->num_threads / 2u) +
						((uint32_t)fobj->num_threads % 2u));
			n = snprintf(syscmd, sizeof(syscmd),
					"\"%s\" \"%s/parameters/factor/params.c%d\" "
					"N=%s slaves.nrclients=%d "
					"slaves.hostnames=localhost tasks.gzip=0 "
					"tasks.filter.merge.skip=0 "
					"tasks.linalg.run=false "
					"slaves.downloadretry=1 ",
					cado_script, cado_root, cadoPower, input,
					nrclients);
			if (n < 0 || (size_t)n >= sizeof(syscmd)) {
				printf("nfs: CADO command is too long\n");
				exit(-1);
			}
			if (!initial_cado && job.min_rels != 0) {
				size_t command_len = strlen(syscmd);
				n = snprintf(syscmd + command_len,
						sizeof(syscmd) - command_len,
						"tasks.sieve.rels_wanted=%u ",
						(unsigned int)job.min_rels);
				if (n < 0 || (size_t)n >=
						sizeof(syscmd) - command_len) {
					printf("nfs: CADO command is too long\n");
					exit(-1);
				}
				initial_cado = 0;
			}

			if (fobj->nfs_obj.sq_side != 0)
				cado_sqside = fobj->nfs_obj.sq_side > 0 ?
					ALGEBRAIC_SPQ : RATIONAL_SPQ;
			else if (fobj->nfs_obj.cado_poly_import)
				cado_sqside = fobj->nfs_obj.cado_poly_sqside;
			else if (job.snfs != NULL)
				cado_sqside = job.snfs->poly->side == RATIONAL_SPQ ?
					RATIONAL_SPQ : ALGEBRAIC_SPQ;
			else
				cado_sqside = NEITHER_SPQ;

			if (fobj->nfs_obj.cado_poly_import) {
				size_t command_len = strlen(syscmd);
				n = snprintf(syscmd + command_len,
						sizeof(syscmd) - command_len,
						"tasks.polyselect.import=nfs.poly ");
				if (n < 0 || (size_t)n >=
						sizeof(syscmd) - command_len) {
					printf("nfs: CADO command is too long\n");
					exit(-1);
				}
			}
			else if (job.snfs != NULL) {
				FILE *poly = fopen("nfs.poly", "w");
				size_t used = 0;
				if (poly == NULL) {
					printf("nfs: unable to create nfs.poly\n");
					exit(-1);
				}
				n = snprintf(buffer, sizeof(buffer),
						"n: %s\nskew: %f\n", input,
						job.snfs->poly->skew);
				if (n < 0 || (size_t)n >= sizeof(buffer)) {
					fclose(poly);
					printf("nfs: SNFS polynomial is too large\n");
					exit(-1);
				}
				used = (size_t)n;
				for (int deg = MAX_POLY_DEGREE; deg >= 0; deg--) {
					s = mpz_get_str(NULL, 10, job.snfs->c[deg]);
					n = snprintf(buffer + used, sizeof(buffer) - used,
							"c%d: %s\n", deg, s);
					free(s);
					if (n < 0 || (size_t)n >= sizeof(buffer) - used) {
						fclose(poly);
						printf("nfs: SNFS polynomial is too large\n");
						exit(-1);
					}
					used += (size_t)n;
				}
				for (int deg = 1; deg >= 0; deg--) {
					s = mpz_get_str(NULL, 10,
							job.snfs->poly->rat.coeff[deg]);
					n = snprintf(buffer + used, sizeof(buffer) - used,
							"Y%d: %s\n", deg, s);
					free(s);
					if (n < 0 || (size_t)n >= sizeof(buffer) - used) {
						fclose(poly);
						printf("nfs: SNFS polynomial is too large\n");
						exit(-1);
					}
					used += (size_t)n;
				}
				{
					size_t written = fwrite(buffer, 1, used, poly);
					int close_status = fclose(poly);
					if (written != used || close_status != 0) {
						printf("nfs: unable to write nfs.poly\n");
						exit(-1);
					}
				}
				{
					size_t command_len = strlen(syscmd);
					n = snprintf(syscmd + command_len,
						sizeof(syscmd) - command_len,
						"tasks.polyselect.import=nfs.poly ");
					if (n < 0 || (size_t)n >=
							sizeof(syscmd) - command_len) {
						printf("nfs: CADO command is too long\n");
						exit(-1);
					}
				}
			}

			if (cado_sqside != NEITHER_SPQ) {
				size_t command_len = strlen(syscmd);
				n = snprintf(syscmd + command_len,
						sizeof(syscmd) - command_len,
						"tasks.sieve.sqside=%d ",
						cado_sqside == ALGEBRAIC_SPQ);
				if (n < 0 || (size_t)n >=
						sizeof(syscmd) - command_len) {
					printf("nfs: CADO command is too long\n");
					exit(-1);
				}
			}

			{
				size_t command_len = strlen(syscmd);
				n = snprintf(syscmd + command_len,
						sizeof(syscmd) - command_len,
						"-w \"%s\"", workdir);
				if (n < 0 || (size_t)n >=
						sizeof(syscmd) - command_len) {
					printf("nfs: CADO command is too long\n");
					exit(-1);
				}
			}

			printf("nfs: calling cado-nfs through merge, before replay\n");
			printf("nfs: cmdline: %s\n", syscmd);
			if (system(syscmd) != 0) {
				printf("nfs: cado-nfs failed\n");
				exit(-1);
			}
			fobj->nfs_obj.cado_poly_import = 0;

			checkFilePresence(cado_poly);
			checkFilePresence(cado_purged);
			checkFilePresence(cado_history);
			checkFilePresence(cado_index);

			n = snprintf(syscmd, sizeof(syscmd),
					"\"%s\" -of msieve < \"%s\" > \"%s\"",
					fobj->nfs_obj.convert_poly_path, cado_poly,
					fobj->nfs_obj.fbfile);
			if (n < 0 || (size_t)n >= sizeof(syscmd)) {
				printf("nfs: convert_poly command is too long\n");
				exit(-1);
			}
			printf("nfs: converting CADO polynomial for Msieve\n");
			if (system(syscmd) != 0) {
				printf("nfs: convert_poly failed\n");
				exit(-1);
			}
			checkFilePresence(fobj->nfs_obj.fbfile);

			n = snprintf(syscmd, sizeof(syscmd),
					"\"%s\" -purged \"%s\" -his \"%s\" "
					"-index \"%s\" -out \"%s\" "
					"-for_msieve -skip 0",
					cado_replay, cado_purged, cado_history,
					cado_index, replay_cycle);
			if (n < 0 || (size_t)n >= sizeof(syscmd)) {
				printf("nfs: CADO replay command is too long\n");
				exit(-1);
			}
			printf("nfs: replaying CADO filtering output for Msieve\n");
			if (system(syscmd) != 0) {
				printf("nfs: CADO replay failed\n");
				exit(-1);
			}
			checkFilePresence(replay_cycle);

			/* On a CADO-filtered job the raw replay file has the
			   unreduced CADO column order/count. The MSieve matrix,
			   reduced cycle list (.cyc) and dependency list (.dep)
			   all share the reduced order instead. Resuming LA or
			   running only the square root must not overwrite the
			   reduced cycle file with the raw replay output. */
			{
				int preserve_reduced_cycles =
					((fobj->nfs_obj.nfs_phases & NFS_PHASE_LA_RESUME) != 0) ||
					(((fobj->nfs_obj.nfs_phases & NFS_PHASE_LA) == 0) &&
					 ((fobj->nfs_obj.nfs_phases & NFS_PHASE_SQRT) != 0));
				if (!preserve_reduced_cycles ||
				    stat(cado_cycle, &cycle_stat) != 0) {
					copy_file(replay_cycle, cado_cycle);
				}
				else if (fobj->VFLAG > 0) {
					printf("nfs: preserving reduced cycle file %s\n",
						cado_cycle);
				}
			}
			char *purged_absolute_path = realpath(cado_purged, NULL);

			if (lstat(cado_savefile, &prefix_stat) == 0) {
				if (stat(cado_savefile, &prefix_stat) != 0 ||
				    stat(cado_purged, &purge_stat) != 0 ||
				    prefix_stat.st_dev != purge_stat.st_dev ||
				    prefix_stat.st_ino != purge_stat.st_ino) {
					printf("nfs: CADO savefile path already exists "
						"and is not the purged file: %s\n",
						cado_savefile);
					exit(-1);
				}
			}
			else if (errno != ENOENT || symlink(purged_absolute_path,
								cado_savefile) != 0) {
				printf("nfs: unable to link CADO purge file as "
					"Msieve savefile: %s\n", purged_absolute_path);
				exit(-1);
			}
			free(purged_absolute_path);

			flags = MSIEVE_FLAG_USE_LOGFILE |
					MSIEVE_FLAG_NFS_LA |
					MSIEVE_FLAG_NFS_SQRT;
			if (fobj->VFLAG > 0)
				flags |= MSIEVE_FLAG_LOG_TO_STDOUT;
			nfs_args = "cado_filter=1";
			msieve_obj_free(obj);
			obj = msieve_obj_new(input, flags, cado_savefile,
					fobj->nfs_obj.logfile, fobj->nfs_obj.fbfile,
					fobj->seed1, fobj->seed2, (uint32_t)0, 9,
					(uint32_t)fobj->L1CACHE,
					(uint32_t)fobj->L2CACHE,
					(uint32_t)fobj->THREADS, (uint32_t)0,
					nfs_args);
			fobj->nfs_obj.mobj = obj;
			nfs_state = NFS_STATE_LINALG;
			break;
#endif
		}

		case NFS_STATE_FILTER:

			// if we've flagged not to do filtering, then assume we have
			// enough relations and move on to linear algebra
			if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_FILTER))
			{
				gettimeofday(&ustart, NULL);
				relations_needed = do_msieve_filtering(fobj, obj, &job);
				gettimeofday(&ustop, NULL);
				t_time = ytools_difftime(&ustart, &ustop);
				fobj->nfs_obj.filter_time += t_time;
			}
			else
				relations_needed = 0;

			if (relations_needed == 0)
				nfs_state = NFS_STATE_LINALG;
			else
			{
				// if we filtered, but didn't produce a matrix, raise the target
				// min rels by a few percent.  this will prevent too frequent
				// filtering attempts while allowing the q_batch size to remain small.
				if (job.current_rels > job.min_rels)
					job.min_rels = (uint32_t)(job.current_rels * fobj->nfs_obj.filter_min_rels_nudge);
				else
					job.min_rels = (uint32_t)(job.min_rels * fobj->nfs_obj.filter_min_rels_nudge);

				if (fobj->VFLAG > 0)
					printf("nfs: raising min_rels by %1.2f percent to %u\n", 
					100*(fobj->nfs_obj.filter_min_rels_nudge-1), job.min_rels);

				logprint_oc(fobj->flogname, "a", "nfs: raising min_rels by %1.2f percent to %u\n", 
					100*(fobj->nfs_obj.filter_min_rels_nudge-1), job.min_rels);

				nfs_state = NFS_STATE_SIEVE;
			}

            if (fobj->VFLAG > 0)
            {
                gettimeofday(&stop, NULL);
                t_time = ytools_difftime(&start, &stop);
                printf("Elapsed time is now %6.4f seconds.\n", t_time);
            }

			break;

		case NFS_STATE_LINALG:

			if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_LA) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_LA_RESUME))
			{
				// msieve: build matrix
				flags = 0;
				flags = flags | MSIEVE_FLAG_USE_LOGFILE;
				if (fobj->VFLAG > 0)
					flags = flags | MSIEVE_FLAG_LOG_TO_STDOUT;
				flags = flags | MSIEVE_FLAG_NFS_LA;
				if (fobj->nfs_obj.cadoMsieve)
					flags |= MSIEVE_FLAG_NFS_SQRT;

				// add restart flag if requested
				if (fobj->nfs_obj.nfs_phases & NFS_PHASE_LA_RESUME)
					flags |= MSIEVE_FLAG_NFS_LA_RESTART;

				obj->flags = flags;

				if (fobj->VFLAG >= 0)
					printf("nfs: commencing msieve linear algebra\n");

				logprint_oc(fobj->flogname, "a", "nfs: commencing msieve linear algebra\n");

				// use a different number of threads for the LA, if requested
				if (fobj->LATHREADS > 0)
				{
					msieve_obj_free(obj);
					obj = msieve_obj_new(input, flags,
						fobj->nfs_obj.cadoMsieve ?
							cado_savefile : fobj->nfs_obj.outputfile,
						fobj->nfs_obj.logfile,
						fobj->nfs_obj.fbfile, fobj->seed1, fobj->seed2, (uint32_t)0, 9,
						(uint32_t)fobj->L1CACHE, (uint32_t)fobj->L2CACHE,
                        (uint32_t)fobj->LATHREADS, (uint32_t)0, nfs_args);
					fobj->nfs_obj.mobj = obj;
				}

				// try this hack - store a pointer to the msieve obj so that
				// we can change a flag on abort in order to interrupt the LA.
				obj_ptr = obj;

				gettimeofday(&ustart, NULL);
				nfs_solve_linear_system(obj, fobj->nfs_obj.gmp_n);
				gettimeofday(&ustop, NULL);
				t_time = ytools_difftime(&ustart, &ustop);
				fobj->nfs_obj.la_time += t_time;
				

				if (obj_ptr->flags & MSIEVE_FLAG_STOP_SIEVING)
					nfs_state = NFS_STATE_DONE;
				else
				{
					// check for a .dat.deps file.  if we don't have one, assume
					// its because the job was way oversieved and only trivial
					// dependencies were found.  try again from filtering with
					// 20% less relations.
					FILE *t;
					sprintf(tmpstr, "%s.dep", obj->savefile.name);
					if ((t = fopen(tmpstr, "r")) == NULL)
					{
						if (fobj->nfs_obj.cadoMsieve)
						{
							printf("nfs: CADO replay produced no dependency file\n");
							fobj->flags |= FACTOR_INTERRUPT;
							nfs_state = NFS_STATE_DONE;
						}
						else if (job.use_max_rels > 0)
						{
							// we've already tried again with an attempted fix to the trivial
							// dependencies problem, so either that wasn't the problem or
							// it didn't work.  either way, give up.
							printf("nfs: no dependency file retry failed\n");
							fobj->flags |= FACTOR_INTERRUPT;
							nfs_state = NFS_STATE_DONE;
						}
						else
						{
							// this should be sufficient to produce a matrix, but not too much
							// to trigger the assumed failure mode.							
							if (job.min_rels == 0)
							{
								// if min_rels is not set, then we need to parse the .job file to compute it.
								parse_job_file(fobj, &job);
								nfs_set_min_rels(&job);
							}
							
							job.use_max_rels = (uint32_t)(job.current_rels * 0.8); // job.min_rels * 1.5;
							printf("nfs: no dependency file found - trying again with %u relations\n",
								job.use_max_rels);
							nfs_state = NFS_STATE_FILTER;
						}
					}
					else
					{
						fclose(t);
						nfs_state = NFS_STATE_SQRT;
					}
				}

				// set the msieve threads back to where it was if we used
				// a different amount for linalg
				if (fobj->LATHREADS > 0)
				{
					msieve_obj_free(obj);
					obj = msieve_obj_new(input, flags,
						fobj->nfs_obj.cadoMsieve ?
							cado_savefile : fobj->nfs_obj.outputfile,
						fobj->nfs_obj.logfile,
						fobj->nfs_obj.fbfile, fobj->seed1, fobj->seed2, (uint32_t)0, 9,
						(uint32_t)fobj->L1CACHE, (uint32_t)fobj->L2CACHE, 
                        (uint32_t)fobj->THREADS, (uint32_t)0, nfs_args);
					fobj->nfs_obj.mobj = obj;
				}

				obj_ptr = NULL;
			}
			else // not doing linalg
				nfs_state = NFS_STATE_SQRT;

            if (fobj->VFLAG > 0)
            {
                gettimeofday(&stop, NULL);
                t_time = ytools_difftime(&start, &stop);
                printf("Elapsed time is now %6.4f seconds.\n", t_time);
            }
			break;

		case NFS_STATE_SQRT:

            // TODO:
            // when the input has more than 2 factors we can continue 
            // with dependencies until the input is completely factored.
            // as it is now, we stop after the first one, potentially leaving
            // a significant number behind (and deleting all data so that
            // it can't be found manually either).

			if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_SQRT))
			{
				uint32_t retcode;

				// msieve: find factors
				flags = 0;
				flags = flags | MSIEVE_FLAG_USE_LOGFILE;
				if (fobj->VFLAG > 0)
					flags = flags | MSIEVE_FLAG_LOG_TO_STDOUT;
				flags = flags | MSIEVE_FLAG_NFS_SQRT;
				obj->flags = flags;

				if (fobj->VFLAG >= 0)
					printf("nfs: commencing msieve sqrt\n");

				logprint_oc(fobj->flogname, "a", "nfs: commencing msieve sqrt\n");

				// try this hack - store a pointer to the msieve obj so that
				// we can change a flag on abort in order to interrupt the sqrt.
				//gmp_printf("\tgmp_n         = %Zd\n", fobj->nfs_obj.gmp_n);
				//if (fobj->nfs_obj.snfs && (job.snfs != NULL))
				//{
				//	gmp_printf("\tsnfs->n       = %Zd\n", job.snfs->n);
				//}
				gmp_sprintf(obj->input, "%Zd", fobj->nfs_obj.gmp_n);
				obj_ptr = obj;

				gettimeofday(&ustart, NULL);
				retcode = nfs_find_factors(obj, fobj->nfs_obj.gmp_n, &factor_list);
				gettimeofday(&ustop, NULL);
				t_time = ytools_difftime(&ustart, &ustop);
				fobj->nfs_obj.sqrt_time += t_time;

				obj_ptr = NULL;

				if (retcode)
				{
					extract_factors(&factor_list,fobj);

					if (mpz_cmp_ui(fobj->nfs_obj.gmp_n, 1) == 0)
						nfs_state = NFS_STATE_CLEANUP;		//completely factored, clean up everything
					else
						nfs_state = NFS_STATE_DONE;		//not factored completely, keep files and stop
				}
				else
				{
					if (fobj->VFLAG >= 0)
					{
						printf("nfs: failed to find factors... possibly no dependencies found\n");
						printf("nfs: continuing with sieving\n");
					}

					logprint_oc(fobj->flogname, "a", "nfs: failed to find factors... "
						"possibly no dependencies found\n"
						"nfs: continuing with sieving\n");

					nfs_state = NFS_STATE_SIEVE;
				}				
			}
			else
				nfs_state = NFS_STATE_DONE;		//not factored completely, keep files and stop

			break;

		case NFS_STATE_CLEANUP:
			
			remove(fobj->nfs_obj.outputfile);
			remove(fobj->nfs_obj.fbfile);
			sprintf(tmpstr, "%s.p",fobj->nfs_obj.outputfile);	remove(tmpstr);			
			sprintf(tmpstr, "%s.br",fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.cyc",fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.dep",fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.hc",fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.mat",fobj->nfs_obj.outputfile);	remove(tmpstr);	
			sprintf(tmpstr, "%s.lp",fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.d",fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.ranges", fobj->nfs_obj.outputfile);	remove(tmpstr);
			sprintf(tmpstr, "%s.mat.chk",fobj->nfs_obj.outputfile);	remove(tmpstr);
			snprintf(tmpstr, sizeof(tmpstr), "%s.afb.0",fobj->nfs_obj.job_infile);	remove(tmpstr);
			snprintf(tmpstr, sizeof(tmpstr), "%s.afb.1",fobj->nfs_obj.job_infile);	remove(tmpstr);

			if (fobj->nfs_obj.cadoMsieve) {
				remove("nfs.poly");
				remove("nfs.cado");
				sprintf(tmpstr, "c%d.db", cadoPower);    	remove(tmpstr);
				sprintf(tmpstr, "c%d.db-shm", cadoPower);	remove(tmpstr);
				sprintf(tmpstr, "c%d.db-wal", cadoPower);	remove(tmpstr);
				if (system("rm -r cadoWorkdir") != 0) { /* failure shows up when the output is checked */ }
				fobj->nfs_obj.cado_prefix[0] = '\0';
			}

			gettimeofday(&stop, NULL);

            t_time = ytools_difftime(&start, &stop);

			if (fobj->VFLAG >= 0)
				printf("NFS elapsed time = %6.4f seconds.\n",t_time);

			logprint_oc(fobj->flogname, "a", "NFS elapsed time = %6.4f seconds.\n",t_time);
			logprint_oc(fobj->flogname, "a", "\n");
			logprint_oc(fobj->flogname, "a", "\n");

			// free stuff			
			nfs_state = NFS_STATE_DONE;
			break;

		case NFS_STATE_DONE:
			process_done = 1;
			break;

		case NFS_STATE_EXIT:
			// state DONE means we are done with nfs, which could return control
			// to factor().  But some states of finishing NFS are ill-suited to 
			// continuing with factor(), like if we detected an existing poly file
			// or data file and are refusing to continue.  In those cases user
			// intervention is required.  So we need to exit.
			exit(0);
			break;

		case NFS_STATE_FILTCHECK:

			if (job.current_rels >= job.min_rels)
			{
				if (fobj->VFLAG >= 0)
				{
					printf("nfs: found %u relations, need at least %u, proceeding with filtering ...\n",
						job.current_rels, job.min_rels);
				}
				
				nfs_state = NFS_STATE_FILTER;
			}
			else
			{
				// compute eta by dividing how many rels we have left to find
				// by the average time per relation.  we have average time
				// per relation because we've saved the time it took to do 
				// the last batch of sieving and we know how many relations we
				// found in that batch.
				uint32_t est_time;

				gettimeofday(&bstop, NULL);
                t_time = ytools_difftime(&bstart, &bstop);

				est_time = (uint32_t)((job.min_rels - job.current_rels) * 
					(t_time / (job.current_rels - pre_batch_rels)));				

				// if the user doesn't want to sieve, then we can't make progress.
				if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
					(fobj->nfs_obj.nfs_phases & NFS_PHASE_SIEVE))
				{
					if (fobj->nfs_obj.nfs_phases & NFS_DONE_SIEVING)
					{
						if (fobj->VFLAG >= 0)
						{
							printf("nfs: found %u relations, sieving process flagged as finished\n",
								job.current_rels);
						}

						logprint_oc(fobj->flogname, "a",
							"nfs: found %u relations, sieving process flagged as finished\n",
							job.current_rels);
					}
					else
					{
						if (fobj->VFLAG >= 0)
						{
							printf("nfs: found %u relations, need at least %u "
								"(filtering ETA: %uh %um), continuing with sieving ...\n",
								job.current_rels, job.min_rels, est_time / 3600,
								(est_time % 3600) / 60);
						}

						logprint_oc(fobj->flogname, "a", "nfs: found %u relations, need at least %u "
							"(filtering ETA: %uh %um), continuing with sieving ...\n",
							job.current_rels, job.min_rels, est_time / 3600,
							(est_time % 3600) / 60);
					}

					nfs_state = NFS_STATE_SIEVE;
				}
				else
				{
					if (fobj->VFLAG >= 0)
					{
						printf("nfs: found %u relations, need at least %u "
							"(filtering ETA: %uh %um), sieving not selected, finishing ...\n",
							job.current_rels, job.min_rels, est_time / 3600,
							(est_time % 3600) / 60);
					}

					nfs_state = NFS_STATE_DONE;
				}
			}

			gettimeofday(&stop, NULL);
			t_time = ytools_difftime(&start, &stop);
            if (fobj->VFLAG > 0)
            {
                printf("nfs: elapsed time is now %6.4f seconds.\n", t_time);
            }

			if (t_time > fobj->nfs_obj.timeout)
			{
				if (fobj->VFLAG >= 0)
				{
					printf("nfs: elapsed time of %6.4f seconds exceeds specified "
						"nfs timeout of %u sec, exiting\n", t_time, fobj->nfs_obj.timeout);
				}
				nfs_state = NFS_STATE_EXIT;
			}


			break;

		case NFS_STATE_STARTNEW:

			nfs_state = NFS_STATE_POLY;		

			//char fname[1024];
			//sprintf(fname, "%s.ranges", fobj->nfs_obj.outputfile);
			//FILE *fid = fopen(fname, "w");
			//if (fid != NULL)
			//{
			//	gmp_fprintf(fid, "%Zd\n", fobj->nfs_obj.gmp_n);
			//	fclose(fid);
			//}

			break;

			// should really be "resume_job", since we do more than just resume sieving...
		case NFS_STATE_RESUMESIEVE:

			// last_specialq == 0 if:
			// 1) user specifies -R and -ns with params
			// 2) user specifies post processing steps only
			// 3) user wants to resume sieving (either with a solo -ns or no arguments)
			//		but no data file or special-q was found
			// 4) -R was not specified (but then we won't be in this state, we'll be in DONE)
			// last_specialq > 1 if:
			// 5) user wants to resume sieving (either with a solo -ns or no arguments)
			//		and a data file and special-q was found
			// 6) it contains poly->time info (in which case we'll be in NFS_STATE_RESUMEPOLY)
            printf("nfs: resumesieve; last_spq = %u, nfs_phases = %u\n",
                last_specialq, fobj->nfs_obj.nfs_phases);

			logprint_oc(fobj->flogname, "a", "Entering nfs phase: NFS_STATE_RESUMESIEVE with "
				"last_spq = %u and nfs_phases = %u\n", last_specialq, fobj->nfs_obj.nfs_phases);

			strcpy(tmpstr, "");
			if ((last_specialq == 0) &&
				((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_SIEVE)))
 			{				
                uint32_t missing_params;
                int betterskew;
				// this if-block catches cases 1 and 3 from above

                // init the poly: the job file parser will try to read
                // it if possible
                job.poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
                if (job.poly == NULL)
                {
                    printf("nfs: couldn't allocate memory!\n");
                    exit(-1);
                }
                mpz_polys_init(job.poly);
                job.poly->rat.degree = 1; // maybe way off in the future this isn't true
                
				missing_params = parse_job_file(fobj, &job);

				// job.poly->side = ALGEBRAIC_SPQ;
				// job.poly->size = (double)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10);
				if (job.poly->side == NEITHER_SPQ)
				{
					if (fobj->VFLAG > 0)
					{
						printf("nfs: job file did not specify a sieve side or norms, will attempt to fill\n");
					}
					missing_params |= PARAM_FLAG_INFO1;
				}

                // if we read a snfs job, also put any poly info
                // into the snfs poly.
                if (job.snfs != NULL)
                {
                    int i;
                    copy_mpz_polys_t(job.poly, job.snfs->poly);
                    mpz_set(job.snfs->n, fobj->nfs_obj.gmp_n);
					for (i = (int)job.poly->alg.degree; i >= 0; i--)
					{
						mpz_set(job.snfs->c[i], job.snfs->poly->alg.coeff[i]);
					}
                }
				
				// set min_rels and other parameters.
                // this can also effect what side we sieve on and the
                // siever version.
                betterskew = get_ggnfs_params(fobj, &job);
                if ((job.snfs != NULL) && betterskew)
                {
                    missing_params |= PARAM_FLAG_IMPROVED_SKEW;
                }

                if ((job.snfs != NULL) && (missing_params > 0))
                {
                    // if the poly needs it, adjust any parameters that we filled.
                    skew_snfs_params(fobj, &job);
                }
				
				fill_job_file(fobj, &job, missing_params);
				// if any ggnfs params are missing, fill them
				// this means the user can provide an SNFS poly or external GNFS poly, 
				// but let YAFU choose the other params
				// this won't override any params in the file.

				char side = (job.poly->side == ALGEBRAIC_SPQ) ? 'a' : 'r';
				qrange_data_t* qrange_data = sort_completed_ranges(fobj, &job);
				qrange_t* next_range = get_next_range(qrange_data, side);

				if (job.current_rels >= job.min_rels)
				{
					nfs_state = NFS_STATE_FILTCHECK;
					continue;
				}
				
				if (next_range->qrange_start > 0)
				{
					sprintf(tmpstr, "nfs: resuming with sieving using ranges file.  "
						"Next range starts at special-q %u\n", next_range->qrange_start);
				}
				else if (fobj->nfs_obj.startq > 0)
				{
					job.startq = fobj->nfs_obj.startq;

					sprintf(tmpstr, "nfs: resuming with sieving at user specified special-q %u\n",
						job.startq);
				}
				else
				{
					// this is a guess, may be completely wrong
					//job.startq = (job.poly->side == RATIONAL_SPQ ? job.rlim : job.alim) / 2;

					sprintf(tmpstr, "nfs: continuing with sieving - could not determine "
						"last special q; using default startq = %u\n", job.startq);
				}

				// next step is sieving
				nfs_state = NFS_STATE_SIEVE;
			}
			else if ((last_specialq == 0) &&
				((fobj->nfs_obj.nfs_phases & NFS_PHASE_FILTER) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_LA) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_LA_RESUME) ||
				(fobj->nfs_obj.nfs_phases & NFS_PHASE_SQRT)))
			{
				// this if-block catches case 2 from above
				// with these options we don't check for the last special-q, so this isn't
				// really a new factorization
				if ((fobj->nfs_obj.nfs_phases & NFS_PHASE_FILTER))
				{
					nfs_state = NFS_STATE_FILTCHECK;
					sprintf(tmpstr, "nfs: resuming with filtering\n");
				}
				else if ((fobj->nfs_obj.nfs_phases & NFS_PHASE_LA) ||
					(fobj->nfs_obj.nfs_phases & NFS_PHASE_LA_RESUME))
				{
					nfs_state = NFS_STATE_LINALG;
					sprintf(tmpstr, "nfs: resuming with linear algebra\n");
				}
				else if (fobj->nfs_obj.nfs_phases & NFS_PHASE_SQRT)
				{
					nfs_state = NFS_STATE_SQRT;
					sprintf(tmpstr, "nfs: resuming with sqrt\n");
				}

			}
			else // data file already exists
			{				
				// this if-block catches case 5 from above
                // init the poly: the job file parser will try to read
                // it if possible
                job.poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
                if (job.poly == NULL)
                {
                    printf("nfs: couldn't allocate memory!\n");
                    exit(-1);
                }
                mpz_polys_init(job.poly);
                job.poly->rat.degree = 1; // maybe way off in the future this isn't true
                // assume gnfs for now
                job.poly->side = ALGEBRAIC_SPQ;
                job.poly->size = (double)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10);

				(void) parse_job_file(fobj, &job);
				
                // if we read a snfs job, also put any poly info
                // into the snfs poly.
                if (job.snfs != NULL)
                {
                    int i;
                    copy_mpz_polys_t(job.poly, job.snfs->poly);
                    mpz_set(job.snfs->n, fobj->nfs_obj.gmp_n);
                    for (i = (int)job.poly->alg.degree; i >= 0; i--)
                        mpz_set(job.snfs->c[i], job.snfs->poly->alg.coeff[i]);
                }

                // set min_rels and other parameters.
                // this can also effect what side we sieve on and the
                // siever version.
                get_ggnfs_params(fobj, &job);

				if (fobj->nfs_obj.startq > 0)
				{
					// user wants to resume sieving at a specified point,
					// regardless of what the last found special-q may be.
					job.startq = fobj->nfs_obj.startq;
					nfs_state = NFS_STATE_SIEVE;
					sprintf(tmpstr, "nfs: resuming with sieving at special-q = %u\n",
						job.startq);
				}
				else
				{
					// resume at the last found special-q
					job.startq = last_specialq;

					// we found some relations - find the appropriate state
					// given user input
					if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
						(fobj->nfs_obj.nfs_phases & NFS_PHASE_FILTER))
					{
						nfs_state = NFS_STATE_FILTCHECK;
						sprintf(tmpstr, "nfs: resuming with filtering\n");
					}
					else if (fobj->nfs_obj.nfs_phases & NFS_PHASE_SIEVE)
					{
						nfs_state = NFS_STATE_SIEVE;
						sprintf(tmpstr, "nfs: resuming with sieving at special-q = %u\n",
							last_specialq);
					}
					else if ((fobj->nfs_obj.nfs_phases & NFS_PHASE_LA) ||
						(fobj->nfs_obj.nfs_phases & NFS_PHASE_LA_RESUME))
					{
						nfs_state = NFS_STATE_LINALG;
						sprintf(tmpstr, "nfs: resuming with linear algebra\n");
					}
					else if (fobj->nfs_obj.nfs_phases & NFS_PHASE_SQRT)
					{
						nfs_state = NFS_STATE_SQRT;
						sprintf(tmpstr, "nfs: resuming with sqrt\n");
					}

				}				
			}

			if (fobj->VFLAG >= 0)
				printf("%s", tmpstr);

			logprint_oc(fobj->flogname, "a", "%s", tmpstr);

			// if there is a job file and the user has specified -np, print
			// this warning.
			if (fobj->nfs_obj.nfs_phases & NFS_PHASE_POLY)
			{
				printf("WARNING: .job file exists!  If you really want to redo poly selection,"
					" delete the .job file.\n");
				// non ideal solution to infinite loop in factor() if we return without factors
				// (should return error code instead)
				NFS_ABORT = 1;
				process_done = 1;
			}

			break;

		case NFS_STATE_RESUMEPOLY:
			if (fobj->VFLAG > 1) printf("nfs: resuming poly select\n");
			fobj->nfs_obj.polystart = job.last_leading_coeff;

			nfs_state = NFS_STATE_POLY;

			break;

		default:
			printf("unknown state, bailing\n");
			// non ideal solution to infinite loop in factor() if we return without factors
			// (should return error code instead)
			NFS_ABORT = 1;
			break;

		}

		//after every state, check elasped time against a specified timeout value
		gettimeofday(&stop, NULL);
        t_time = ytools_difftime(&start, &stop);

		if ((fobj->nfs_obj.timeout > 0) && (t_time > (double)fobj->nfs_obj.timeout))
		{
			if (fobj->VFLAG >= 0)
				printf("NFS timeout after %6.4f seconds.\n",t_time);

			logprint_oc(fobj->flogname, "a", "NFS timeout after %6.4f seconds.\n",t_time);
			process_done = 1;
		}

		if (NFS_ABORT)
		{
			if (obj != NULL)
				msieve_obj_free(obj);
			free(input);

			if (job.snfs)
			{
				snfs_clear(job.snfs);
				free(job.snfs);
			}
			else if (job.poly)
			{
				mpz_polys_free(job.poly);
				free(job.poly);
			}

			print_factors(fobj);
			exit(1);
		}

		if (process_done && (nfs_state != NFS_STATE_DONE))
		{
			// if some state other than STATE_DONE set process_done, then
			// it had a good reason to.  Don't allow nfs() or factor() to continue, just leave.
			if (obj != NULL)
				msieve_obj_free(obj);
			free(input);

			if (job.snfs)
			{
				snfs_clear(job.snfs);
				free(job.snfs);
			}
			else if (job.poly)
			{
				mpz_polys_free(job.poly);
				free(job.poly);
			}

			print_factors(fobj);
			exit(0);
		}
	}

	//reset signal handler to default (no handler).
	signal(SIGINT,NULL);

	gettimeofday(&stop, NULL);
	t_time = ytools_difftime(&start, &stop);
	fobj->nfs_obj.ttime = t_time;

	if (obj != NULL)
		msieve_obj_free(obj);
	free(input);
	
	if( job.snfs )
	{
		snfs_clear(job.snfs);
		free(job.snfs);
	} 
	else if( job.poly )
	{
		mpz_polys_free(job.poly);
		free(job.poly);
	}

	return;
}

int check_for_sievers(fact_obj_t *fobj, int revert_to_siqs)
{
	// if we are going to be doing sieving, check for the sievers
	if ((fobj->nfs_obj.nfs_phases == NFS_DEFAULT_PHASES) ||
		(fobj->nfs_obj.nfs_phases & NFS_PHASE_SIEVE))
	{
		FILE *test;
		char name[1024];
		int found = 0, i;

		if (NFS_USE_CUDA(fobj))
		{
			// the user asked for the external cuda siever: look for that one binary
			// instead of the lasieve set.  Don't fall back to siqs: the request
			// was explicit.
			test = fopen(fobj->nfs_obj.cuda_sieve, "rb");
			if (test != NULL)
			{
				fclose(test);
				return 0;
			}

			printf("nfs: could not find cuda-sieve executable %s\n", fobj->nfs_obj.cuda_sieve);
			logprint_oc(fobj->flogname, "a", "nfs: could not find cuda-sieve executable %s\n",
				fobj->nfs_obj.cuda_sieve);
			return 1;
		}

		for (i=11; i<=16; i++)
		{
			sprintf(name, "%sggnfs-lasieve4I%de", fobj->nfs_obj.ggnfs_dir, i);
#if defined(WIN32)
			strcat(name, ".exe");
#endif
			// test for existence of the siever
			test = fopen(name, "rb");
			if (test != NULL)
			{
				found = 1;
				fclose(test);
				break;
			}

            sprintf(name, "%sgnfs-lasieve4I%de", fobj->nfs_obj.ggnfs_dir, i);
#if defined(WIN32)
			strcat(name, ".exe");
#endif
            // test for existence of the siever
            test = fopen(name, "rb");
            if (test != NULL)
            {
                found = 1;
                fclose(test);
                break;
            }
		}

		if (!found && revert_to_siqs)
		{
			printf("WARNING: could not find ggnfs sievers, reverting to siqs!\n");
			logprint_oc(fobj->flogname, "a", "WARNING: could not find ggnfs sievers, "
				"reverting to siqs!\n");

			mpz_set(fobj->qs_obj.gmp_n, fobj->nfs_obj.gmp_n);
			SIQS(fobj);
			mpz_set(fobj->nfs_obj.gmp_n, fobj->qs_obj.gmp_n);
			return 1;
		}
		else if (!found)
			return 1;
		else
			return 0;
	}

	return 0;
}

// set the name of the siever executable for this job.
// the lasieve name is unchanged from what get_ggnfs_params always produced.
void nfs_set_sievername(fact_obj_t* fobj, nfs_job_t* job)
{
	if (NFS_USE_CUDA(fobj))
	{
		// the external cuda siever is given by full path and used as is.
		snprintf(job->sievername, sizeof(job->sievername), "%s", fobj->nfs_obj.cuda_sieve);
		return;
	}

#if defined(WIN32)
	snprintf(job->sievername, sizeof(job->sievername), "%sgnfs-lasieve4I%de.exe",
		fobj->nfs_obj.ggnfs_dir, fobj->nfs_obj.siever);
#else
	snprintf(job->sievername, sizeof(job->sievername), "%sgnfs-lasieve4I%de",
		fobj->nfs_obj.ggnfs_dir, fobj->nfs_obj.siever);
#endif
}


int est_gnfs_size(nfs_job_t *job)
{
	double difficulty;

	if (job->snfs == NULL)
		return 999999;
	else if ((job->snfs->difficulty < 0) || (job->snfs->difficulty > 512))
		return 999999;

	difficulty = (job->snfs->sdifficulty > job->snfs->difficulty) ?
		job->snfs->sdifficulty : job->snfs->difficulty;
	return (int)(0.56 * difficulty + 30.5);
}

int est_gnfs_size_via_poly(snfs_t *job)
{
	// keep this consistent with est_gnfs_size(), which nfs() uses to decide
	// snfs vs. gnfs: factor() must reach the same decision.
	double difficulty;

	if ((job->difficulty < 0) || (job->difficulty > 512))
		return 999999;

	difficulty = (job->sdifficulty > job->difficulty) ?
		job->sdifficulty : job->difficulty;
	return (int)(0.56 * difficulty + 30.5);
}

double** gnfs_table;
double** snfs_table;
int gnfs_table_rows;
int snfs_table_rows;
int gnfs_table_rdy;
int snfs_table_rdy;


//entries based on statistics gathered from many factorizations done
//over the years by myself and others, and from here:
//http://www.mersenneforum.org/showthread.php?t=12365
// Note: this original table will become the new SNFS table.
// GNFS jobs will use the data contributed by Gimarel (below).
double ggnfs_table_orig[GGNFS_TABLE_ROWS][GGNFS_TABLE_COLS] = {
/* note: min_rels column is no longer used - it is equation based and	*/
/* is filled in by get_ggnfs_params					*/
/* columns:								*/
/* digits, rlim, alim, lpbr, lpba, mfbr, mfba, rlambda, alambda, siever, start-q, q-range, minrels */
    {75,  300000,   300000,   23, 23,  46, 46, 2.0, 2.0, 11, 150000, 1000   , 0},
    {80,  600000,   600000,   24, 24,  48, 48, 2.1, 2.1, 11, 300000, 1000   , 0},
    {85,  900000,   900000,   24, 24,  48, 48, 2.1, 2.1, 11, 450000, 1000   , 0},
	{90,  1200000,  1200000,  25, 25,  50, 50, 2.3, 2.3, 11, 600000, 1000   , 0},
	{95,  1500000,  1500000,  25, 25,  50, 50, 2.5, 2.5, 12, 750000, 2000   , 0},
	{100, 1800000,  1800000,  26, 26,  52, 52, 2.5, 2.5, 12, 900000, 2000   , 0},
	{105, 2500000,  2500000,  26, 26,  52, 52, 2.5, 2.5, 12, 1250000, 2000  , 0},
	{110, 3200000,  3200000,  26, 26,  52, 52, 2.5, 2.5, 13, 1600000, 4000  , 0},
	{115, 4500000,  4500000,  27, 27,  54, 54, 2.5, 2.5, 13, 2250000, 4000  , 0},
	{120, 5500000,  5500000,  27, 27,  54, 54, 2.5, 2.5, 13, 2750000, 4000  , 0},
	{125, 7000000,  7000000,  27, 27,  54, 54, 2.5, 2.5, 13, 3500000, 4000  , 0},
	{130, 9000000,  9000000,  28, 28,  56, 56, 2.5, 2.5, 13, 4500000, 8000  , 0},
	{135, 11500000, 11500000, 28, 28,  56, 56, 2.6, 2.6, 14, 5750000, 8000  , 0},
	{140, 14000000, 14000000, 28, 28,  56, 56, 2.6, 2.6, 14, 7000000, 8000  , 0},
	{145, 19000000, 19000000, 28, 28,  56, 56, 2.6, 2.6, 14, 9500000, 8000  , 0},
	{150, 25000000, 25000000, 29, 29,  58, 58, 2.6, 2.6, 14, 12500000, 16000, 0},
	{155, 32000000, 32000000, 29, 29,  58, 58, 2.6, 2.6, 14, 16000000, 16000, 0},	
	{160, 40000000, 40000000, 30, 30,  60, 60, 2.6, 2.6, 14, 20000000, 16000, 0},	// snfs 232
	{165, 49000000, 49000000, 30, 30,  60, 60, 2.6, 2.6, 14, 24500000, 16000, 0},	// 241
	{170, 59000000, 59000000, 31, 31,  62, 62, 2.6, 2.6, 14, 29500000, 32000, 0},	// 250
	{175, 70000000, 70000000, 31, 31,  62, 62, 2.6, 2.6, 15, 35000000, 32000, 0},	// 259
	{180, 82000000, 82000000, 31, 31,  62, 62, 2.6, 2.6, 15, 41000000, 32000, 0},	// 267
	{185, 100000000,100000000, 32, 32, 64, 64, 2.6, 2.6, 16, 50000000, 32000, 0}
};

// contributed by Gimarel
/* columns:								*/
/* digits, rlim, alim, lpbr, lpba, mfbr, mfba, rlambda, alambda, siever, start-q, q-range, minrels */
double ggnfs_table_Gimarel[GGNFS_TABLE_ROWS_NEW][GGNFS_TABLE_COLS_NEW] = {
	{75, 200000, 600000, 23, 23, 46, 46, 2.3,   2.3,   11, 150000, 2000, 1160000},
	{80, 250000, 700000, 24, 24, 48, 48, 2.3,   2.3,   11, 300000, 2000, 1260000},
	{85, 300000, 800000, 24, 24, 48, 48, 2.3,   2.3,   11, 450000, 2000, 1360000},
	{91, 350000, 840000, 25, 25, 50, 50, 2.400, 2.400, 12, 210000, 2000, 1460000		},
	{92, 375000, 900000, 25, 25, 50, 50, 2.400, 2.400, 12, 225000, 2000, 1510000		},
	{93, 400000, 960000, 25, 25, 50, 50, 2.400, 2.400, 12, 240000, 2000, 1560000		},
	{94, 430000, 1080000, 25, 25, 50, 50, 2.400, 2.400, 12, 270000, 2000, 1670000		},
	{95, 470000, 1200000, 25, 25, 50, 50, 2.400, 2.400, 12, 300000, 2000, 1780000		},
	{96, 500000, 1360000, 26, 26, 52, 52, 2.423, 2.423, 12, 340000, 2000, 1890000		},
	{97, 530000, 1440000, 26, 26, 52, 52, 2.423, 2.423, 12, 360000, 2000, 2190000		},
	{98, 560000, 1520000, 26, 26, 52, 52, 2.423, 2.423, 12, 380000, 2000, 2490000		},
	{99, 590000, 1620000, 26, 26, 52, 52, 2.423, 2.423, 12, 405000, 2000, 2790000		},
	{100, 620000, 1720000, 26, 26, 52, 52, 2.423, 2.423, 12, 430000, 2000, 3090000		},
	{101, 650000, 1680000, 27, 27, 54, 54, 2.407, 2.407, 12, 420000, 2000, 4400000		},
	{102, 650000, 1780000, 27, 27, 54, 54, 2.407, 2.407, 12, 445000, 2000, 4600000		},
	{103, 650000, 1880000, 27, 27, 54, 54, 2.407, 2.407, 12, 470000, 2000, 4800000		},
	{104, 650000, 1980000, 27, 27, 54, 54, 2.407, 2.407, 12, 495000, 2000, 5000000		},
	{105, 650000, 2080000, 27, 27, 54, 54, 2.407, 2.407, 12, 520000, 2000, 5250000		},
	{106, 700000, 2000000, 29, 29, 58, 58, 2.500, 2.500, 12, 500000, 5000, 9200000		},
	{107, 700000, 2000000, 29, 29, 58, 58, 2.500, 2.500, 12, 500000, 5000, 9600000		},
	{108, 700000, 2000000, 29, 29, 58, 58, 2.500, 2.500, 12, 500000, 5000, 10000000		},
	{109, 700000, 2000000, 29, 29, 58, 58, 2.500, 2.500, 12, 500000, 5000, 10400000		},
	{110, 700000, 2000000, 29, 29, 58, 58, 2.500, 2.500, 12, 500000, 5000, 10800000		},
	{111, 700000, 2000000, 29, 29, 58, 58, 2.500, 2.500, 12, 500000, 5000, 11200000		},
	{112, 740000, 2240000, 29, 29, 58, 58, 2.500, 2.500, 12, 560000, 5000, 12000000		},
	{113, 780000, 2480000, 29, 29, 58, 58, 2.500, 2.500, 12, 620000, 5000, 12800000		},
	{114, 820000, 2720000, 29, 29, 58, 58, 2.500, 2.500, 12, 680000, 5000, 13600000		},
	{115, 860000, 2960000, 29, 29, 58, 58, 2.500, 2.500, 12, 740000, 5000, 14400000		},
	{116, 900000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 15200000		},
	{117, 1000000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 16200000	},
	{118, 1100000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 17200000	},
	{119, 1200000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 18200000	},
	{120, 1300000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 19200000	},
	{121, 1400000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 20200000	},
	{122, 1500000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 21200000	},
	{123, 1600000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 22200000	},
	{124, 1700000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 23200000	},
	{125, 1800000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 24200000	},
	{126, 1900000, 3200000, 29, 29, 58, 58, 2.500, 2.500, 12, 800000, 5000, 25200000	},
	{127, 2350000, 7680000, 29, 29, 58, 58, 2.500, 2.500, 13, 1920000, 5000, 24600000	},
	{128, 2500000, 7200000, 30, 30, 60, 60, 2.500, 2.500, 13, 1800000, 5000, 32000000	},
	{129, 2670000, 7880000, 30, 30, 60, 60, 2.500, 2.500, 13, 1970000, 5000, 34000000	},
	{130, 2840000, 8560000, 30, 30, 60, 60, 2.500, 2.500, 13, 2140000, 5000, 36000000	},
	{131, 2800000, 8000000, 30, 30, 60, 60, 2.533, 2.533, 13, 2000000, 5000, 40000000	},
	{132, 3080000, 8560000, 30, 30, 60, 60, 2.533, 2.533, 13, 2140000, 5000, 42000000	},
	{133, 3360000, 9120000, 30, 30, 60, 60, 2.533, 2.533, 13, 2280000, 5000, 44000000	},
	{134, 3640000, 9680000, 30, 30, 60, 60, 2.533, 2.533, 13, 2420000, 5000, 46000000	},
	{135, 3920000, 10240000, 30, 30, 60, 60, 2.533, 2.533, 13, 2560000, 5000, 48000000	},
	{136, 4200000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 50000000	},
	{137, 4460000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 52000000	},
	{138, 4720000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 54000000	},
	{139, 4980000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 56000000	},
	{140, 5240000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 58000000	},
	{141, 5500000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 60000000	},
	{142, 5760000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 62000000	},
	{143, 6020000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 64000000	},
	{144, 6280000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 66000000	},
	{145, 6540000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 68000000	},
	{146, 6800000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 70000000	},
	{147, 7060000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 72000000	},
	{148, 7320000, 10800000, 30, 30, 60, 60, 2.533, 2.533, 13, 2700000, 5000, 74000000	},

	// C150-C160: extrapolated from the rows above and chosen by test sieving
	// (Nov 2026, i5-11600K, median-E NFS@Home polys; see
	// docs/nfs_job_data/table_c150_c160.md).  min_rels: lpb 30/30 follows the
	// +2M/digit trend above; lpb 30/31 is 1.27x that (an estimate, to be
	// checked by full jobs).
	{150, 12000000, 24000000, 30, 30, 60, 60, 2.533, 2.533, 13, 6000000, 5000, 78000000	},
	{152, 14000000, 26000000, 30, 30, 60, 60, 2.533, 2.533, 13, 6500000, 5000, 82000000	},
	{154, 16000000, 28000000, 30, 30, 60, 60, 2.533, 2.533, 13, 7000000, 5000, 86000000	},
	{156, 18000000, 32000000, 30, 31, 60, 62, 2.533, 2.533, 13, 8000000, 5000, 114000000	},
	{158, 20000000, 36000000, 30, 31, 60, 62, 2.533, 2.533, 14, 9000000, 5000, 119000000	},
	{160, 24000000, 40000000, 30, 31, 60, 62, 2.533, 2.533, 14, 10000000, 5000, 124000000	},

	// older estimates
	{165, 49000000, 49000000, 30, 30,  60, 60, 2.6, 2.6, 14, 24500000, 16000, 0},	// 241
	{170, 59000000, 59000000, 31, 31,  62, 62, 2.6, 2.6, 14, 29500000, 32000, 0},	// 250
	{175, 70000000, 70000000, 31, 31,  62, 62, 2.6, 2.6, 15, 35000000, 32000, 0},	// 259
	{180, 82000000, 82000000, 31, 31,  62, 62, 2.6, 2.6, 15, 41000000, 32000, 0},	// 267
	{185, 100000000,100000000, 32, 32, 64, 64, 2.6, 2.6, 16, 50000000, 32000, 0}
};

double* parse_params_file(char* filename, int *numrows)
{
	FILE* fid = fopen(filename, "r");
	double* table = NULL;

	if (fid == NULL)
	{
		printf("could not open %s to read\n", filename);
		return 0;
	}
	else
	{
		char line[1024];

		*numrows = 0;
		while (!feof(fid))
		{
			char* ptr = fgets(line, 1024, fid);

			if (ptr == NULL)
				break;

			if (strlen(line) < 10)
				continue;

			if ((line[0] == '/') && (line[1] == '/'))
				continue;

			// read 12 doubles from this line.  If sscanf indicates
			// it didn't read that many, abort and use the default table
			// after warning the user that something is wrong.
			double rl, al;
			uint32_t d, rlim, alim, lpbr, lpba, mfbr, mfba, sa, qr, sq, mr;
			int n = sscanf(line, "%u,%u,%u,%u,%u,%u,%u,%lf,%lf,%u,%u,%u,%u",
				&d, &rlim, &alim, &lpbr, &lpba, &mfbr, &mfba, &rl, &al, &sa, &sq, &qr, &mr);

			if (n == (GGNFS_TABLE_COLS - 1))
			{
				if ((*numrows) == 0)
					table = (double*)xmalloc(GGNFS_TABLE_COLS * sizeof(double));
				else
					table = (double*)xrealloc(table, (size_t)(((*numrows) + 1) * 
						GGNFS_TABLE_COLS) * sizeof(double));

				table[(*numrows) * GGNFS_TABLE_COLS + 0] = d;
				table[(*numrows) * GGNFS_TABLE_COLS + 1] = rlim;
				table[(*numrows) * GGNFS_TABLE_COLS + 2] = alim;
				table[(*numrows) * GGNFS_TABLE_COLS + 3] = lpbr;
				table[(*numrows) * GGNFS_TABLE_COLS + 4] = lpba;
				table[(*numrows) * GGNFS_TABLE_COLS + 5] = mfbr;
				table[(*numrows) * GGNFS_TABLE_COLS + 6] = mfba;
				table[(*numrows) * GGNFS_TABLE_COLS + 7] = rl;
				table[(*numrows) * GGNFS_TABLE_COLS + 8] = al;
				table[(*numrows) * GGNFS_TABLE_COLS + 9] = sa;
				table[(*numrows) * GGNFS_TABLE_COLS + 10] = sq;
				table[(*numrows) * GGNFS_TABLE_COLS + 11] = qr;
				table[(*numrows) * GGNFS_TABLE_COLS + 12] = 0;

				(*numrows)++;
			}
			else if (n == GGNFS_TABLE_COLS)
			{
				if ((*numrows) == 0)
					table = (double*)xmalloc(GGNFS_TABLE_COLS * sizeof(double));
				else
					table = (double*)xrealloc(table, (size_t)(((*numrows) + 1) *
						GGNFS_TABLE_COLS) * sizeof(double));

				table[(*numrows) * GGNFS_TABLE_COLS + 0] = d;
				table[(*numrows) * GGNFS_TABLE_COLS + 1] = rlim;
				table[(*numrows) * GGNFS_TABLE_COLS + 2] = alim;
				table[(*numrows) * GGNFS_TABLE_COLS + 3] = lpbr;
				table[(*numrows) * GGNFS_TABLE_COLS + 4] = lpba;
				table[(*numrows) * GGNFS_TABLE_COLS + 5] = mfbr;
				table[(*numrows) * GGNFS_TABLE_COLS + 6] = mfba;
				table[(*numrows) * GGNFS_TABLE_COLS + 7] = rl;
				table[(*numrows) * GGNFS_TABLE_COLS + 8] = al;
				table[(*numrows) * GGNFS_TABLE_COLS + 9] = sa;
				table[(*numrows) * GGNFS_TABLE_COLS + 10] = sq;
				table[(*numrows) * GGNFS_TABLE_COLS + 11] = qr;
				table[(*numrows) * GGNFS_TABLE_COLS + 12] = mr;

				(*numrows)++;
			}
			else
			{
				printf("Format error in params_file: %s, using built-in params table\n",
					filename);
				if ((*numrows) > 0)
				{
					free(table);
				}
				return NULL;
			}
		}

		fclose(fid);
		return table;
	}

	return NULL;
}

void set_ggnfs_tables(fact_obj_t* fobj)
{
	double* parsed_table = NULL;
	int parsed_rows;
	int i, j;

	// if a parameters file was provided, attempt to parse it.
	if (strlen(fobj->nfs_obj.params_file) > 0)
	{
		parsed_table = parse_params_file(fobj->nfs_obj.params_file, &parsed_rows);

		if (parsed_table != NULL)
		{
			gnfs_table = (double**)xmalloc((size_t)parsed_rows * sizeof(double*));
			for (i = 0; i < parsed_rows; i++)
			{
				gnfs_table[i] = (double*)xmalloc(GGNFS_TABLE_COLS * sizeof(double));
				for (j = 0; j < GGNFS_TABLE_COLS; j++)
				{
					if ((j == 7) || (j == 8))
						gnfs_table[i][j] = parsed_table[i * GGNFS_TABLE_COLS + j];
					else
						gnfs_table[i][j] = floor(parsed_table[i * GGNFS_TABLE_COLS + j] + 0.5);
				}
			}
			gnfs_table_rows = parsed_rows;

			if (fobj->VFLAG >= 0)
			{
				printf("nfs: successfully parsed %d nfs parameter entries from %s\n",
					parsed_rows, fobj->nfs_obj.params_file);
			}
		}
	}

	if (parsed_table == NULL)
	{
		// no user supplied table, use Gimarel's table (extended with orig table data > 148 digits).
		gnfs_table = (double**)xmalloc(GGNFS_TABLE_ROWS_NEW * sizeof(double*));
		for (i = 0; i < GGNFS_TABLE_ROWS_NEW; i++)
		{
			gnfs_table[i] = (double*)xmalloc(GGNFS_TABLE_COLS * sizeof(double));
			for (j = 0; j < GGNFS_TABLE_COLS; j++)
			{
				if ((j == 7) || (j == 8))
					gnfs_table[i][j] = ggnfs_table_Gimarel[i][j];
				else
					gnfs_table[i][j] = floor(ggnfs_table_Gimarel[i][j] + 0.5);
			}
		}

		gnfs_table_rows = GGNFS_TABLE_ROWS_NEW;
	}

	// snfs tables uses the original default table.
	snfs_table = (double**)xmalloc(GGNFS_TABLE_ROWS * sizeof(double*));
	for (i = 0; i < GGNFS_TABLE_ROWS; i++)
	{
		snfs_table[i] = (double*)xmalloc(GGNFS_TABLE_COLS * sizeof(double));
		for (j = 0; j < GGNFS_TABLE_COLS; j++)
		{
			if ((j == 7) || (j == 8))
				snfs_table[i][j] = ggnfs_table_orig[i][j];
			else
				snfs_table[i][j] = floor(ggnfs_table_orig[i][j] + 0.5);
		}
	}

	snfs_table_rows = GGNFS_TABLE_ROWS;

	gnfs_table_rdy = 1;
	snfs_table_rdy = 1;

	if (fobj->VFLAG > 2)
	{
		printf("gnfs table:\n");
		for (i = 0; i < gnfs_table_rows; i++)
		{
			for (j = 0; j < GGNFS_TABLE_COLS; j++)
			{
				if ((j == 7) || (j == 8))
					printf("%1.4f,\t", gnfs_table[i][j]);
				else
					printf("%d,\t", (int)floor(gnfs_table[i][j] + 0.5));
			}
			printf("\n");
		}
		printf("snfs table:\n");
		for (i = 0; i < snfs_table_rows; i++)
		{
			for (j = 0; j < GGNFS_TABLE_COLS; j++)
			{
				if ((j == 7) || (j == 8))
					printf("%1.4f,\t", snfs_table[i][j]);
				else
					printf("%d,\t", (int)floor(snfs_table[i][j] + 0.5));
			}
			printf("\n");
		}
	}

	if (parsed_table != NULL)
	{
		free(parsed_table);
	}

	if (fobj->VFLAG >= 0)
	{
		printf("nfs: gnfs parameters table has %d rows spanning %d-%d digits\n", 
			gnfs_table_rows, (int)gnfs_table[0][0], (int)gnfs_table[gnfs_table_rows - 1][0]);
		printf("nfs: snfs parameters table has %d rows spanning %d-%d digits\n", 
			snfs_table_rows, (int)snfs_table[0][0], (int)snfs_table[snfs_table_rows - 1][0]);
	}

	return;
}

int get_ggnfs_params(fact_obj_t *fobj, nfs_job_t *job)
{
	// based on the size/difficulty of the input number, determine "good" parameters
	// for the following: factor base limits, factor base large prime bound, trial
	// division fudge factors, trial division cutoffs, ggnfs lattice siever area, 
	// and expected number of relations needed.  linearly interpolate between table
	// entries.  keep last valid entry off the ends of the table.  This will produce
	// increasingly poor choices as one goes farther off the table, but you should be
	// doing things by hand by then anyway.
    // if we find a better skew for snfs polys then return 1 else return 0;
	uint32_t i, d = (uint32_t)gmp_base10(fobj->nfs_obj.gmp_n);
	double scale;
	int found = 0;
	uint32_t lpb = 0, mfb = 0, fblim = 0, siever = 0;
	double lambda;
    int betterskew = 0;

	/*
	if (job->snfs == N && job->size != 0 && job->size != d && fobj->VFLAG > 0)
		printf("nfs: warning: size param in job file does not match size of "
			"number, ignoring param\n");	*/

	if (job->snfs != NULL)
	{
        if ((job->snfs->sdifficulty == 0) && (job->snfs->difficulty == 0) &&
            (fabs(mpz_get_d(job->snfs->poly->m)) > 0) && 
            (job->snfs->poly->alg.degree > 0))
        {
            if (fobj->VFLAG > 0)
            {
                printf("nfs: detected snfs job but no snfs difficulty\n");
                printf("nfs: using m and poly coefficients to compute difficulty\n");
				gmp_printf("nfs: degree %d, coefficient %Zd\n", job->snfs->poly->alg.degree,
					job->snfs->c[job->snfs->poly->alg.degree]);
            }

            job->snfs->difficulty = job->snfs->poly->alg.degree *
				(log10(fabs(mpz_get_d(job->snfs->poly->m))) +
                log10(mpz_get_d(job->snfs->c[job->snfs->poly->alg.degree])));

            if (fobj->VFLAG > 0)
            {
                printf("nfs: snfs difficulty: %lf\n", job->snfs->difficulty);
            }
        }
        else
        {
            printf("nfs: using provided snfs difficulty %lf\n", job->snfs->difficulty);
            //printf("nfs: sdifficulty %lf\n", job->snfs->sdifficulty);
            //gmp_printf("nfs: m = %Zd\n", job->snfs->poly->m);
            //printf("nfs: alg degree %u\n", job->snfs->poly->alg.degree);
            d = (uint32_t)job->snfs->difficulty;
        }
            
        check_poly(job->snfs, fobj->VFLAG);

        if (fobj->VFLAG > 0)
        {
            printf("nfs: analyzing poly: \n");
        }

        approx_norms(job->snfs);
            
        if (fobj->VFLAG > 0)
        {
            printf("nfs: anorm = %le, rnorm = %le, size: %le, alpha = %le, murphyE = %le\n",
                job->snfs->anorm, job->snfs->rnorm, job->snfs->poly->size, 
                job->snfs->poly->alpha, job->snfs->poly->murphy);
        }

        // this can effect what side we sieve on and the
        // siever version.
        snfs_scale_difficulty(job->snfs, 1, fobj->VFLAG);
            
        if (fobj->VFLAG > 0)
        {
            printf("nfs: snfs skewed difficulty: %lf\n", job->snfs->sdifficulty);
			printf("nfs: snfs special-q side: %s\n", 
				job->poly->side == RATIONAL_SPQ ? "rational" : "algebraic");
        }

        d = (uint32_t)job->snfs->sdifficulty;

        int do_skew_opt = 0;
        
        if (do_skew_opt && (job->snfs->poly->skew > 0))
        {
            // if requested, dither the skew to attempt to find 
            // a higher score.
            double bestmurph = job->snfs->poly->murphy;
            double bestskew = job->snfs->poly->skew;
            double origskew = job->snfs->poly->skew;
            double skew1percent = origskew * 0.01;
            int sign = 1;

            if (fobj->VFLAG > 0)
                printf("nfs: optimizing skew\n");

            i = 0;
            do
            {                
                job->snfs->poly->skew += skew1percent;
                
                //printf("on iteration %d trying skew %lf: ", i++, job->snfs->poly->skew);
                analyze_one_poly_xface(job->snfs);
                //printf("murphy = %le\n", job->snfs->poly->murphy);
                if (job->snfs->poly->murphy > bestmurph)
                {
                    bestskew = job->snfs->poly->skew;
                    bestmurph = job->snfs->poly->murphy;
                    if (fobj->VFLAG > 0)
                    {
                        printf("nfs: found better skew: %lf with murphy score %le\n",
                            bestskew, bestmurph);
                    }
                }
                else if ((job->snfs->poly->murphy < bestmurph) && (sign > 0))
                {
                    sign = -1;
                    job->snfs->poly->skew = origskew;
                    skew1percent *= -1.0;
                }
                else if ((job->snfs->poly->murphy < bestmurph) && (sign < 0))
                {
                    sign = 0;
                }
                i++;
                if (i >= 100)
                {
                    if (fobj->VFLAG > 0)
                    {
                        printf("nfs: giving up skew optimization after %u iterations\n", i);
                    }
                    break;
                }
            } while (sign != 0);

            if (bestskew > origskew)
            {
                betterskew = 1;
                job->snfs->poly->skew = bestskew;
            }
        }
		

		// http://www.mersenneforum.org/showpost.php?p=312701&postcount=2
		i = (uint32_t)est_gnfs_size(job);
		if (fobj->VFLAG > 0)
		{
			printf("nfs: guessing snfs difficulty %d is roughly equal to "
				"gnfs difficulty %d\n", d, i);
		}

		d = i;
	}
    else if (fobj->nfs_obj.snfs)
    {
        printf("nfs: user passed snfs switch, but the job file does not specify snfs\n"
            "nfs: will continue as gnfs\n");
    }

	if (job->poly == NULL)
	{ // always be sure we can choose which side to sieve
		if (job->snfs != NULL)
		{
			job->poly = job->snfs->poly;
		}
		else
		{
			job->poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
			if (job->poly == NULL)
			{
				printf("nfs: couldn't allocate memory!\n");
				exit(-1);
			}
			mpz_polys_init(job->poly);
			job->poly->rat.degree = 1;
			// if we got in here without a poly, then it's probably a standard
			// gnfs resume (any snfs job would have already been detected and poly
			// properly set before calling this func)
			job->poly->side = ALGEBRAIC_SPQ;
			logprint_oc(fobj->flogname, "a", "no existing poly in get_ggnfs_params, "
				"defaulting to algebraic side sieving\n");
		}
	}
	else if ((job->snfs != NULL) && (job->poly != job->snfs->poly))
	{ // *shrug* it could happen I suppose
		mpz_polys_free(job->poly);
		free(job->poly);
		job->poly = job->snfs->poly;
	}

    if (fobj->nfs_obj.sq_side != 0)
    {
        // user override
        job->poly->side = fobj->nfs_obj.sq_side > 0 ? ALGEBRAIC_SPQ : RATIONAL_SPQ;
		printf("nfs: user override of special-q side to: %s\n",
			job->poly->side == RATIONAL_SPQ ? "rational" : "algebraic");
		logprint_oc(fobj->flogname, "a", "nfs: user override of special-q side to: %s\n",
			job->poly->side == RATIONAL_SPQ ? "rational" : "algebraic");
    }

    if (fobj->VFLAG > 0)
    {
        printf("nfs: creating ggnfs job parameters for input of size %u\n", d);
        fflush(stdout);
    }

	double** table;
	int table_rows;

	if (job->snfs != NULL)
	{
		table = snfs_table;
		table_rows = snfs_table_rows;
	}
	else
	{
		table = gnfs_table;
		table_rows = gnfs_table_rows;
	}

	for (i=0; i< table_rows - 1; i++)
	{
		if (d > table[i][0] && d <= table[i+1][0])
		{
			scale = (double)(table[i+1][0] - d) /
				(double)(table[i+1][0] - table[i][0]);

			//interp
			fblim = (uint32_t)(table[i+1][1] - 
				(uint32_t)(scale * (double)(table[i+1][1] - table[i][1])));
			if (job->rlim == 0) job->rlim = fblim;

			fblim = (uint32_t)(table[i + 1][2] -
				(uint32_t)(scale * (double)(table[i + 1][2] - table[i][2])));
			if (job->alim == 0) job->alim = fblim;

			//pick closest entry
			if ((d - table[i][0]) < (table[i+1][0] - d))
				lpb = (uint32_t)table[i][3];
			else
				lpb = (uint32_t)table[i+1][3];
			if (job->lpbr == 0) job->lpbr = lpb;

			if ((d - table[i][0]) < (table[i + 1][0] - d))
				lpb = (uint32_t)table[i][4];
			else
				lpb = (uint32_t)table[i + 1][4];
			if (job->lpba == 0) job->lpba = lpb;

			//pick closest entry
			if ((d - table[i][0]) < (table[i+1][0] - d))
				mfb = (uint32_t)table[i][5];
			else
				mfb = (uint32_t)table[i+1][5];
			if (job->mfbr == 0) job->mfbr = mfb;

			if ((d - table[i][0]) < (table[i + 1][0] - d))
				mfb = (uint32_t)table[i][6];
			else
				mfb = (uint32_t)table[i + 1][6];
			if (job->mfba == 0) job->mfba = mfb;

			//pick closest entry
			if ((d - table[i][0]) < (table[i+1][0] - d))
				lambda = table[i][7];
			else
				lambda = table[i+1][7];
			if (job->rlambda < 1e-6) job->rlambda = lambda;

			if ((d - table[i][0]) < (table[i + 1][0] - d))
				lambda = table[i][8];
			else
				lambda = table[i + 1][8];
			if (job->alambda < 1e-6) job->alambda = lambda;

			//pick closest entry
			if ((d - table[i][0]) < (table[i+1][0] - d))
				siever = (uint32_t)table[i][9];
			else
				siever = (uint32_t)table[i+1][9];
			// if no user specified siever - pick one from the table
			if (fobj->nfs_obj.siever == 0) fobj->nfs_obj.siever = siever;

			//interp
			job->startq = (uint32_t)(table[i + 1][10] -
				(uint32_t)(scale * (double)(table[i + 1][10] - table[i][10])));

			//interp
			job->qrange = (uint32_t)(table[i+1][11] - 
				(uint32_t)(scale * (double)(table[i+1][11] - table[i][11])));

			//interp
			job->min_rels = (uint32_t)(table[i + 1][12] -
				(uint32_t)(scale * (double)(table[i + 1][12] - table[i][12])));

			found = 1;
		}
	}

	if (found == 0)
	{
		//couldn't find a table entry
		if (d <= table[0][0])
		{
			fblim = (uint32_t)table[0][1];
			if (job->rlim == 0) job->rlim = fblim;

			fblim = (uint32_t)table[0][2];
			if (job->alim == 0) job->alim = fblim;

			lpb = (uint32_t)table[0][3];
			if (job->lpbr == 0) job->lpbr = lpb;

			lpb = (uint32_t)table[0][4];
			if (job->lpba == 0) job->lpba = lpb;

			mfb = (uint32_t)table[0][5];
			if (job->mfbr == 0) job->mfbr = mfb;

			mfb = (uint32_t)table[0][6];
			if (job->mfba == 0) job->mfba = mfb;

			lambda = table[0][7];
			if (job->rlambda < 1e-6) job->rlambda = lambda;
			
			lambda = table[0][8];
			if (job->alambda < 1e-6) job->alambda = lambda;

			siever = (uint32_t)table[0][9];
			if (fobj->nfs_obj.siever == 0) fobj->nfs_obj.siever = siever;

			job->startq = (uint32_t)table[0][10];
			job->qrange = (uint32_t)table[0][11];
			job->min_rels = (uint32_t)table[0][12];
		}
		else
		{
			fblim = (uint32_t)table[table_rows -1][1];
			if (job->rlim == 0) job->rlim = fblim;

			fblim = (uint32_t)table[table_rows - 1][2];
			if (job->alim == 0) job->alim = fblim;

			lpb = (uint32_t)table[table_rows -1][3];
			if (job->lpbr == 0) job->lpbr = lpb;

			lpb = (uint32_t)table[table_rows - 1][4];
			if (job->lpba == 0) job->lpba = lpb;

			mfb = (uint32_t)table[table_rows -1][5];
			if (job->mfbr == 0) job->mfbr = mfb;

			mfb = (uint32_t)table[table_rows - 1][6];
			if (job->mfba == 0) job->mfba = mfb;

			lambda = table[table_rows -1][7];
			if (job->rlambda < 1e-6) job->rlambda = lambda;

			lambda = table[table_rows - 1][8];
			if (job->alambda < 1e-6) job->alambda = lambda;

			siever = (uint32_t)table[table_rows -1][9];
			if (fobj->nfs_obj.siever == 0) fobj->nfs_obj.siever = siever;

			job->startq = (uint32_t)table[table_rows - 1][10];
			job->qrange = (uint32_t)table[table_rows - 1][11];
			job->min_rels = (uint32_t)table[table_rows - 1][12];
		}
	}

	if (NFS_USE_CUDA(fobj) && (job->qrange < 10000)) {
		job->qrange *= 10;
	}

	job->test_score = 9999999.0;		// haven't tested it yet.
	
	// if there is no min_rels in the table, use the equation
	nfs_set_min_rels(job);

	// command line switch override
	if (fobj->nfs_obj.minrels > 0)
	{
		if (fobj->VFLAG > 0)
		{
			logprint_oc(fobj->flogname, "a",
				"nfs: overriding default min_rels = %u with user supplied min_rels = %u\n",
				job->min_rels, fobj->nfs_obj.minrels);
			printf("nfs: overriding default min_rels = %u with user supplied min_rels = %u\n",
				job->min_rels, fobj->nfs_obj.minrels);
		}
		job->min_rels = fobj->nfs_obj.minrels;
	}

	if (fobj->nfs_obj.startq > 0)
	{
		// user specified startq, either by itself or as part of
		// a custom range.  override the table start-q
		if (fobj->VFLAG > 0)
		{
			logprint_oc(fobj->flogname, "a",
				"nfs: overriding default startq = %u with user supplied startq = %u\n",
				job->startq, fobj->nfs_obj.startq);
			printf("nfs: overriding default startq = %u with user supplied startq = %u\n",
				job->startq, fobj->nfs_obj.startq);
		}
		job->startq = fobj->nfs_obj.startq;
	}

	nfs_set_sievername(fobj, job);

	return betterskew;
}

void trial_sieve(fact_obj_t* fobj)
{
	char** filenames = (char**)malloc(100*sizeof(char*));
	char* ptr, * arg = fobj->nfs_obj.filearg;
	int i = 0, me;

	if (fobj->VFLAG < 0) fobj->VFLAG = 0;

	while((ptr = strchr(arg, ','))) // this sort of thing is what's absolutely brilliant about C
	{
		filenames[i] = (char*)malloc(GSTR_MAXSIZE*sizeof(char));
        memset(filenames[i], 0, GSTR_MAXSIZE);
		//printf("pointer: %p\n", filenames[i]);
		strncpy(filenames[i++], arg, (size_t)(ptr-arg));
		arg = ptr + 1;
	}
	filenames[i] = (char*)malloc(GSTR_MAXSIZE*sizeof(char));
    memset(filenames[i], 0, GSTR_MAXSIZE);
	strcpy(filenames[i++], arg);

	me = test_sieve(fobj, filenames, i, 1);

	printf("test: \"%s\" is the fastest poly\n", filenames[me]);
	for(me = 0; me < i; me++)
		free(filenames[me]);
	free(filenames);
}

void nfs_set_min_rels(nfs_job_t *job)
{
	int i;
	double fudge; // sundae :)
	uint32_t lpb;

	if (job->min_rels == 0)
	{
		job->min_rels = 0;
		for (i = 0; i < 2; i++)
		{
			// these are always the same now... but someday maybe they won't be.  this
			// routine will handle that when we get there.
			// edit: we're there!!
			if (i == 0)
				lpb = job->lpbr;
			else
				lpb = job->lpba;

			// appoximate min_rels:
			// http://ggnfs.svn.sourceforge.net/viewvc/ggnfs/trunk/tests/factMsieve.pl?r1=374&r2=416
			// http://www.mersenneforum.org/showpost.php?p=294055&postcount=25
			switch (lpb)
			{
			case 24:
				fudge = 0.40;
				break;
			case 25:
				fudge = 0.50;
				break;
			case 26:
				fudge = 0.60;
				break;
			case 27:
				fudge = 0.70;
				break;
			case 28:
				fudge = 0.76;
				break;
			case 29:
				fudge = 0.84;
				break;
			case 30:
				fudge = 0.89;
				break;
			case 31:
				fudge = 0.91;
				break;
			case 32:
				fudge = 0.95;
				break;
			case 33:
				fudge = 0.98;
				break;
			default:
				fudge = 0.40;
				break;
			}

			job->min_rels += (uint32_t)(fudge * (
				pow(2.0, (double)lpb) / log(pow(2.0, (double)lpb))));

			
		}
	}
	
	printf("nfs: lpbr = %u, lpba = %u, min_rels is set to %u\n", job->lpbr, job->lpba, job->min_rels);

}

void copy_mpz_polys_t(mpz_polys_t *src, mpz_polys_t *dest)
{
	int i;

	dest->skew = src->skew;
	dest->side = src->side;
	dest->murphy = src->murphy;
	mpz_set(dest->m, src->m);
	for (i=0; i<MAX_POLY_DEGREE+1; i++)
	{
		mpz_set(dest->rat.coeff[i], src->rat.coeff[i]);
		mpz_set(dest->alg.coeff[i], src->alg.coeff[i]);
	}
    dest->alg.degree = src->alg.degree;
    dest->rat.degree = src->rat.degree;

	return;
}

void copy_job(nfs_job_t *src, nfs_job_t *dest)
{
	if (dest->poly == NULL)
	{
		dest->poly = (mpz_polys_t *)malloc(sizeof(mpz_polys_t));
		mpz_polys_init(dest->poly);
	}

	copy_mpz_polys_t(src->poly, dest->poly);
	dest->rlim = src->rlim;
	dest->alim = src->alim;
	dest->lpbr = src->lpbr;
	dest->lpba = src->lpba;
	dest->mfbr = src->mfbr;
	dest->mfba = src->mfba;
	dest->rlambda = src->rlambda;
	dest->alambda = src->alambda;
	dest->qrange = src->qrange;
	strcpy(dest->sievername, src->sievername);
	dest->startq = src->startq;
	dest->min_rels = src->min_rels;
	dest->current_rels = src->current_rels;
	dest->poly_time = src->poly_time;
	dest->last_leading_coeff = src->last_leading_coeff;
	dest->use_max_rels = src->use_max_rels;
	dest->test_score = src->test_score;

	if (src->snfs != NULL)
	{
		if (dest->snfs == NULL)
		{
			dest->snfs = (snfs_t *)malloc(sizeof(snfs_t));
			snfs_init(dest->snfs);
		}
		snfs_copy_poly(src->snfs, dest->snfs);
	}
	return;
}

void mpz_polys_init(mpz_polys_t* poly) {
    mpz_poly_init(&poly->rat);
    mpz_poly_init(&poly->alg);
    mpz_init(poly->m);
    poly->skew = 0;
    poly->murphy = 0.;
    poly->size = 0.;
    poly->rroots = 0;
    poly->side = ALGEBRAIC_SPQ; // snfs routines will override if necessary
}

void mpz_polys_free(mpz_polys_t* poly) {
    mpz_poly_free(&poly->rat);
    mpz_poly_free(&poly->alg);
    mpz_clear(poly->m);
}

// ---------------------------------------------------------------------------
// bayestune() NFS test sieving (factor/tune.c, docs/ecm_bayes.md).  Sieves
// special-q blocks of one job, set up the way nfs() sets up a job from a job
// file (parse_job_file / get_ggnfs_params / fill_job_file; lasieve_launcher:
// the same siever binaries and launcher as a real job), with all files named
// bayestune_nfs.* so that a job in the working directory is left alone.
// ---------------------------------------------------------------------------

#define NFS_BT_BASE "bayestune_nfs"

static struct
{
	int active;
	nfs_job_t job;
	char job_infile[GSTR_MAXSIZE];
	char outputfile[GSTR_MAXSIZE];
	char logfile[GSTR_MAXSIZE];
	char fbfile[GSTR_MAXSIZE];
	char flogname[1024];
	uint32_t startq, rangeq, siever, minrels;
	int logflag;
	int had_scorefile;
	mpz_t n;
} nfs_bt;

static void nfs_bt_remove_files(void)
{
	static const char* ext[] = { ".job", ".dat", ".dat.ranges", ".log", ".fb",
		".flog", ".job.afb.0" };
	char name[64];
	int i;

	for (i = 0; i < (int)(sizeof(ext) / sizeof(ext[0])); i++)
	{
		sprintf(name, NFS_BT_BASE "%s", ext[i]);
		remove(name);
	}
}

void nfs_bayes_done(fact_obj_t* fobj)
{
	if (!nfs_bt.active)
		return;

	if (nfs_bt.job.poly != NULL)
	{
		mpz_polys_free(nfs_bt.job.poly);
		free(nfs_bt.job.poly);
		nfs_bt.job.poly = NULL;
	}
	nfs_bt_remove_files();
	// poly scoring (fill_job_file) leaves this behind
	if (!nfs_bt.had_scorefile)
		remove("YAFU_get_poly_score.out");

	strcpy(fobj->nfs_obj.job_infile, nfs_bt.job_infile);
	strcpy(fobj->nfs_obj.outputfile, nfs_bt.outputfile);
	strcpy(fobj->nfs_obj.logfile, nfs_bt.logfile);
	strcpy(fobj->nfs_obj.fbfile, nfs_bt.fbfile);
	strcpy(fobj->flogname, nfs_bt.flogname);
	fobj->nfs_obj.startq = nfs_bt.startq;
	fobj->nfs_obj.rangeq = nfs_bt.rangeq;
	fobj->nfs_obj.siever = nfs_bt.siever;
	fobj->nfs_obj.minrels = nfs_bt.minrels;
	fobj->LOGFLAG = nfs_bt.logflag;
	mpz_set(fobj->nfs_obj.gmp_n, nfs_bt.n);
	mpz_clear(nfs_bt.n);
	nfs_bt.active = 0;
}

// Set up a job from 'jobtext' (job-file lines: n:, skew:, c0:.., Y0:, Y1: and
// optionally parameter lines; parameters not given are chosen by yafu as for
// any job).  siever > 0 forces lasieve4I<siever>e.  Returns 0 on success,
// -1 if the job could not be set up or the siever is missing.
int nfs_bayes_setup(fact_obj_t* fobj, const char* jobtext, int siever,
	nfs_bayes_info_t* info)
{
	FILE* f;
	const char* s;
	uint32_t missing;

	nfs_bayes_done(fobj);

	strcpy(nfs_bt.job_infile, fobj->nfs_obj.job_infile);
	strcpy(nfs_bt.outputfile, fobj->nfs_obj.outputfile);
	strcpy(nfs_bt.logfile, fobj->nfs_obj.logfile);
	strcpy(nfs_bt.fbfile, fobj->nfs_obj.fbfile);
	strcpy(nfs_bt.flogname, fobj->flogname);
	nfs_bt.startq = fobj->nfs_obj.startq;
	nfs_bt.rangeq = fobj->nfs_obj.rangeq;
	nfs_bt.siever = fobj->nfs_obj.siever;
	nfs_bt.minrels = fobj->nfs_obj.minrels;
	nfs_bt.logflag = fobj->LOGFLAG;
	f = fopen("YAFU_get_poly_score.out", "r");
	nfs_bt.had_scorefile = (f != NULL);
	if (f != NULL)
		fclose(f);
	mpz_init_set(nfs_bt.n, fobj->nfs_obj.gmp_n);
	memset(&nfs_bt.job, 0, sizeof(nfs_job_t));
	nfs_bt.active = 1;

	strcpy(fobj->nfs_obj.job_infile, NFS_BT_BASE ".job");
	strcpy(fobj->nfs_obj.outputfile, NFS_BT_BASE ".dat");
	strcpy(fobj->nfs_obj.logfile, NFS_BT_BASE ".log");
	strcpy(fobj->nfs_obj.fbfile, NFS_BT_BASE ".fb");
	strcpy(fobj->flogname, NFS_BT_BASE ".flog");
	fobj->LOGFLAG = 0;
	fobj->nfs_obj.startq = 0;
	fobj->nfs_obj.rangeq = 0;
	fobj->nfs_obj.minrels = 0;
	fobj->nfs_obj.siever = (uint32_t)siever;
	nfs_bt_remove_files();

	s = strstr(jobtext, "n:");
	if ((s == NULL) || (gmp_sscanf(s + 2, "%Zd", fobj->nfs_obj.gmp_n) != 1))
	{
		nfs_bayes_done(fobj);
		return -1;
	}

	f = fopen(fobj->nfs_obj.job_infile, "w");
	if (f == NULL)
	{
		nfs_bayes_done(fobj);
		return -1;
	}
	fputs(jobtext, f);
	fclose(f);

	// parameter tables (nfs() sets them up on entry)
	if (!gnfs_table_rdy)
		set_ggnfs_tables(fobj);
	NFS_ABORT = 0;

	nfs_bt.job.poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
	mpz_polys_init(nfs_bt.job.poly);
	nfs_bt.job.poly->rat.degree = 1;
	missing = parse_job_file(fobj, &nfs_bt.job);
	if (nfs_bt.job.poly->side == NEITHER_SPQ)
		missing |= PARAM_FLAG_INFO1;
	get_ggnfs_params(fobj, &nfs_bt.job);
	fill_job_file(fobj, &nfs_bt.job, missing);
	gettimeofday(&nfs_bt.job.jobstart, NULL);

	f = fopen(nfs_bt.job.sievername, "rb");
	if (f == NULL)
	{
		if (fobj->VFLAG >= 0)
			printf("bayestune: siever %s not found\n", nfs_bt.job.sievername);
		nfs_bayes_done(fobj);
		return -1;
	}
	fclose(f);

	if (info != NULL)
	{
		info->rlim = nfs_bt.job.rlim;
		info->alim = nfs_bt.job.alim;
		info->lpbr = (int)nfs_bt.job.lpbr;
		info->lpba = (int)nfs_bt.job.lpba;
		info->mfbr = (int)nfs_bt.job.mfbr;
		info->mfba = (int)nfs_bt.job.mfba;
		info->rlambda = nfs_bt.job.rlambda;
		info->alambda = nfs_bt.job.alambda;
		info->siever = (int)fobj->nfs_obj.siever;
		info->startq = nfs_bt.job.startq;
		info->min_rels = nfs_bt.job.min_rels;
		info->side = (nfs_bt.job.poly->side == RATIONAL_SPQ) ? 'r' : 'a';
	}
	return 0;
}

typedef struct
{
	nfs_threaddata_t* td;
	int* started;
} nfs_bt_pool_t;

static void nfs_bt_dispatch(void* vptr)
{
	tpool_t* tdata = (tpool_t*)vptr;
	nfs_bt_pool_t* u = (nfs_bt_pool_t*)tdata->user_data;
	int tid = tdata->tindex;

	if (!u->started[tid])
	{
		u->started[tid] = 1;
		tdata->work_fcn_id = 0;
	}
	else
		tdata->work_fcn_id = tdata->num_work_fcn;
}

static void nfs_bt_work(void* vptr)
{
	tpool_t* tdata = (tpool_t*)vptr;
	nfs_bt_pool_t* u = (nfs_bt_pool_t*)tdata->user_data;

	lasieve_launcher_tdata(&u->td[tdata->tindex]);
}

// Sieve special-q [q[i], q[i] + range) for i = 0..fobj->THREADS-1, one siever
// per thread, all at the same time (so the machine is loaded as in a real
// job), with the job from nfs_bayes_setup().  Each thread's own time and
// relations give an independent rate at its q: secs[i] (wall seconds of that
// siever run, start-up included) and rels[i] (raw relations).
int nfs_bayes_spread(fact_obj_t* fobj, const uint32_t* q, uint32_t range,
	double* secs, uint32_t* rels)
{
	int T = (fobj->THREADS > 0) ? (int)fobj->THREADS : 1;
	int i;
	nfs_bt_pool_t u;
	nfs_threaddata_t* td;
	tpool_t* pool;

	if (!nfs_bt.active)
		return -1;

	td = (nfs_threaddata_t*)calloc((size_t)T, sizeof(nfs_threaddata_t));
	u.td = td;
	u.started = (int*)calloc((size_t)T, sizeof(int));

	for (i = 0; i < T; i++)
	{
		sprintf(td[i].outfilename, NFS_BT_BASE ".%d.dat", i);
		remove(td[i].outfilename);
		strcpy(td[i].job_infile_name, fobj->nfs_obj.job_infile);
		td[i].job.poly = nfs_bt.job.poly;
		td[i].job.rlim = nfs_bt.job.rlim;
		td[i].job.alim = nfs_bt.job.alim;
		td[i].job.rlambda = nfs_bt.job.rlambda;
		td[i].job.alambda = nfs_bt.job.alambda;
		td[i].job.lpbr = nfs_bt.job.lpbr;
		td[i].job.lpba = nfs_bt.job.lpba;
		td[i].job.mfbr = nfs_bt.job.mfbr;
		td[i].job.mfba = nfs_bt.job.mfba;
		td[i].job.startq = q[i];
		td[i].job.qrange = range;
		strcpy(td[i].job.sievername, nfs_bt.job.sievername);
		td[i].siever = fobj->nfs_obj.siever;
		td[i].tindex = i;
		td[i].fobj = fobj;
	}

	if (T == 1)
	{
		lasieve_launcher_tdata(&td[0]);
	}
	else
	{
		pool = tpool_setup(T, NULL, NULL, NULL, &nfs_bt_dispatch, &u);
		tpool_add_work_fcn(pool, &nfs_bt_work);
		tpool_go(pool);
		free(pool);
	}

	for (i = 0; i < T; i++)
	{
		secs[i] = td[i].test_time;
		rels[i] = td[i].job.current_rels;
		remove(td[i].outfilename);
	}
	free(u.started);
	free(td);
	return 0;
}

#else

void nfs(fact_obj_t *fobj)
{
	printf("nfs has not been enabled\n");

	mpz_set(fobj->qs_obj.gmp_n, fobj->nfs_obj.gmp_n);
	SIQS(fobj);
	mpz_set(fobj->nfs_obj.gmp_n, fobj->qs_obj.gmp_n);

	return;
}

#endif
