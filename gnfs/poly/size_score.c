/*--------------------------------------------------------------------
This source distribution is placed in the public domain by its author,
Jason Papadopoulos. You may use it for any purpose, free of charge,
without having to notify anyone. I disclaim any responsibility for any
errors.

Optionally, please be nice and tell me if you find this source to be
useful. Again optionally, if you add to the functionality present here
please consider making those additions public too, so that others may 
benefit from your work.	

$Id: size_score.c 1025 2018-08-19 02:20:28Z jasonp_sf $
--------------------------------------------------------------------*/

#include "poly.h"
#include <float.h>
#include <math.h>

#if MAX_POLY_DEGREE > 8
#error "polynomial degree > 8 not supported"
#endif

typedef struct {
	long double power;
	ddpoly_t *rpoly;
	ddpoly_t *apoly;
} dparam_t;

typedef struct {
	uint32 degree;
	long double coeff[MAX_POLY_DEGREE + 1];
} ldpoly_t;

typedef struct {
	dickman_t *dickman_aux;
	long double root_score_r;
	long double root_score_a;
	long double skew_x;
	long double skew_y;
	long double rfb_limit;
	long double afb_limit;
	long double log_rfb_limit;
	long double log_afb_limit;
	long double sieve_area;
	ldpoly_t rpoly;
	ldpoly_t apoly;
} murphy_param_t;

static const long double recip_factorial[] = {
  5.00000000000000000000e-01L,
  1.66666666666666666667e-01L,
  4.16666666666666666667e-02L,
  8.33333333333333333333e-03L,
  1.38888888888888888889e-03L,
  1.98412698412698412698e-04L,
  2.48015873015873015873e-05L,
  2.75573192239858906526e-06L,
  2.75573192239858906526e-07L,
  2.50521083854417187751e-08L,
  2.08767569878680989792e-09L,
  1.60590438368216145994e-10L,
  1.14707455977297247139e-11L,
  7.64716373181981647590e-13L,
  4.77947733238738529744e-14L,
  2.81145725434552076320e-15L,
};

#define NUM_RECIP_FACTORIALS (sizeof(recip_factorial) / sizeof(recip_factorial[0]))

/*------------------------------------------------------------------*/
//static
static int compare_long_double(const void *x, const void *y) {
	const long double *xx = (const long double *)x;
	const long double *yy = (const long double *)y;

	if (*xx > *yy)
		return 1;
	if (*xx < *yy)
		return -1;
	return 0;
}

static uint32 deduplicate_endpoints(long double *endpoints, uint32 count) {
	uint32 i, unique_count = 0;

	for (i = 0; i < count; i++) {
		if (unique_count == 0 ||
		    endpoints[i] > endpoints[unique_count - 1])
			endpoints[unique_count++] = endpoints[i];
	}
	return unique_count;
}

/*------------------------------------------------------------------*/
//static
static long double get_polyval(ddpoly_t *poly, long double x, long double h) {

	/* evaluate poly(x+h) using a taylor series centered
	   at poly(x). We compute poly(x) and the correction
	   from poly(x) separately, because in practice x and h
	   can have such different magnitudes that x+h could
	   equal x to machine precision. */

	long double base;
	long double off;
	long double hpow;
	dd_t *p = poly->coeff;
	long double p0, p1, p2, p3, p4, p5, p6, p7, p8;

	switch (poly->degree) {
	case 0:
		p0 = (long double)p[0].hi + p[0].lo;

		base = p0;
		off = 0;
		break;
	case 1:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;

		base = p1*x+p0;
		off = p1*h;
		break;
	case 2:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;

		base = (p2*x+p1)*x+p0;
		hpow = h;
		off = hpow * (2*p2*x+p1);
		hpow *= h;
		off += hpow * p2;
		break;
	case 3:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;
		p3 = (long double)p[3].hi + p[3].lo;

		base = ((p3*x+p2)*x+p1)*x+p0;
		hpow = h;
		off = hpow * ((3*p3*x+2*p2)*x+p1);
		hpow *= h;
		off += hpow * (3*p3*x+p2);
		hpow *= h;
		off += hpow * p3;
		break;
	case 4:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;
		p3 = (long double)p[3].hi + p[3].lo;
		p4 = (long double)p[4].hi + p[4].lo;

		base = (((p4*x+p3)*x+p2)*x+p1)*x+p0;
		hpow = h;
		off = hpow * (((4*p4*x+3*p3)*x+2*p2)*x+p1);
		hpow *= h;
		off += hpow * ((6*p4*x+3*p3)*x+p2);
		hpow *= h;
		off += hpow * (4*p4*x+p3);
		hpow *= h;
		off += hpow * p4;
		break;
	case 5:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;
		p3 = (long double)p[3].hi + p[3].lo;
		p4 = (long double)p[4].hi + p[4].lo;
		p5 = (long double)p[5].hi + p[5].lo;

		base = ((((p5*x+p4)*x+p3)*x+p2)*x+p1)*x+p0;
		hpow = h;
		off = hpow * ((((5*p5*x+4*p4)*x+3*p3)*x+2*p2)*x+p1);
		hpow *= h;
		off += hpow * (((10*p5*x+6*p4)*x+3*p3)*x+p2);
		hpow *= h;
		off += hpow * ((10*p5*x+4*p4)*x+p3);
		hpow *= h;
		off += hpow * (5*p5*x+p4);
		hpow *= h;
		off += hpow * p5;
		break;
	case 6:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;
		p3 = (long double)p[3].hi + p[3].lo;
		p4 = (long double)p[4].hi + p[4].lo;
		p5 = (long double)p[5].hi + p[5].lo;
		p6 = (long double)p[6].hi + p[6].lo;

		base = (((((p6*x+p5)*x+p4)*x+p3)*x+p2)*x+p1)*x+p0;
		hpow = h;
		off = hpow * (((((6*p6*x+5*p5)*x+4*p4)*x+3*p3)*x+2*p2)*x+p1);
		hpow *= h;
		off += hpow * ((((15*p6*x+10*p5)*x+6*p4)*x+3*p3)*x+p2);
		hpow *= h;
		off += hpow * (((20*p6*x+10*p5)*x+4*p4)*x+p3);
		hpow *= h;
		off += hpow * ((15*p6*x+5*p5)*x+p4);
		hpow *= h;
		off += hpow * (6*p6*x+p5);
		hpow *= h;
		off += hpow * p6;
		break;
 	case 7:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;
		p3 = (long double)p[3].hi + p[3].lo;
		p4 = (long double)p[4].hi + p[4].lo;
		p5 = (long double)p[5].hi + p[5].lo;
		p6 = (long double)p[6].hi + p[6].lo;
		p7 = (long double)p[7].hi + p[7].lo;

 		base = ((((((p7*x+p6)*x+p5)*x+p4)*x+p3)*x+p2)*x+p1)*x+p0;
 		hpow = h;
 		off = hpow * ((((((7*p7*x+6*p6)*x+5*p5)*x+4*p4)*x+
 						3*p3)*x+2*p2)*x+p1);
 		hpow *= h;
 		off += hpow * (((((21*p7*x+15*p6)*x+10*p5)*x+
 						6*p4)*x+3*p3)*x+p2);
 		hpow *= h;
 		off += hpow * ((((35*p7*x+20*p6)*x+10*p5)*x+4*p4)*x+p3);
 		hpow *= h;
 		off += hpow * (((35*p7*x+15*p6)*x+5*p5)*x+p4);
 		hpow *= h;
 		off += hpow * ((21*p7*x+6*p6)*x+p5);
 		hpow *= h;
 		off += hpow * (7*p7*x+p6);
 		hpow *= h;
 		off += hpow * p7;
 		break;
	case 8:
		p0 = (long double)p[0].hi + p[0].lo;
		p1 = (long double)p[1].hi + p[1].lo;
		p2 = (long double)p[2].hi + p[2].lo;
		p3 = (long double)p[3].hi + p[3].lo;
		p4 = (long double)p[4].hi + p[4].lo;
		p5 = (long double)p[5].hi + p[5].lo;
		p6 = (long double)p[6].hi + p[6].lo;
		p7 = (long double)p[7].hi + p[7].lo;
		p8 = (long double)p[8].hi + p[8].lo;

		base = (((((((p8*x+p7)*x+p6)*x+p5)*x+p4)*x+p3)*x+p2)*x+p1)*x+p0;
		hpow = h;
		off = hpow * (((((((8*p8*x+7*p7)*x+6*p6)*x+5*p5)*x+4*p4)*x+
						3*p3)*x+2*p2)*x+p1);
		hpow *= h;
		off += hpow * ((((((28*p8*x+21*p7)*x+15*p6)*x+10*p5)*x+
						6*p4)*x+3*p3)*x+p2);
		hpow *= h;
		off += hpow * (((((56*p8*x+35*p7)*x+20*p6)*x+10*p5)*x+4*p4)*x+p3);
		hpow *= h;
		off += hpow * ((((70*p8*x+35*p7)*x+15*p6)*x+5*p5)*x+p4);
		hpow *= h;
		off += hpow * (((56*p8*x+21*p7)*x+6*p6)*x+p5);
		hpow *= h;
		off += hpow * ((28*p8*x+7*p7)*x+p6);
		hpow *= h;
		off += hpow * (8*p8*x+p7);
		hpow *= h;
		off += hpow * p8;
		break;
	default:
		base = off = 0;
		break;
	}
	return base + off;
}

/*------------------------------------------------------------------*/
//static
static long double integrand(long double x, long double h, void *params) {

	/* callback for numerical integration */

	dparam_t *aux = (dparam_t *)params;
	long double polyval;

	polyval = get_polyval(aux->rpoly, x, h) *
		  get_polyval(aux->apoly, x, h);
	return powl(fabsl(polyval), aux->power);
}

/*------------------------------------------------------------------*/
#define INTEGRATE_LIMIT 1e12L

uint32 analyze_poly_size(integrate_t *integ_aux,
			ddpoly_t *rpoly, ddpoly_t *apoly, 
			double *result) {

	uint32 i, j;
	uint32 rdeg, adeg;
	dparam_t params;
	dd_complex_t roots[2*MAX_POLY_DEGREE];
	uint32 num_roots;
	long double endpoints[2*MAX_POLY_DEGREE+2];
	uint32 num_endpoints;
	uint32 integrate_status;

	rdeg = rpoly->degree;
	adeg = apoly->degree;
	params.power = -2.0L / (rdeg + adeg);
	params.rpoly = rpoly;
	params.apoly = apoly;

	/* Rather than use Murphy's method to rate the average
	   size of polynomial values, we use a result of D.J.
	   Bernstein: For rational poly R(x) and algebraic poly
	   A(x), the number of polynomial values where x is rational
	   and the size of A(x)*R(x) achieves a given value is 
	   proportional to the following superelliptic integral:

	   	dx / ((R(x) * A(x))^2) ^ (1/(deg(R(x))+deg(A(x))))

	   for x from -infinity to +infinity. Larger values of
	   this integral imply more values that get found by
	   a siever. Bernstein writes that this estimate is 
	   "extremely accurate", but has not elaborated to date.
	   The integration variable x refers to the a/b values used
	   by a siever, and it is both more realistic and simpler to
	   make the integration interval finite but large 
	   
	   The integrand takes on a wide range of values depending
	   on how close x is to a root of R(x)*A(x), so we have to
	   partition the integral */


	/* find the roots of R(x)*A(x) */

	if (find_poly_roots(params.rpoly->coeff, rdeg, roots)) {
		printf("rational poly rootfinder failed\n");
		return 1;
	}
	num_roots = rdeg;
	if (find_poly_roots(params.apoly->coeff, adeg, roots + num_roots)) {
		printf("algebraic poly rootfinder failed\n");
		return 1;
	}
	num_roots += adeg;

	/* squeeze out roots whose real part would not lie
	   in the integration interval, along with all complex 
	   conjugates of complex roots.

	   We cannot remove all complex roots because if the
	   imaginary part of the root is small then the value
	   of A(x)*R(x) is 'almost' a singularity at this point,
	   and ignoring it would throw off the numerical integrator */
	   
	for (i = j = 0; i < num_roots; i++) {
		if (roots[i].i.hi < 0.0 || 
		    (long double)roots[i].r.hi + roots[i].r.lo <= -INTEGRATE_LIMIT ||
		    (long double)roots[i].r.hi + roots[i].r.lo >= INTEGRATE_LIMIT)
			continue;
		endpoints[j++] = (long double)roots[i].r.hi + roots[i].r.lo;
	}
	endpoints[j] = -INTEGRATE_LIMIT;
	endpoints[j+1] = INTEGRATE_LIMIT;
	num_endpoints = j + 2;

	/* sort the endpoints into increasing order */

	qsort(endpoints, (size_t)num_endpoints,
			sizeof(long double), compare_long_double);
	num_endpoints = deduplicate_endpoints(endpoints, num_endpoints);

	/* integrate */

	*result = 0.0;

	integrate_status = integrate_run_ld(integ_aux, integrand,
			&params, endpoints, num_endpoints);

	/* test for convergence */

	if (integrate_status != 0 || !isfinite(integ_aux->result) ||
		!isfinite(integ_aux->error) || integ_aux->result > 1.0L ||
	    integ_aux->error > SIZE_EPS * fabsl(integ_aux->result)) {
		if (!isfinite(integ_aux->result) || !isfinite(integ_aux->error))
			printf("size integral returned a non-finite result; continuing with MurphyE\n");
		else
			printf("size integral did not converge; continuing with MurphyE: %Le %Le\n",
					integ_aux->error,
					(long double)SIZE_EPS * fabsl(integ_aux->result));
		return 2;
	}
	*result = (double)integ_aux->result;
	return 0;
}

/*------------------------------------------------------------------*/
//static
static long double eval_dpoly(ldpoly_t *poly,
			long double x0, long double xh,
			long double y0, long double yh) {

	/* evaluate poly(x0+xh, y0+yh) using a Taylor series
	   centered at poly(x0,y0). We have to do this because
	   the numerical integrator will sample the integrand 
	   extremely close to poly(x,y)=0, and in that case
	   xh and yh will be of such different magnitude compared
	   to x0 and y0 that we will run into numerical trouble */

	uint32 i, j, k;
	uint32 deg = poly->degree;
	long double *coeff = poly->coeff;
	long double xbinom[MAX_POLY_DEGREE+1][MAX_POLY_DEGREE+1];
	long double ybinom[MAX_POLY_DEGREE+1][MAX_POLY_DEGREE+1];
	long double sum[MAX_POLY_DEGREE+1];
	long double *xrow, *yrow;
	long double res;

	xbinom[1][0] = xh;
	xbinom[1][1] = x0;
	for (i = 2; i <= deg; i++) {

		long double *polyj = xbinom[i-1];
		long double *polyk = xbinom[1];
		long double *row = xbinom[i];

		for (j = 0; j <= i; j++)
			row[j] = 0;

		for (j = 0; j < i; j++) {
			row[j+0] += polyj[j] * polyk[0];
			row[j+1] += polyj[j] * polyk[1];
		}
	}

	ybinom[1][0] = yh;
	ybinom[1][1] = y0;
	for (i = 2; i <= deg; i++) {

		long double *polyj = ybinom[i-1];
		long double *polyk = ybinom[1];
		long double *row = ybinom[i];

		for (j = 0; j <= i; j++)
			row[j] = 0;

		for (j = 0; j < i; j++) {
			row[j+0] += polyj[j] * polyk[0];
			row[j+1] += polyj[j] * polyk[1];
		}
	}

	xrow = xbinom[deg];
	yrow = ybinom[deg];
	for (i = 0; i <= deg; i++)
		sum[i] = xrow[i] * coeff[deg] + yrow[i] * coeff[0];

	for (i = 1; i < deg; i++) {

		uint32 xdeg = i;
		uint32 ydeg = deg - i;

		xrow = xbinom[xdeg];
		yrow = ybinom[ydeg];
		for (j = 0; j <= xdeg; j++) {
			for (k = 0; k <= ydeg; k++) {
				sum[j+k] += coeff[i] * xrow[j] * yrow[k];
			}
		}
	}

	res = sum[0];
	for (i = 1; i <= deg; i++)
		res += sum[i];

	return res;
}

/*------------------------------------------------------------------*/
//static
static long double murphy_integrand(long double r, long double h, void *params) {

	murphy_param_t *p = (murphy_param_t *)params;
	long double x0, xh, y0, yh;
	long double polyval_r, polyval_a;

	/* we need to convert the angular measure (r+h), with
	   r and h of possibly very different magnitudes, into
	   cartesian measures (x0+xh, y0+yh) so that we can use
	   the homogeneous form of the NFS polynomials */

	if (fabsl(h) > 0.1L) {
		x0 = cosl(r + h);
		y0 = sinl(r + h);
		xh = yh = 0;
	}
	else {
		uint32 i;
		long double term, hpow;

		/* sum the Taylor series for cos(r+h) and sin(r+h)
		   simultaneously */

		x0 = cosl(r);
		y0 = sinl(r);
		hpow = h;
		xh = -y0 * h;
		yh = x0 * h;

		for (i = 0; i < NUM_RECIP_FACTORIALS; i += 2) {

			hpow *= -h;
			term = hpow * recip_factorial[i];

			xh += x0 * term;
			yh += y0 * term;

			hpow *= h;
			term = hpow * recip_factorial[i+1];

			xh -= y0 * term;
			yh += x0 * term;

			if (fabsl(term) <= LDBL_EPSILON * (fabsl(xh) + fabsl(yh)))
				break;
		}
	}

	/* skew the coordinates */

	x0 *= p->skew_x;
	xh *= p->skew_x;
	y0 *= p->skew_y;
	yh *= p->skew_y;

	/* evaluate the NFS polynomials at the skewed coordinates */

	polyval_r = eval_dpoly(&p->rpoly, x0, xh, y0, yh);
	polyval_a = eval_dpoly(&p->apoly, x0, xh, y0, yh);

	/* polyval_[ra] give a measure of the size of sieve values
	   contained in a ray emanating from the origin at an angle 
	   of (r+h) radians. The integrand is the probability that
	   sieve values on this ray are [ra]fb-limit-smooth, after 
	   small primes are removed */

	return (long double)dickman(p->dickman_aux,
			(double)((logl(fabsl(polyval_r)) + p->root_score_r) /
				p->log_rfb_limit)) *
	       (long double)dickman(p->dickman_aux,
			(double)((logl(fabsl(polyval_a)) + p->root_score_a) /
				p->log_afb_limit));
}

/*------------------------------------------------------------------*/
uint32 analyze_poly_murphy(integrate_t *integ_aux, dickman_t *dickman_aux,
			ddpoly_t *rpoly, double root_score_r,
			ddpoly_t *apoly, double root_score_a,
			double skewness, double *result,
			uint32 *num_real_roots) {

	/* Given the skewness and root score for an NFS polynomial
	   pair, calculate the probability that an average sieve 
	   value in the sieving region has all rational (resp. algebraic)
	   factors less than rfb_limit (resp. afb_limit) 
	 
	   Ideally the sieving area and factor base limits should vary
	   with the size of the NFS input, but we fix them here to
	   be compatible with the code in pol51. That code uses a
	   trapezoidal approximation to the integral and computes
	   Dickman's function via linear interpolation from pre-tabulated
	   values. The following uses a full numerical integrator and 
	   the classical Dickman series instead, but the integrand is
	   so smooth most of the time that the end effect is the same.
	   This code uses about 90% fewer integrand evaluations though */

	uint32 i, j;
	murphy_param_t params;
	dd_complex_t roots[2*MAX_POLY_DEGREE];
	long double angles[2*MAX_POLY_DEGREE+2];
	uint32 num_roots, num_angles;
	uint32 rdeg = rpoly->degree;
	uint32 adeg = apoly->degree;
	uint32 integrate_status;

	const long double rfb_limit = 5000000.0L;
	const long double afb_limit = 10000000.0L;
	const long double sieve_area = 1e16L;

	params.dickman_aux = dickman_aux;
	params.root_score_r = root_score_r;
	params.root_score_a = root_score_a;
	params.rfb_limit = rfb_limit;
	params.afb_limit = afb_limit;
	params.log_rfb_limit = logl(rfb_limit);
	params.log_afb_limit = logl(afb_limit);
	params.skew_x = sqrtl(sieve_area * skewness);
	params.skew_y = params.skew_x / skewness;

	params.rpoly.degree = rdeg;
	for (i = 0; i <= rdeg; i++)
		params.rpoly.coeff[i] = (long double)rpoly->coeff[i].hi +
			rpoly->coeff[i].lo;

	params.apoly.degree = adeg;
	for (i = 0; i <= adeg; i++)
		params.apoly.coeff[i] = (long double)apoly->coeff[i].hi +
			apoly->coeff[i].lo;

	/* find the roots of rpoly * apoly */

	if (find_poly_roots(rpoly->coeff, rdeg, roots)) {
		printf("rational poly rootfinder failed\n");
		return 1;
	}
	num_roots = rdeg;
	if (find_poly_roots(apoly->coeff, adeg, roots + num_roots)) {
		printf("algebraic poly rootfinder failed\n");
		return 1;
	}
	num_roots += adeg;

	*num_real_roots = 0;
	for (i = 0; i < adeg; i++) {
		if (dd_cmp_d(roots[rdeg+i].i, 0.0) == 0)
			(*num_real_roots)++;
	}

	/* convert the roots to angles between 0 and pi. Since the
	   integrator will skew values of x and y derived from these
	   angles, skew the roots the other way to compensate */

	for (i = j = 0; i < num_roots; i++) {

		if ((long double)roots[i].i.hi + roots[i].i.lo < 0.0L)
			continue;

		angles[j++] = atan2l(1.0L,
			((long double)roots[i].r.hi + roots[i].r.lo) / skewness);
	}
	angles[j] = 0.0;
	angles[j+1] = acosl(-1.0L);
	num_angles = j + 2;

	/* sort in order of increasing angle */

	qsort(angles, (size_t)num_angles, sizeof(long double),
		compare_long_double);
	num_angles = deduplicate_endpoints(angles, num_angles);

	integrate_status = integrate_run_ld(integ_aux, murphy_integrand,
			&params, angles, num_angles);

	if (integrate_status != 0 || !isfinite(integ_aux->result) ||
		!isfinite(integ_aux->error))
	{
		printf("MurphyE integrator failed (status %u, result %Le)\n",
			integrate_status, integ_aux->result);
		*result = 0.0;
		return 2;
	}

	*result = (double)(integ_aux->result / acosl(-1.0L));
	return 0;
}
