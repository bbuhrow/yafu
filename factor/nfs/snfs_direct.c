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

#include <stdio.h>
#include "nfs_impl.h"
#include "ytools.h"
#include "gmp_xface.h"
#include <math.h>

void find_direct_form(mpz_t n, snfs_t* form, int verbose, char* flogname)
{
    int b, p, found = 0, i, deg;
    int c[10] = { 0 };
    mpz_t t, r, g, m;

    // find the following forms:
    // c1*m^n + c2*m^(n-1) + c3*m^(n-2) ... + cn
    // where c1...cn are all small, m=b^p, and nmax = 6.
    // then c1...cn are the coefficients of the algebraic polynomial,
    // Y1=-1, Y0=m is the rational polynomial, and n is the degree.
    // we search b=2..12 and p such that m<10^75 or so.

    mpz_init(t);
    mpz_init(g);
    mpz_init(r);
    mpz_init(m);

    for (b = 19; b > 1; b--)
    {
        mpz_set_ui(m, (unsigned long)b);

        int maxp = (int)(75 * (log(10) / log(b)));

        if (verbose > 3)
            printf("nfs: checking m=%d^p forms, maxp = %d\n", b, maxp);

        for (p = maxp; p > 1; p--)
        {
            mpz_set_ui(m, (unsigned long)b);
            mpz_pow_ui(m, m, (unsigned long)p);

            if (verbose > 3)
                gmp_printf("checking m = %Zd = %d^%d\n", m, b, p);

            // if the remainder of n by m is small, that is a coefficient.
            // remove, reduce, and keep going until we either get a large
            // coefficient or n > 6
            mpz_set(t, n);
            found = 1;
            for (i = 0, deg = 0; i < 7; i++)
            {
                mpz_mod(r, t, m);
                if ((mpz_cmp_ui(r, 10000) < 1))
				{
					if (mpz_cmp_ui(r, 0) > 0)
						deg = i;
                    c[i] = (int)mpz_get_ui(r);
                    mpz_sub_ui(t, t, (unsigned long)c[i]);
                    mpz_tdiv_q(t, t, m);
					//printf("found coeff x^%d = %d, degree is now %d\n", i, c[i], deg);
                }
                else
                {
                    mpz_sub(r, m, r);
					if ((mpz_cmp_ui(r, 10000) < 1))
                    {
						if (mpz_cmp_ui(r, 0) > 0)
							deg = i;
                        c[i] = -(int)mpz_get_ui(r);
                        mpz_add_ui(t, t, (unsigned long)(-c[i]));
                        mpz_tdiv_q(t, t, m);
						//printf("found coeff x^%d = %d, degree is now %d\n", i, c[i], deg);
                    }
                    else
                    {
                        found = 0;
                        break;
                    }
                }
            }

            // our test mpz 't' must now be 0 for the input to be represented by any
            // small-coefficient form we may have found.
            if (mpz_cmp_ui(t, 0) > 0)
            {
                found = 0;
            }

            // also, insist that we have at least degree 4.
            if (deg < 4)
            {
                found = 0;
            }
            
            if (found)
            {
                char nstr[128];
                char sign;
                strcpy(nstr, "");

                form->form_type = SNFS_DIRECT;
                mpz_set_ui(form->base1, (unsigned long)b);
                form->exp1 = p;
                for (i = 8; i >= 0; i--)
                {
                    mpz_set_si(form->c[i], c[i]);
                }

                if (verbose >= 0)
                {
                    printf("nfs: input divides ");
                    for (i = 6; i > 0; i--)
                    {                       
                        if (abs(c[i]) > 0)
                        {
                            if (c[i] > 0) sign = '+'; else sign = '-';
                            printf("%c%d*(%d^%d)^%d ", sign, abs(c[i]), b, p, i);
                            snprintf(nstr + strlen(nstr), sizeof(nstr) - strlen(nstr), "%c%d*(%d^%d)^%d ", sign, abs(c[i]), b, p, i);
                        }
                    }
                    if (c[i] > 0) sign = '+'; else sign = '-';
                    printf("%c%d\n", sign, abs(c[i]));
                    snprintf(nstr + strlen(nstr), sizeof(nstr) - strlen(nstr), "%c%d", sign, abs(c[i]));
                }
                logprint_oc(flogname, "a", "nfs: input divides %s\n", nstr);

                mpz_set(form->n, n);
                goto done;
            }
        }
    }

done:
    mpz_clear(t);
    mpz_clear(m);
    mpz_clear(g);
    mpz_clear(r);

    return;
}
