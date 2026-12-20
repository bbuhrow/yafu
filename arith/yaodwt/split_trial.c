// Standalone split-sign experiment. Reuse the internal FFT and extension kernels
// without changing the production layout or exposing new public entry points.
#define YD_RADIX7
#include "yao_dwt.c"
#include "yao_dwt_mod.c"
#include <time.h>
#include "split_fast.h"

enum { DIRECT_FORWARD=1, DIRECT_INVERSE=2, C_BRANCHES=4, B_BRANCHES=8, RAD4=16, RAD7=32, PAIR_C=64,
       B_SQUARE=128, RAD8=256, ROOTS=512,
       PREVIOUS=DIRECT_FORWARD|DIRECT_INVERSE|C_BRANCHES|B_BRANCHES|RAD4|RAD7,
       EXPERIMENTS=B_SQUARE|RAD8|ROOTS,
       RAD16=1024, OUTER_TILE=2048, BASE8=PREVIOUS|RAD8|ROOTS,
       PAD_LINES=5, BLOCK7=4096, FUSE74=8192, MATRIX=16384, REUSE=32768,
       SPLIT_B=65536, CONTIG=131072, SPLIT_C=262144, BLOCKED=524288, FUSE1=1048576,
       NTSTORE=2097152, PWV=4194304, PWM=8388608, SINKB=16777216 };

// Longest branch, in complex points, the branch schedule will take. The
// limit predates the blocked descent, which now subdivides inside a branch
// (yd_cut), so a long branch no longer has to live in L2 whole.
#define YD_BRANCH_MAX 262144

// Sub-block length, in complex points, for the blocked branch descent.
// One point is 8 lanes x 2 doubles = 128 bytes, so 4096 points is 512 KiB.
static int yd_cut_size = 4096;

// Digit-array bytes at or above which non-temporal stores are used.
static size_t yd_nt_min = 8u<<20;

// Two ways to get pw[k] / ipw[k] into the carry step, both replacing the
// vbroadcastsd of an 8-byte scalar table entry.
//
// PWV pre-broadcasts the tables to 8 lanes, so a plain aligned load replaces
// the broadcast. On this microarchitecture vbroadcastsd from memory is
// already a single load-port uop, identical in cost to vmovapd, so this
// cannot save a uop and multiplies the table by eight. It is here because it
// is E10(a)'s stated disproving test, not because it is expected to win.
//
// PWM goes the other way. Since e[k] = ceil(wk/N), the digit width
// e[k+1] - e[k] takes only two values, so pw[k] is one of two constants and
// a byte per digit selects between two registers. That is one byte of table
// per digit against sixteen, 256 KiB against 2 MiB at 32M, for two extra
// blend uops.
static double *yd_pwv,*yd_ipwv;      // [8N] pre-broadcast
static unsigned char *yd_wide;       // [N] 0x00 = narrow digit, 0xff = wide
static double yd_pw_lo,yd_pw_hi,yd_ipw_lo,yd_ipw_hi;
static int yd_tab_n;                 // which N the tables above were built for
static int yd_pwmode,yd_sinkblk;

static void build_pw_tables(yd_ctx_t *c)
{
    if (yd_tab_n==c->N) return;
    _mm_free(yd_pwv); _mm_free(yd_ipwv); free(yd_wide);
    yd_pwv=_mm_malloc((size_t)c->N*64,64);
    yd_ipwv=_mm_malloc((size_t)c->N*64,64);
    yd_wide=malloc(c->N);
    double lo=c->pw[0],hi=c->pw[0];
    for (int k=0;k<c->N;k++) {
        if (c->pw[k]<lo) lo=c->pw[k];
        if (c->pw[k]>hi) hi=c->pw[k];
    }
    yd_pw_lo=lo; yd_pw_hi=hi; yd_ipw_lo=1.0/lo; yd_ipw_hi=1.0/hi;
    for (int k=0;k<c->N;k++) {
        yd_wide[k]=(c->pw[k]==hi)?0xff:0x00;
        for (int l=0;l<8;l++) {
            yd_pwv[(size_t)k*8+l]=c->pw[k];
            yd_ipwv[(size_t)k*8+l]=c->ipw[k];
        }
    }
    yd_tab_n=c->N;
}

// pwmode: 0 broadcast from the scalar table, 1 load the pre-broadcast table,
// 2 blend the two constants under the per-digit byte. Constant at each call
// site, so only one arm survives in the loop.
static inline vd digit_pw(yd_ctx_t *c,int k,int pwmode)
{
    if (pwmode==1) return LD(yd_pwv+8*(size_t)k);
    if (pwmode==2) return _mm512_mask_mov_pd(BC(yd_pw_lo),yd_wide[k],BC(yd_pw_hi));
    return BC(c->pw[k]);
}

static inline vd digit_ipw(yd_ctx_t *c,int k,int pwmode)
{
    if (pwmode==1) return LD(yd_ipwv+8*(size_t)k);
    if (pwmode==2) return _mm512_mask_mov_pd(BC(yd_ipw_lo),yd_wide[k],BC(yd_ipw_hi));
    return BC(c->ipw[k]);
}

typedef struct {
    ydm_ctx_t m;
    yd_ctx_t *half;
    yd_vec_t t,u,f,g,h;
    mpz_t b[8],c[8],bi[8],inv[8],ci[8],mb,mc;
    double peak[4],scale[8];
    yd_vec_t scaled_h,low_fft;
    int scaled,fold;
    uint64_t kb,kc,L;
    double *flo,*fhi;
    double profile[2][8];
    double phases[3][8];
    int detail,phase_row,fixed_n;
    // Print setup rejections. The harness wants them; a library caller that
    // retries with another w does not.
    int diag;
    // Non-NULL turns square() into a multiply: the B and C pointwise stages
    // take these pretransformed planes of the second operand instead of
    // squaring. mulr is that operand's redundant residue mod 2^52.
    yd_vec_t *bmul,*cmul;
    uint64_t mulr;
    int profiling,inject,opt;
    compact_matrix compact[2];
    int factored,profile_index,direct,packing,ready,keep,fallbacks;
    // Non-owning branch view with stride-one fundamental roots.
    yd_ctx_t inner;
    double *ordered;
    int *freq;
    double top_weight[3];
} trial;

static inline int outer_pad(const trial *a)
{
    return (a->direct & OUTER_TILE)?PAD_LINES:0;
}

static inline int terminal_radix(const trial *a)
{
    return (a->direct & RAD16)?16:((a->direct & RAD8)?8:0);
}

// The odd part of a transform length: the outer radix the layout will use,
// or 0 if the length is not one the ladder builds.
static int outer_radix(int T)
{
    int odd=T;
    while (odd && !(odd&1)) odd>>=1;
    return (odd==1||odd==3||odd==5||odd==7)?odd:0;
}

// The outer butterfly, for the fused boundaries. fixed7 is the
// constant-folded radix-7; dft3 and dft5 are the ones first_stage uses, so
// r0 = 3 and 5 share their twiddle convention exactly.
static inline void outer_dft(const trial *a,int r0,vd *xr,vd *xi,double sign)
{
    if (r0==7) { if (a->direct & RAD7) fixed7(xr,xi,sign); else dft7(xr,xi,sign); }
    else if (r0==5) dft5(xr,xi,sign);
    else dft3(xr,xi,sign);
}

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec+t.tv_nsec*1e-9;
}

// The product and both transform boundaries are fused with other
// arithmetic. Time the actual loops without splitting them for profiling.
enum { INPUT7, FWD_COL, FWD_ROW, POINTWISE, INV_ROW, INV_COL, OUTPUT7, REPAIR };
static inline double tick(trial *a) { return a->detail?now():0; }
static inline void mark(trial *a,int phase,double *t)
{
    if (a->detail) {
        double end=now();
        a->phases[a->phase_row][phase]+=end-*t;
        *t=end;
    }
}

#include "outer_fft.h"

// B uses even/odd packing. C evaluates the low and high halves together
// at i * sqrt(d) and twists the degree-k term by exp(i*pi*k/T).
// Load the r0 weighted inputs straight into the outer butterfly, so the
// forward never writes a spectrum the FFT reads straight back.
__attribute__((always_inline))
static inline void fused_forward(trial *a,int plus,double *x,yd_vec_t t,int outer_only,int r0)
{
    yd_ctx_t *c=a->m.c,*hctx=a->half;
    int H=c->N/2,m=hctx->m,stride=m+outer_pad(a);
    for (int j=0;j<m;j++) {
        vd xr[YD_OUTER],xi[YD_OUTER];
        for (int u=0;u<r0;u++) {
            int k=j+u*m;
            int l=plus?k:2*k,h=plus?k+H:l+1;
            weight_pair(c,hctx,plus,k,LD(x+8*l),LD(x+8*h),xr+u,xi+u);
        }
        outer_dft(a,r0,xr,xi,-1.0);
        for (int u=0;u<r0;u++) {
            int k=j+u*stride;
            if (j && u) {
                CMUL(xr[u],xi[u],xr[u],xi[u],BC(hctx->twr[j*u]),BC(hctx->twi[j*u]));
            }
            ST(t.re+8*k,xr[u]); ST(t.im+8*k,xi[u]);
        }
    }
    if (!outer_only) branch_fft(hctx,t,0,0);
}

static void forward_part(trial *a, int plus, double *x, yd_vec_t t,int outer_only)
{
    yd_ctx_t *c=a->m.c;
    int H=c->N/2;
    yd_ctx_t *hctx=a->half;
    if (outer_only && (a->direct & (BLOCK7|FUSE74))) {
        outer_forward(a,t,x,plus);
        return;
    }
    // Load the seven weighted inputs directly into the outer butterfly.
    if ((a->direct & DIRECT_FORWARD) && hctx->r0>1) {
        // Specialized per radix: with r0 a constant the butterfly's 2 r0
        // accumulators stay in registers and the loops unroll. Leaving r0 a
        // variable costs 5-9% at r0 == 7.
        if (hctx->r0==7) fused_forward(a,plus,x,t,outer_only,7);
        else if (hctx->r0==5) fused_forward(a,plus,x,t,outer_only,5);
        else fused_forward(a,plus,x,t,outer_only,3);
        return;
    }
    for (int k=0;k<H;k++) {
        int l=plus?k:2*k,h=plus?k+H:l+1;
        pack_pair(c,hctx,t,plus,k,LD(x+8*l),LD(x+8*h));
    }
    if (outer_only) { if (hctx->r0>1) first_stage(hctx,t.re,t.im,NULL,NULL); }
    else if (a->opt & LOCAL_FFT) local_fft(a->half,t,0);
    else fft_dif(a->half,t.re,t.im);
}

static void forward(trial *a,int plus,double *x,yd_vec_t t)
{
    forward_part(a,plus,x,t,0);
}

// ---- Fused boundaries for the power-of-two (r0 == 1) layout -------------
// With no outer radix-7 stage, forward_part writes a whole weighted
// spectrum that the FFT then reads back, and the inverse reads the whole
// spectrum again after its last stage. Each is a full 14.7 MiB round trip
// at 32M. For r0 == 1 the first forward stage and the last inverse stage
// are a single radix-4 butterfly over the identity input permutation
// (length N, one block, twiddle step 1), so both passes fold into it.
// This mirrors what DIRECT_FORWARD and DIRECT_INVERSE already do around
// the radix-7 butterfly when r0 == 7.

static inline int fuse1_ok(const trial *a)
{
    return (a->direct & FUSE1) && a->half->r0==1 && a->half->logm>=2 &&
           !(a->direct & (MATRIX|CONTIG|FUSE74|BLOCK7|OUTER_TILE|PAIR_C|SPLIT_B|SPLIT_C));
}

// Weighting folded into the first radix-4 DIF: dif4_strip with len = N,
// blk = 0, step = 1, reading weighted digit pairs instead of the spectrum.
static void packed_dif4(trial *a,yd_ctx_t *h,yd_vec_t t,const double *x,int plus)
{
    yd_ctx_t *c=a->m.c;
    int H=c->N/2,q=h->N>>2;
    double *re=t.re,*im=t.im;
    for (int j=0;j<q;j++) {
        vd ar[4],ai[4];
        for (int s=0;s<4;s++) {
            int k=j+s*q,l=plus?k:2*k,g=plus?k+H:2*k+1;
            weight_pair(c,a->half,plus,k,LD(x+8*l),LD(x+8*g),ar+s,ai+s);
        }
        vd t0r=ADD(ar[0],ar[2]),t0i=ADD(ai[0],ai[2]);
        vd t1r=SUB(ar[0],ar[2]),t1i=SUB(ai[0],ai[2]);
        vd t2r=ADD(ar[1],ar[3]),t2i=ADD(ai[1],ai[3]);
        vd t3r=SUB(ai[1],ai[3]),t3i=SUB(ar[3],ar[1]);          // -i (a1 - a3)
        vd y0r=ADD(t0r,t2r),y0i=ADD(t0i,t2i),y1r=SUB(t0r,t2r),y1i=SUB(t0i,t2i);
        vd y2r=ADD(t1r,t3r),y2i=ADD(t1i,t3i),y3r=SUB(t1r,t3r),y3i=SUB(t1i,t3i);
        if (j) {
            CMUL(y1r,y1i,y1r,y1i,BC(h->twr[2*j]),BC(h->twi[2*j]));
            CMUL(y2r,y2i,y2r,y2i,BC(h->twr[j]),BC(h->twi[j]));
            CMUL(y3r,y3i,y3r,y3i,BC(h->twr[3*j]),BC(h->twi[3*j]));
        }
        int o=8*j;
        ST(re+o,y0r);        ST(im+o,y0i);
        ST(re+o+8*q,y1r);    ST(im+o+8*q,y1i);
        ST(re+o+16*q,y2r);   ST(im+o+16*q,y2i);
        ST(re+o+24*q,y3r);   ST(im+o+24*q,y3i);
    }
}

static void packed_forward1(trial *a,yd_ctx_t *h,yd_vec_t t,const double *x,int plus)
{
    int q=h->N>>2,radix=terminal_radix(a);
    double stamp=tick(a);
    packed_dif4(a,h,t,x,plus);
    mark(a,INPUT7,&stamp);
    for (int s=0;s<4;s++) one_branch(h,t.re,t.im,0,s*q,q,0,radix);
    mark(a,FWD_ROW,&stamp);
}

// The last inverse radix-4 stage with unweighting, rounding, error
// measurement and carry folded in. Its four outputs land at j, j+q, j+2q
// and j+3q, so each quarter owns one carry chain and the chains cover
// contiguous digit ranges: four for B (digits 2k, 2k+1), eight for C
// (digits k and k+N/2 lie in different halves).
__attribute__((always_inline))
static inline void packed_sink_body(trial *a,yd_ctx_t *h,yd_vec_t t,double *x,int plus,int stage,int nt,int pwmode)
{
    yd_ctx_t *c=a->m.c;
    int H=c->N/2,q=h->N>>2,chains=plus?8:4;
    vd err=BC(0),cy[8]={0};
    double *re=t.re,*im=t.im;
    for (int j=0;j<q;j++) {
        int o=8*j,ox=o+8*q,oy=ox+8*q,oz=oy+8*q;
        vd ar=LD(re+o),ai=LD(im+o),br=LD(re+ox),bi=LD(im+ox);
        vd cr=LD(re+oy),ci=LD(im+oy),dr=LD(re+oz),di=LD(im+oz);
        if (j) {
            CMULC(br,bi,br,bi,BC(h->twr[2*j]),BC(h->twi[2*j]));
            CMULC(cr,ci,cr,ci,BC(h->twr[j]),BC(h->twi[j]));
            CMULC(dr,di,dr,di,BC(h->twr[3*j]),BC(h->twi[3*j]));
        }
        vd ur=ADD(ar,br),ui=ADD(ai,bi),vr=SUB(ar,br),vi=SUB(ai,bi);
        vd pr=ADD(cr,dr),pi=ADD(ci,di),sr=SUB(cr,dr),si=SUB(ci,di);
        vd outr[4],outi[4];
        outr[0]=ADD(ur,pr); outi[0]=ADD(ui,pi);
        outr[1]=SUB(vr,si); outi[1]=ADD(vi,sr);
        outr[2]=SUB(ur,pr); outi[2]=SUB(ui,pi);
        outr[3]=ADD(vr,si); outi[3]=SUB(vi,sr);
        for (int s=0;s<4;s++) {
            int k=j+s*q,l=plus?k:2*k,g=plus?k+H:2*k+1;
            vd u,v;
            if (plus) {
                CMULC(u,v,outr[s],outi[s],BC(a->half->ws[k]),BC(a->half->iws[k]));
                u=MUL(u,MUL(BC(8),IWIM(c,l))); v=MUL(v,MUL(BC(8),IWIM(c,g)));
            } else {
                u=MUL(outr[s],MUL(BC(2),IWRE(c,l)));
                v=MUL(outi[s],MUL(BC(2),IWRE(c,g)));
            }
            vd p=RND(u),z=RND(v);
            err=MAX(err,MAX(ABS(SUB(u,p)),ABS(SUB(v,z))));
            p=release_digit(p,cy+s,digit_pw(c,l,pwmode),digit_ipw(c,l,pwmode));
            z=release_digit(z,cy+(plus?4+s:s),digit_pw(c,g,pwmode),digit_ipw(c,g,pwmode));
            store_digit(x+8*l,p,nt); store_digit(x+8*g,z,nt);
        }
    }
    a->peak[stage]=fmax(a->peak[stage],_mm512_reduce_max_pd(err));
    // propagate reads the digits back at each chain boundary, so the
    // weakly ordered stores must be visible first.
    if (nt) _mm_sfence();
    for (int s=0;s<chains;s++)
        propagate(c,x,(s+1)*(c->N/chains),cy[s],plus?c->dim:c->dre);
}

// Two-pass sink. A radix-4 butterfly needs all four inputs, so the quarters
// cannot be split; what can be split is the butterfly from the digit write.
// Pass 1 does the butterfly, twist, unweight and round for a block of j into
// a 32 KiB L1 buffer, with no digit writes competing for fill buffers. Pass 2
// walks one slot at a time, so that slot's digits leave as a single
// sequential burst - one write stream for B, two for C - instead of four or
// eight interleaved. Chains stay independent and each still sees its digits
// in increasing order, so the output is bit-identical to packed_sink_body.
#define SINK_J 64
static double sink_buf[SINK_J*64] __attribute__((aligned(64)));

__attribute__((always_inline))
static inline void packed_sink_blk(trial *a,yd_ctx_t *h,yd_vec_t t,double *x,int plus,int stage,int nt,int pwmode)
{
    yd_ctx_t *c=a->m.c;
    int H=c->N/2,q=h->N>>2,chains=plus?8:4;
    vd err=BC(0),cy[8]={0};
    double *re=t.re,*im=t.im;
    for (int jb=0;jb<q;jb+=SINK_J) {
        int nj=(q-jb<SINK_J)?q-jb:SINK_J;
        for (int b=0;b<nj;b++) {
            int j=jb+b,o=8*j,ox=o+8*q,oy=ox+8*q,oz=oy+8*q;
            vd ar=LD(re+o),ai=LD(im+o),br=LD(re+ox),bi=LD(im+ox);
            vd cr=LD(re+oy),ci=LD(im+oy),dr=LD(re+oz),di=LD(im+oz);
            if (j) {
                CMULC(br,bi,br,bi,BC(h->twr[2*j]),BC(h->twi[2*j]));
                CMULC(cr,ci,cr,ci,BC(h->twr[j]),BC(h->twi[j]));
                CMULC(dr,di,dr,di,BC(h->twr[3*j]),BC(h->twi[3*j]));
            }
            vd ur=ADD(ar,br),ui=ADD(ai,bi),vr=SUB(ar,br),vi=SUB(ai,bi);
            vd pr=ADD(cr,dr),pi=ADD(ci,di),sr=SUB(cr,dr),si=SUB(ci,di);
            vd outr[4],outi[4];
            outr[0]=ADD(ur,pr); outi[0]=ADD(ui,pi);
            outr[1]=SUB(vr,si); outi[1]=ADD(vi,sr);
            outr[2]=SUB(ur,pr); outi[2]=SUB(ui,pi);
            outr[3]=ADD(vr,si); outi[3]=SUB(vi,sr);
            for (int sl=0;sl<4;sl++) {
                int k=j+sl*q,l=plus?k:2*k,g=plus?k+H:2*k+1;
                vd u,v;
                if (plus) {
                    CMULC(u,v,outr[sl],outi[sl],BC(a->half->ws[k]),BC(a->half->iws[k]));
                    u=MUL(u,MUL(BC(8),IWIM(c,l))); v=MUL(v,MUL(BC(8),IWIM(c,g)));
                } else {
                    u=MUL(outr[sl],MUL(BC(2),IWRE(c,l)));
                    v=MUL(outi[sl],MUL(BC(2),IWRE(c,g)));
                }
                vd p=RND(u),z=RND(v);
                err=MAX(err,MAX(ABS(SUB(u,p)),ABS(SUB(v,z))));
                ST(sink_buf+(b*8+sl*2)*8,p); ST(sink_buf+(b*8+sl*2+1)*8,z);
            }
        }
        for (int sl=0;sl<4;sl++)
            for (int b=0;b<nj;b++) {
                int k=jb+b+sl*q,l=plus?k:2*k,g=plus?k+H:2*k+1;
                vd p=LD(sink_buf+(b*8+sl*2)*8),z=LD(sink_buf+(b*8+sl*2+1)*8);
                p=release_digit(p,cy+sl,digit_pw(c,l,pwmode),digit_ipw(c,l,pwmode));
                z=release_digit(z,cy+(plus?4+sl:sl),digit_pw(c,g,pwmode),digit_ipw(c,g,pwmode));
                store_digit(x+8*l,p,nt); store_digit(x+8*g,z,nt);
            }
    }
    a->peak[stage]=fmax(a->peak[stage],_mm512_reduce_max_pd(err));
    if (nt) _mm_sfence();
    for (int sl=0;sl<chains;sl++)
        propagate(c,x,(sl+1)*(c->N/chains),cy[sl],plus?c->dim:c->dre);
}

static void packed_sink(trial *a,yd_ctx_t *h,yd_vec_t t,double *x,int plus,int stage)
{
    if (yd_sinkblk) {
        if (yd_pwmode==2) { if (yd_nt) packed_sink_blk(a,h,t,x,plus,stage,1,2);
                            else packed_sink_blk(a,h,t,x,plus,stage,0,2); }
        else if (yd_nt) packed_sink_blk(a,h,t,x,plus,stage,1,0);
        else packed_sink_blk(a,h,t,x,plus,stage,0,0);
        return;
    }
    if (yd_pwmode==1) { if (yd_nt) packed_sink_body(a,h,t,x,plus,stage,1,1);
                        else packed_sink_body(a,h,t,x,plus,stage,0,1); }
    else if (yd_pwmode==2) { if (yd_nt) packed_sink_body(a,h,t,x,plus,stage,1,2);
                             else packed_sink_body(a,h,t,x,plus,stage,0,2); }
    else if (yd_nt) packed_sink_body(a,h,t,x,plus,stage,1,0);
    else packed_sink_body(a,h,t,x,plus,stage,0,0);
}

static void packed_inverse1(trial *a,yd_ctx_t *h,yd_vec_t t,double *x,int plus,int stage)
{
    int q=h->N>>2,rad4=a->direct & RAD4,radix=terminal_radix(a);
    double stamp=tick(a);
    for (int s=0;s<4;s++) one_branch(h,t.re,t.im,1,s*q,q,rad4,radix);
    mark(a,INV_ROW,&stamp);
    packed_sink(a,h,t,x,plus,stage);
    mark(a,OUTPUT7,&stamp);
}

// Conjugate quarters, the radix-4 analogue of b_branches' 0, 1/6, 2/5, 3/4.
// Position p sits in quarter 2 b[L-1] + b[L-2]; bit reversal sends those to
// the low two bits of its frequency f, and the partner frequency is -f, so
// quarters 0 and 1 are self-conjugate and 2 pairs with 3. Completing a group
// before moving on keeps the product and the inverse inside the forward's
// working set: 4.2 MiB a quarter at 32M against 16.8 MiB for the whole array.
static const int quarter_group[3][2]={{0,0},{1,1},{2,3}};

static inline void quarter_fft(trial *a,yd_ctx_t *h,yd_vec_t t,int g,int inv)
{
    int q=h->N>>2,rad4=inv?(a->direct & RAD4):0,radix=terminal_radix(a);
    for (int e=0;e<2;e++) {
        int s=quarter_group[g][e];
        if (e && s==quarter_group[g][0]) break;
        one_branch(h,t.re,t.im,inv,s*q,q,rad4,radix);
    }
}

// (E + x O)(F + x G) = EF + z OG + x(EG + OF), z=x^2.
// Reconstruct twice each even and odd spectrum, hence scale by 4 on inverse.
static inline void product_range(trial *a,yd_vec_t t,yd_vec_t tq,yd_vec_t b,yd_vec_t bq,int lo,int hi,int sq)
{
    yd_ctx_t *h=a->half;
    for (int p=lo;p<hi;p++) {
        int q=h->part[p];
        if (q<p) continue;
        vd r=LD(t.re+8*p),i=LD(t.im+8*p),s=LD(tq.re+8*q),j=LD(tq.im+8*q);
        vd er=ADD(r,s),ei=SUB(i,j),or_=ADD(i,j),oi=SUB(s,r);
        vd ar,ai,br,bi,cr,ci,zr,zi;
        if (sq==1) {
            // (E + x O)^2 = E^2 + z O^2 + 2 x E O.
            ar=FMS(er,er,MUL(ei,ei)); ai=MUL(ADD(er,er),ei);
            br=FMS(or_,or_,MUL(oi,oi)); bi=MUL(ADD(or_,or_),oi);
            CMUL(cr,ci,er,ei,or_,oi);
            cr=ADD(cr,cr); ci=ADD(ci,ci);
        } else {
            r=LD(b.re+8*p); i=LD(b.im+8*p); s=LD(bq.re+8*q); j=LD(bq.im+8*q);
            vd fr=ADD(r,s),fi=SUB(i,j),gr=ADD(i,j),gi=SUB(s,r),dr,di;
            if (sq==2) {
                // t stores L, b stores H. Form the second operand of L(128H+L).
                fr=FMA(BC(128),fr,er); fi=FMA(BC(128),fi,ei);
                gr=FMA(BC(128),gr,or_); gi=FMA(BC(128),gi,oi);
            }
            CMUL(ar,ai,er,ei,fr,fi);
            CMUL(br,bi,or_,oi,gr,gi);
            CMUL(cr,ci,er,ei,gr,gi);
            CMUL(dr,di,or_,oi,fr,fi);
            cr=ADD(cr,dr); ci=ADD(ci,di);
        }
        vd wr,wi;
        if (a->direct & ROOTS) {
            wr=BC(a->ordered[2*p]); wi=BC(a->ordered[2*p+1]);
        } else {
            int f=(a->opt & LOCAL_FFT)?a->freq[p]:p/h->m+h->r0*rev(p%h->m,h->logm);
            wr=BC(h->twr[f]); wi=BC(h->twi[f]);
        }
        CMUL(zr,zi,br,bi,wr,wi);
        ar=ADD(ar,zr); ai=ADD(ai,zi);
        ST(t.re+8*p,SUB(ar,ci)); ST(t.im+8*p,ADD(ai,cr));
        if (p!=q) { ST(tq.re+8*q,ADD(ar,ci)); ST(tq.im+8*q,SUB(cr,ai)); }
    }
}

static void cyclic(trial *a,yd_vec_t t,yd_vec_t b)
{
    product_range(a,t,t,b,b,0,a->half->N,0);
}

static void negprod(trial *a, yd_vec_t t, yd_vec_t b, int add)
{
    for (int k=0;k<a->half->N*8;k+=8) {
        vd r,i;
        CMUL(r,i,LD(t.re+k),LD(t.im+k),LD(b.re+k),LD(b.im+k));
        if (add) { r=ADD(r,LD(a->u.re+k)); i=ADD(i,LD(a->u.im+k)); }
        ST(t.re+k,r); ST(t.im+k,i);
    }
}

// Sink the final outer butterfly into unweighting and carry.
// Each contiguous output segment owns its carry until the boundary repair.
__attribute__((always_inline))
static inline void direct_inverse_body(trial *a,int plus,yd_vec_t t,double *x,int stage,int outer_only,int nt,int r0)
{
    yd_ctx_t *c=a->m.c,*half=a->half;
    int H=half->N,m=half->m,stride=m+outer_pad(a);
    int restore=(stage==2 && (a->direct & SPLIT_B)) || stage==-1;
    if (stage==-1) stage=3;
    if (!outer_only) branch_fft(half,t,1,a->direct & RAD4);
    double stamp=tick(a);
    // One carry chain per output segment, two per segment on the plus base.
    vd err=BC(0),cy[2*YD_OUTER]={0};
    for (int j=0;j<m;j++) {
        vd xr[YD_OUTER],xi[YD_OUTER];
        for (int s=0;s<r0;s++) {
            int k=j+s*stride;
            xr[s]=LD(t.re+8*k); xi[s]=LD(t.im+8*k);
            if (j && s) {
                CMULC(xr[s],xi[s],xr[s],xi[s],BC(half->twr[j*s]),BC(half->twi[j*s]));
            }
        }
        outer_dft(a,r0,xr,xi,1.0);
        for (int s=0;s<r0;s++) {
            int k=j+s*m;
            vd r=xr[s],i=xi[s],u,v;
            int l=plus?k:2*k,h=plus?k+H:2*k+1;
            if (plus) {
                CMULC(u,v,r,i,BC(a->half->ws[k]),BC(a->half->iws[k]));
                u=MUL(u,MUL(BC(8),IWIM(c,l))); v=MUL(v,MUL(BC(8),IWIM(c,h)));
            } else {
                u=MUL(r,MUL(BC(2),IWRE(c,l))); v=MUL(i,MUL(BC(2),IWRE(c,h)));
            }
            vd p=RND(u),q=RND(v);
            err=MAX(err,MAX(ABS(SUB(u,p)),ABS(SUB(v,q))));
            if (restore) {
                // H^2 is already carried, so scaling by 4096 stays exact.
                p=FMA(BC(4096),LD(x+8*l),p);
                q=FMA(BC(4096),LD(x+8*h),q);
            }
            p=release_digit(p,cy+s,BC(c->pw[l]),BC(c->ipw[l]));
            q=release_digit(q,cy+s+r0*plus,BC(c->pw[h]),BC(c->ipw[h]));
            store_digit(x+8*l,p,nt); store_digit(x+8*h,q,nt);
        }
    }
    a->peak[stage]=fmax(a->peak[stage],_mm512_reduce_max_pd(err));
    mark(a,OUTPUT7,&stamp);
    if (nt) _mm_sfence();
    int chains=plus?2*r0:r0;
    for (int s=0;s<chains;s++)
        propagate(c,x,(s+1)*(c->N/chains),cy[s],plus?c->dim:c->dre);
    mark(a,REPAIR,&stamp);
}

// The split-B restore path reads x back inside the loop; leave those lines
// cached rather than reason about read-after-stream on the same addresses.
static void direct_inverse(trial *a,int plus,yd_vec_t t,double *x,int stage,int outer_only)
{
    int restore=(stage==2 && (a->direct & SPLIT_B)) || stage==-1;
    int nt=yd_nt && !restore;
    switch (a->half->r0) {
    case 7:
        if (nt) { direct_inverse_body(a,plus,t,x,stage,outer_only,1,7); }
        else { direct_inverse_body(a,plus,t,x,stage,outer_only,0,7); }
        break;
    case 5:
        if (nt) { direct_inverse_body(a,plus,t,x,stage,outer_only,1,5); }
        else { direct_inverse_body(a,plus,t,x,stage,outer_only,0,5); }
        break;
    default:
        if (nt) { direct_inverse_body(a,plus,t,x,stage,outer_only,1,3); }
        else { direct_inverse_body(a,plus,t,x,stage,outer_only,0,3); }
        break;
    }
}

static void inverse(trial *a, int plus, yd_vec_t t, double *x, int stage)
{
    yd_ctx_t *c=a->m.c;
    int H=c->N/2;
    if ((a->direct & DIRECT_INVERSE) && a->half->r0>1) {
        direct_inverse(a,plus,t,x,stage,0);
        return;
    }
    int fast=a->opt & LOCAL_FFT;
    if (!(a->half->r0==1 && (a->direct & B_BRANCHES))) {
        if (fast) local_fft(a->half,t,1);
        else fft_dit_inv(a->half,t.re,t.im);
    }
    double stamp=tick(a);
    vd err=BC(0),cy[4]={BC(0),BC(0),BC(0),BC(0)};
    int sections=fast && !plus ? 4 : 1;
    for (int j=0;j<H/sections;j++) for (int s=0;s<sections;s++) {
        int k=j+s*(H/sections);
        vd r=LD(t.re+8*k),i=LD(t.im+8*k),u,v;
        int l=plus?k:2*k,h=plus?k+H:2*k+1;
        if (plus) {
            CMULC(u,v,r,i,BC(a->half->ws[k]),BC(a->half->iws[k]));
            u=MUL(u,MUL(BC(8),IWIM(c,l))); v=MUL(v,MUL(BC(8),IWIM(c,h)));
        } else {
            u=MUL(r,MUL(BC(2),IWRE(c,l))); v=MUL(i,MUL(BC(2),IWRE(c,h)));
        }
        vd p=RND(u),q=RND(v);
        err=MAX(err,MAX(ABS(SUB(u,p)),ABS(SUB(v,q))));
        if (fast) {
            p=release_digit(p,&cy[s],BC(c->pw[l]),BC(c->ipw[l]));
            q=release_digit(q,&cy[plus?1:s],BC(c->pw[h]),BC(c->ipw[h]));
        }
        ST(x+8*l,p); ST(x+8*h,q);
    }
    a->peak[stage]=fmax(a->peak[stage],_mm512_reduce_max_pd(err));
    mark(a,OUTPUT7,&stamp);
    if (!fast) yd_carry(c,x,plus?c->dim:c->dre);
    else {
        int chains=plus?2:sections;
        for (int s=0;s<chains;s++)
            propagate(c,x,(s+1)*(c->N/chains),cy[s],plus?c->dim:c->dre);
    }
    mark(a,REPAIR,&stamp);
}

static void packed_outer(trial *a,yd_vec_t t)
{
    if (a->half->r0==1) return;
    yd_ctx_t *h=a->half;
    if (a->direct & (BLOCK7|FUSE74)) {
        outer_forward(a,t,NULL,0);
        return;
    }
    if (!(a->direct & RAD7) || h->r0!=7) {
        first_stage(h,t.re,t.im,NULL,NULL);
        return;
    }
    int stride=h->m+outer_pad(a);
    for (int j=0;j<h->m;j++) {
        vd xr[7],xi[7];
        for (int u=0;u<7;u++) {
            int k=j+u*stride;
            xr[u]=LD(t.re+8*k); xi[u]=LD(t.im+8*k);
        }
        fixed7(xr,xi,-1.0);
        for (int u=0;u<7;u++) {
            int k=j+u*stride;
            if (j && u) {
                CMUL(xr[u],xi[u],xr[u],xi[u],BC(h->twr[j*u]),BC(h->twi[j*u]));
            }
            ST(t.re+8*k,xr[u]); ST(t.im+8*k,xi[u]);
        }
    }
}

// f = u + r0*rev(j), so -f belongs to (-u mod r0). Every nonzero
// pair is visited once from its lower branch. Zero pairs internally.
static void b_branches(trial *a,double *x,int stage)
{
    yd_ctx_t *h=a->half;
    yd_vec_t t=a->t;
    if (a->direct & ROOTS) h=&a->inner;
    int m=h->m,rad4=a->direct & RAD4;
    // A packed handoff leaves the weighted spectrum in t, so only the
    // forward loses its fusion; the inverse sink is independent of it.
    int fuse1=fuse1_ok(a),fwd1=fuse1 && !a->ready;
    a->phase_row=stage;
    double stamp=tick(a);
    if (a->ready) packed_outer(a,t);
    else if (!fwd1) forward_part(a,0,x,t,1);
    a->ready=0;
    if (fuse1) {
        int q4=h->N>>2;
        if (fwd1) packed_dif4(a,h,t,x,0);
        else dif4(h,t.re,t.im,h->N,0,h->N,NULL,NULL);
        mark(a,INPUT7,&stamp);
        for (int g=0;g<3;g++) {
            quarter_fft(a,h,t,g,0);
            mark(a,FWD_ROW,&stamp);
            int lo=quarter_group[g][0]*q4;
            yd_vec_t bo=stage?a->f:(a->bmul?*a->bmul:t);
            if (!stage && !a->bmul && (a->direct & B_SQUARE))
                product_range(a,t,t,t,t,lo,lo+q4,1);
            else product_range(a,t,t,bo,bo,lo,lo+q4,0);
            mark(a,POINTWISE,&stamp);
            quarter_fft(a,h,t,g,1);
            mark(a,INV_ROW,&stamp);
        }
        packed_sink(a,h,t,x,0,stage);
        mark(a,OUTPUT7,&stamp);
        return;
    }
    mark(a,INPUT7,&stamp);
    for (int u=0;u<=h->r0/2;u++) {
        int v=u?h->r0-u:0,p=u*m,q=v*m;
        yd_vec_t tp=branch_view(t,u,outer_pad(a)),tq=branch_view(t,v,outer_pad(a));
        int radix=terminal_radix(a);
        forward_branch(a,h,tp,p);
        if (u) forward_branch(a,h,tq,q);
        stamp=tick(a);
        yd_vec_t bp=stage?a->f:tp,bq=stage?a->f:tq;
        if (!stage && a->bmul) {
            bp=branch_view(*a->bmul,u,outer_pad(a));
            bq=branch_view(*a->bmul,v,outer_pad(a));
        }
        if (!stage && !a->bmul && (a->direct & B_SQUARE))
            product_range(a,tp,tq,tp,tq,p,p+m,1);
        else product_range(a,tp,tq,bp,bq,p,p+m,0);
        mark(a,POINTWISE,&stamp);
        if (u) inverse_branch(a,h,tq,q,rad4,radix);
        inverse_branch(a,h,tp,p,rad4,radix);
    }
    if (h->r0==1) inverse(a,0,t,x,stage); else direct_inverse(a,0,t,x,stage,1);
}

// For X=64H+L compute X^2=4096 H^2+L(128H+L). Each term
// is rounded independently. Split before weighting to avoid subtracting
// nearly equal, already rounded spectra.
static void guarded_square(trial *a,double *x)
{
    yd_ctx_t *h=&a->inner,*c=a->m.c;
    yd_vec_t hi=a->t,lo=a->low_fft;
    for (int k=0;k<h->m*7;k++) {
        vd r=LD(x+16*k),i=LD(x+16*k+8);
        vd hr=RND(MUL(r,BC(1./64))),si=RND(MUL(i,BC(1./64)));
        vd wr=WRE(c,2*k),wi=WRE(c,2*k+1);
        ST(hi.re+8*k,MUL(hr,wr)); ST(hi.im+8*k,MUL(si,wi));
        ST(lo.re+8*k,MUL(FNMA(hr,BC(64),r),wr));
        ST(lo.im+8*k,MUL(FNMA(si,BC(64),i),wi));
    }
    packed_outer(a,hi); packed_outer(a,lo);
    int m=h->m;
    for (int u=0;u<4;u++) {
        int p=u*m,q=(7-u)*m;
        forward_branch(a,h,hi,p);
        forward_branch(a,h,lo,p);
        if (u) {
            forward_branch(a,h,hi,q);
            forward_branch(a,h,lo,q);
        }
        product_range(a,lo,lo,hi,hi,p,p+m,2);
        product_range(a,hi,hi,hi,hi,p,p+m,1);
        if (u) {
            inverse_branch(a,h,hi,q,1,8);
            inverse_branch(a,h,lo,q,1,8);
        }
        inverse_branch(a,h,hi,p,1,8);
        inverse_branch(a,h,lo,p,1,8);
    }
    direct_inverse(a,0,hi,x,0,1);
    direct_inverse(a,0,lo,x,2,1);
}

// The same auxiliary spectrum can be reused after B. Round the high
// C square separately, and accumulate its cross term with Q times F.
static void guarded_c(trial *a,double *d,double *q,int packed,double *dead_b)
{
    yd_ctx_t *h=&a->inner,*c=a->m.c;
    int H=a->half->N;
    yd_vec_t hi=a->low_fft,lo={dead_b,dead_b+8*H},t=a->t,b=a->scaled_h;
    for (int k=0;k<H;k++) {
        vd x=LD(d+8*k),y=LD(d+8*(k+H));
        vd r=RND(MUL(x,BC(1./64))),i=RND(MUL(y,BC(1./64)));
        pack_pair(c,a->half,hi,1,k,r,i);
        pack_pair(c,a->half,lo,1,k,FNMA(r,BC(64),x),FNMA(i,BC(64),y));
    }
    packed_outer(a,hi); packed_outer(a,lo);
    if (packed) packed_outer(a,t);
    else forward_part(a,1,q,t,1);
    for (int start=0;start<H;start+=h->m) {
        forward_branch(a,h,hi,start);
        forward_branch(a,h,lo,start);
        forward_branch(a,h,t,start);
        for (int k=start*8;k<(start+h->m)*8;k+=8) {
            vd hr=LD(hi.re+k),hh=LD(hi.im+k),lr=LD(lo.re+k),li=LD(lo.im+k);
            vd r,i,u,v,s,z;
            CMUL(r,i,LD(t.re+k),LD(t.im+k),LD(b.re+k),LD(b.im+k));
            CMUL(u,v,lr,li,FMA(BC(128),hr,lr),FMA(BC(128),hh,li));
            CMUL(s,z,hr,hh,hr,hh);
            ST(hi.re+k,s); ST(hi.im+k,z);
            ST(t.re+k,ADD(r,u)); ST(t.im+k,ADD(i,v));
        }
        inverse_branch(a,h,hi,start,1,8);
        inverse_branch(a,h,t,start,1,8);
    }
    direct_inverse(a,1,hi,d,3,1);
    direct_inverse(a,1,t,d,-1,1);
}

// At 8M one branch occupies 512 KiB. Finish both spectra, the
// pointwise expression and its inverse before advancing to the next.
static void c_branches(trial *a,double *d,double *q,int packed,double *dead_b)
{
    yd_ctx_t *h=a->half;
    yd_vec_t t=a->t,u=a->u,b=a->scaled_h;
    // B is dead after E1. Its two contiguous halves can hold the C spectrum.
    if (a->direct & REUSE) u=(yd_vec_t){dead_b,dead_b+8*h->N};
    int fuse1=fuse1_ok(a);
    a->phase_row=2;
    double stamp=tick(a);
    if (!fuse1) forward_part(a,1,d,u,1);
    if (packed) packed_outer(a,t);
    else if (!fuse1) forward_part(a,1,q,t,1);
    int total=h->N;
    if (a->direct & ROOTS) h=&a->inner;
    if (fuse1) {
        int q4=h->N>>2;
        yd_vec_t up=u,tp=t;
        packed_dif4(a,h,up,d,1);
        if (packed) dif4(h,tp.re,tp.im,h->N,0,h->N,NULL,NULL);
        else packed_dif4(a,h,tp,q,1);
        mark(a,INPUT7,&stamp);
        for (int g=0;g<3;g++) {
            quarter_fft(a,h,up,g,0);
            quarter_fft(a,h,tp,g,0);
            mark(a,FWD_ROW,&stamp);
            // Elementwise in C: no conjugate partner is needed here, so any
            // index range is valid. Grouping only follows the B schedule.
            for (int e=0;e<2;e++) {
                int s=quarter_group[g][e];
                if (e && s==quarter_group[g][0]) break;
                yd_vec_t yp=a->cmul?*a->cmul:up;
                for (int k=s*q4*8;k<(s+1)*q4*8;k+=8) {
                    vd r,i,p,v;
                    CMUL(r,i,LD(tp.re+k),LD(tp.im+k),LD(b.re+k),LD(b.im+k));
                    CMUL(p,v,LD(up.re+k),LD(up.im+k),LD(yp.re+k),LD(yp.im+k));
                    ST(tp.re+k,ADD(r,p)); ST(tp.im+k,ADD(i,v));
                }
            }
            mark(a,POINTWISE,&stamp);
            quarter_fft(a,h,tp,g,1);
            mark(a,INV_ROW,&stamp);
        }
        packed_sink(a,h,tp,d,1,3);
        mark(a,OUTPUT7,&stamp);
        return;
    }
    mark(a,INPUT7,&stamp);
    for (int start=0;start<total;start+=h->m) {
        int branch=start>>h->logm;
        yd_vec_t tp=branch_view(t,branch,outer_pad(a)),up=branch_view(u,branch,outer_pad(a));
        if (a->direct & PAIR_C) paired_forward(h,t,u,start);
        else {
            forward_branch(a,h,up,start);
            forward_branch(a,h,tp,start);
        }
        stamp=tick(a);
        yd_vec_t yp=a->cmul?branch_view(*a->cmul,branch,outer_pad(a)):up;
        for (int k=start*8;k<(start+h->m)*8;k+=8) {
            vd r,i,p,v;
            CMUL(r,i,LD(tp.re+k),LD(tp.im+k),LD(b.re+k),LD(b.im+k));
            CMUL(p,v,LD(up.re+k),LD(up.im+k),LD(yp.re+k),LD(yp.im+k));
            ST(tp.re+k,ADD(r,p)); ST(tp.im+k,ADD(i,v));
        }
        mark(a,POINTWISE,&stamp);
        inverse_branch(a,h,tp,start,a->direct & RAD4,terminal_radix(a));
    }
    if (h->r0==1) inverse(a,1,t,d,3); else direct_inverse(a,1,t,d,3,1);
}

enum { B_SQ, B_F1, EXT1, C_SQ, C_MUL, SCALE, CHECK, EXT2 };
#define STAGE(k) do { if (a->profiling) { double end=now(); \
    a->profile[a->profile_index][k]+=end-last; last=end; } } while(0)

// Forward-transform one plane of an operand, with the same schedule the
// corresponding branch loop uses, so the pointwise stage can read it
// position for position.
static void pretransform(trial *a,int plus,double *src,yd_vec_t out)
{
    yd_ctx_t *h=a->half;
    // init_roots sets inner.N to the branch length m, not the half length
    // r0 m, so the number of branches has to come from half before the
    // switch -- as c_branches takes it. Reading it from the inner view
    // transforms branch 0 only and leaves the rest as raw forward_part
    // output, which the B loop below never notices because it indexes by
    // r0 instead.
    int total=h->N;
    if (a->direct & ROOTS) h=&a->inner;
    int pad=outer_pad(a);
    if (fuse1_ok(a)) {
        int q4=h->N>>2;
        packed_dif4(a,h,out,src,plus);
        for (int s=0;s<4;s++) one_branch(h,out.re,out.im,0,s*q4,q4,0,terminal_radix(a));
        return;
    }
    forward_part(a,plus,src,out,1);
    if (plus) {
        for (int start=0;start<total;start+=h->m)
            forward_branch(a,h,branch_view(out,start>>h->logm,pad),start);
    } else {
        for (int u=0;u<=h->r0/2;u++) {
            int v=u?h->r0-u:0;
            forward_branch(a,h,branch_view(out,u,pad),u*h->m);
            if (u) forward_branch(a,h,branch_view(out,v,pad),v*h->m);
        }
    }
}

static int square(trial *a,ydm_num_t *x,int fuse);

// z = x * y * MB^-1, the same Montgomery step square() performs, with the
// pointwise squares replaced by products against y. Costs one square plus
// the two pretransforms of y. The packed handoff is stood down for the call:
// it carries x's B spectrum between consecutive squares and a multiply is
// not part of that chain.
static int mulmod(trial *a,ydm_num_t *x,const ydm_num_t *y,yd_vec_t yb,yd_vec_t yc,int fuse)
{
    int keep=a->keep;
    a->keep=0; a->ready=0;
    pretransform(a,0,y->v.re,yb);
    pretransform(a,1,y->v.im,yc);
    a->bmul=&yb; a->cmul=&yc; a->mulr=y->r;
    int bad=square(a,x,fuse);
    a->bmul=a->cmul=NULL;
    a->keep=keep; a->ready=0;
    return bad;
}

static int square(trial *a,ydm_num_t *x,int fuse)
{
    ydm_ctx_t *m=&a->m;
    yd_ctx_t *c=m->c;
    double *b=x->v.re,*d=x->v.im,*q=m->Q.im;
    double last=a->profiling?now():0;
    yd_cut=(a->direct & BLOCKED)?yd_cut_size:0;
    // Streaming the digits only pays once they cannot stay in cache. At 1M
    // the array is 459 KiB and bypassing cache costs 12-15%; at 32M it is
    // 14.7-16.8 MiB against a 12 MiB L3 and bypassing it saves 5-9%. Gate on
    // the array alone exceeding half of L3, which puts the crossover between
    // 16M and 32M, where measurement shows it.
    yd_nt=(a->direct & NTSTORE) && (size_t)a->m.c->N*64>=yd_nt_min;
    yd_pwmode=(a->direct & PWV)?1:((a->direct & PWM)?2:0);
    yd_sinkblk=!!(a->direct & SINKB);
    if (yd_pwmode) build_pw_tables(a->m.c);
    // Branch length is the unit of the schedule, and past 16384 points
    // (2 MiB) a branch no longer stays in L2. r0 == 1 has no branches: the
    // quarter schedule and yd_cut block it instead.
    if ((a->direct & B_BRANCHES) && ((a->half->r0>1 && a->half->m<=YD_BRANCH_MAX) || a->half->r0==1)) {
        if (a->direct & SPLIT_B) guarded_square(a,b);
        else b_branches(a,b,0);
        STAGE(B_SQ);
        b_branches(a,b,1);
    } else {
        if (a->ready) {
            packed_outer(a,a->t);
            branch_fft(a->half,a->t,0,0);
        }
        else forward(a,0,b,a->t);
        a->ready=0;
        cyclic(a,a->t,a->t); inverse(a,0,a->t,b,0);
        STAGE(B_SQ);
        forward(a,0,b,a->t); cyclic(a,a->t,a->f); inverse(a,0,a->t,b,1);
    }
    STAGE(B_F1);
    uint64_t ur=x->r*(a->bmul?a->mulr:x->r)*m->MBinv_r+m->kN_r;
    for (int i=0;i<8;i++) ur+=yd_low52(c,b,i)*m->BrN[i];
    int packed=a->packing && packed_ext(a->compact,c,a->half,a->t,(a->direct & REUSE)?NULL:q,b,1,1,outer_pad(a));
    if (a->factored) {
        if (!packed) {
            a->fallbacks+=a->packing;
            if (!q) q=m->Q.im=dalloc(8*c->N);
            compact_ext(a->compact,c,q,b,1,c->dim);
        }
    }
    else if (a->opt & STREAM_EXT) stream_ext(c,q,b,m->e1lo,m->e1hi,m->MBk.im,1,c->dim);
    else ext(m,q,b,m->e1lo,m->e1hi,m->MBk.im,1,c->dim);
    STAGE(EXT1);
    if (fuse>=2) {
        // C stores X/MB. Fuse the square and Q*N/MB^2 before one inverse.
        if ((a->direct & C_BRANCHES) && ((a->half->r0>1 && a->half->m<=YD_BRANCH_MAX) || a->half->r0==1)) {
            if (a->direct & SPLIT_C) guarded_c(a,d,q,packed,b);
            else c_branches(a,d,q,packed,b);
        } else {
            forward(a,1,d,a->u); negprod(a,a->u,a->u,0);
            STAGE(C_SQ);
            if (packed) local_fft(a->half,a->t,0);
            else forward(a,1,q,a->t);
            negprod(a,a->t,a->scaled_h,1);
            inverse(a,1,a->t,d,3);
        }
        // Compare an explicit scale-and-carry with coefficients containing
        // the scale. Both use the same Montgomery and FFT moduli.
        if (a->inject) d[0]+=1;
        STAGE(C_MUL);
        if (fuse==2) {
            vd scale=_mm512_loadu_pd(a->scale);
            for (int k=0;k<8*c->N;k+=8) ST(q+k,MUL(LD(d+k),scale));
            yd_carry(c,q,c->dim);
            d=q;
        }
        STAGE(SCALE);
    } else {
        forward(a,1,d,a->t); negprod(a,a->t,a->t,0); inverse(a,1,a->t,d,2);
        forward(a,1,d,a->u); negprod(a,a->u,a->g,0);
        if (!fuse) inverse(a,1,a->u,d,3);
        forward(a,1,q,a->t); negprod(a,a->t,a->h,fuse);
        inverse(a,1,a->t,fuse?d:q,3);
        if (!fuse) {
            for (int k=0;k<8*c->N;k+=8) ST(d+k,ADD(LD(d+k),LD(q+k)));
            yd_carry(c,d,c->dim);
        }
    }
    uint64_t sr=0;
    double estimate=0;
    for (int i=0;i<8;i++) {
        int64_t mult=fuse==3?(int64_t)a->scale[i]:1;
        sr+=yd_low52(c,d,i)*m->Cr[i]*(uint64_t)mult;
        if (a->fold && !(a->opt & STREAM_EXT)) {
            // S/Codd = kc * sum_j mult_j * d_j / c_j.
            double top=0;
            for (int k=c->N-3;k<c->N;k++)
                top+=ldexp(d[8*k+i],c->e[k]-c->w);
            estimate+=mult*top;
        }
    }
    if (a->fold && (a->opt & STREAM_EXT)) {
        const double *p=d+8*(c->N-3);
        vd top=MUL(LD(p),BC(a->top_weight[0]));
        top=FMA(LD(p+8),BC(a->top_weight[1]),top);
        top=FMA(LD(p+16),BC(a->top_weight[2]),top);
        if (fuse==3) top=MUL(top,_mm512_loadu_pd(a->scale));
        estimate=_mm512_reduce_add_pd(top);
    }
    int64_t alpha=((sr-a->L*ur)*m->MCinv_r)&MASK52;
    if (alpha>=(1LL<<51)) alpha-=1LL<<52;
    if (a->fold) {
        if (llabs(alpha)>=(1LL<<31) || !(fabs(estimate*a->kc-alpha)<0.25)) return 1;
    } else if (alpha < -6 || alpha > 6) return 1;
    STAGE(CHECK);
    if (a->factored) {
        if (a->packing && a->keep && !(a->direct & SPLIT_B)) {
            a->ready=packed_ext(a->compact+1,c,a->half,a->t,b,d,(double)alpha,0,outer_pad(a));
            a->fallbacks+=!a->ready;
        }
        if (!a->ready) compact_ext(a->compact+1,c,b,d,(double)alpha,c->dre);
    }
    else if (a->opt & STREAM_EXT)
        stream_ext(c,b,d,fuse==3?a->flo:m->e2lo,fuse==3?a->fhi:m->e2hi,
                   m->nMC.re,(double)alpha,c->dre);
    else ext(m,b,d,fuse==3?a->flo:m->e2lo,fuse==3?a->fhi:m->e2hi,m->nMC.re,(double)alpha,c->dre);
    STAGE(EXT2);
    x->r=ur&MASK52;
    return 0;
}

static void put(yd_ctx_t *c,double *dst,int lane,mpz_t val,mpz_t mod)
{
    mpz_t t;
    mpz_init(t); mpz_mod(t,val,mod);
    for (int j=0;j<c->N;j++) {
        int pos=c->e[j],shift=pos%64, width=c->e[j+1]-pos;
        uint64_t v=mpz_getlimbn(t,pos/64)>>shift;
        if (shift+width>64) v|=mpz_getlimbn(t,pos/64+1)<<(64-shift);
        dst[8*j+lane]=(double)(v&((1ULL<<width)-1));
    }
    if (mpz_tstbit(t,c->w)) dst[lane]+=c->dim[lane];
    mpz_clear(t);
}

// Reassemble balanced digits with one signed carry and one bulk import.
static void get(yd_ctx_t *c,double *src,int lane,mpz_t out)
{
    int n=(c->w+63)/64;
    uint64_t *words=calloc(n,sizeof(uint64_t));
    long carry=0;
    for (int j=0;j<c->N;j++) {
        int pos=c->e[j],shift=pos%64,width=c->e[j+1]-pos;
        long v=(long)src[8*j+lane]+carry;
        uint64_t bits=(uint64_t)v&((1ULL<<width)-1);
        carry=(v-(long)bits)/(1L<<width);
        words[pos/64]|=bits<<shift;
        if (shift+width>64) words[pos/64+1]|=bits>>(64-shift);
    }
    mpz_import(out,n,-1,8,0,0,words);
    mpz_t t; mpz_init_set_si(t,carry);
    mpz_mul_2exp(t,t,c->w); mpz_add(out,out,t); mpz_clear(t); free(words);
}

static uint64_t low(mpz_t t) { return mpz_getlimbn(t,0)&MASK52; }

static uint64_t power2(uint64_t v) { return v & -v; }

static int init_transforms(trial *a,int w,int T,uint32_t *d)
{
    ydm_ctx_t *m=&a->m;
    yd_ctx_t *c=m->c=yd_init_n(w,T,d);
    a->half=yd_init_n(w/2,T/2,d);
    if (!c || !a->half) return 1;
    for (int i=0;i<3;i++) a->top_weight[i]=ldexp(1.,c->e[T-3+i]-w);
    a->freq=malloc(sizeof(int)*T/2);
    for (int k=0;k<T/2;k++) {
        yd_ctx_t *h=a->half;
        a->freq[k]=k/h->m+h->r0*rev(k%h->m,h->logm);
        long double th=acosl(-1.L)*k/T;
        a->half->ws[k]=cosl(th); a->half->iws[k]=sinl(th);
    }
    a->t=yd_alloc(a->half); a->u=yd_alloc(a->half);
    a->f=yd_alloc(a->half);
    return 0;
}

// Keep only roots consumed by the inner stages, and store cyclic
// product roots in traversal order for the four lower branches.
static void init_roots(trial *a)
{
    yd_ctx_t *h=a->half;
    int m=h->m;
    a->inner=*h;
    a->inner.N=m;
    a->inner.twr=dalloc(2*m+8);
    a->inner.twi=a->inner.twr+m+8;
    for (int j=0;j<m;j++) {
        a->inner.twr[j]=h->twr[h->r0*j];
        a->inner.twi[j]=h->twi[h->r0*j];
    }
    int entries=(h->r0/2+1)*m;
    a->ordered=dalloc(2*entries);
    for (int p=0;p<entries;p++) {
        a->ordered[2*p]=h->twr[a->freq[p]];
        a->ordered[2*p+1]=h->twi[a->freq[p]];
    }
}

// Only t and u are mutable FFT scratch. Pretransformed constants
// and raw digit storage stay dense. Allocate once outside timing.
static void init_skew(trial *a)
{
    int size=8*(a->half->N+7*PAD_LINES); // include a final guard
    yd_vfree(a->t); yd_vfree(a->u);
    a->t=(yd_vec_t){dalloc(size),dalloc(size)};
    a->u=(yd_vec_t){dalloc(size),dalloc(size)};
}

static int setup(trial *a,int w,int T,uint32_t *d,mpz_t n,mpz_t start,ydm_num_t *x)
{
    if (init_transforms(a,w,T,d)) { if (a->diag) fprintf(stderr,"setup: init_transforms(w=%d,T=%d) failed\n",w,T); return 1; }
    ydm_ctx_t *m=&a->m;
    yd_ctx_t *c=m->c;
    if (!a->fold) { a->g=yd_alloc(a->half); a->h=yd_alloc(a->half); }
    *x=ydm_alloc(m);
    m->Q.im=dalloc(8*T); m->MBk.im=dalloc(8*T); m->nMC.re=dalloc(8*T);
    if (!(a->opt & STREAM_EXT)) { m->S0=dalloc(8*T); m->S1=dalloc(8*T); }
    m->e1lo=dalloc(64); m->e1hi=dalloc(64); m->e2lo=dalloc(64); m->e2hi=dalloc(64);
    a->kb=a->kc=1;
    if (a->fold) {
        // Each DWT works modulo the full, possibly even channel. Only
        // its odd part participates in CRT. kb and kc undo the lifts.
        a->flo=dalloc(64); a->fhi=dalloc(64);
        for (int i=0;i<8;i++) {
            a->kb*=power2(d[2*i]);
            a->kc*=power2(d[2*i+1]);
        }
    }
    if (a->kb>256 || a->kc>256) {
        if (a->diag) fprintf(stderr,"setup: kb=%llu kc=%llu too large\n",
            (unsigned long long)a->kb,(unsigned long long)a->kc);
        return 1;
    }
    mpz_t p,t,u,v,z,radix,odd_part;
    mpz_inits(p,t,u,v,z,radix,odd_part,NULL);
    mpz_setbit(p,w); mpz_setbit(radix,52);
    mpz_init_set_ui(a->mb,1); mpz_init_set_ui(a->mc,1);
    for (int i=0;i<8;i++) {
        c->dim[i]=-c->dim[i];
        mpz_inits(a->b[i],a->c[i],a->bi[i],a->inv[i],a->ci[i],NULL);
        mpz_sub_ui(a->b[i],p,d[2*i]); mpz_add_ui(a->c[i],p,d[2*i+1]);
        if (a->fold) mpz_divexact_ui(a->b[i],a->b[i],power2(d[2*i]));
        mpz_mul(a->mb,a->mb,a->b[i]); mpz_mul(a->mc,a->mc,a->c[i]);
        for (int j=0;j<8;j++) {
            uint64_t b=1,h=1;
            for (int k=0;k<8;k++) {
                if (k!=i) b*=d[2*k]+d[2*j+1];
                if (k!=j) h*=d[2*i]+d[2*k+1];
            }
            split_const(b,-1,m->e1lo+8*i+j,m->e1hi+8*i+j);
            if (h%a->L) {
                if (a->diag) fprintf(stderr,"setup: L does not divide %llu\n",
                    (unsigned long long)h);
                return 1;
            }
            split_const(h/a->L,1,m->e2lo+8*j+i,m->e2hi+8*j+i);
        }
    }
    // A synthetic fixture may be nudged to the next admissible odd value;
    // a modulus the caller actually wants (a Mersenne number, say) may not,
    // so for that the base has to be the thing that changes. For N = 2^p - 1
    // with p prime the small-prime test is free: every factor of 2^p - 1 is
    // 1 mod 2p, hence above 23.
    int ok=0;
    for (int tries=0;tries<(a->fixed_n?1:256);tries++,mpz_add_ui(n,n,2)) {
        if (mpz_gcd_ui(NULL,n,3*5*7*11*13*17*19*23)!=1) continue;
        mpz_gcd(t,n,a->mb); if (mpz_cmp_ui(t,1)) continue;
        mpz_gcd(t,n,a->mc); if (mpz_cmp_ui(t,1)) continue;
        ok=1; break;
    }
    if (!ok) {
        if (a->diag) {
            mpz_gcd(t,n,a->mb); int gb=mpz_cmp_ui(t,1)!=0;
            mpz_gcd(t,n,a->mc); int gc=mpz_cmp_ui(t,1)!=0;
            fprintf(stderr,"setup: shares a factor with %s%s%s\n",
                gb?"MB ":"",gc?"MC ":"",
                mpz_gcd_ui(NULL,n,3UL*5*7*11*13*17*19*23)!=1?"a small prime":"");
        }
        return 1;
    }
    mpz_invert(t,a->mb,radix); m->MBinv_r=low(t);
    mpz_divexact_ui(u,a->mc,a->kc);
    mpz_invert(t,u,radix); m->MCinv_r=low(t);
    m->kN_r=(5*a->kb*low(n))&MASK52;
    mpz_mul(z,start,a->mb); mpz_mod(z,z,n); x->r=low(z);
    yd_vec_t k12={dalloc(8*T),a->fold?NULL:dalloc(8*T)};
    if (a->scaled) { a->scaled_h=yd_alloc(a->half); m->Q.re=dalloc(8*T); }
    for (int i=0;i<8;i++) {
        mpz_divexact(a->bi[i],a->mb,a->b[i]);
        mpz_divexact(v,a->mc,a->c[i]);
        if (!mpz_invert(a->inv[i],a->bi[i],a->b[i])) { if (a->diag) fprintf(stderr,"setup: B cofactor %d not invertible\n",i); return 1; }
        if (!a->fold && !mpz_invert(a->ci[i],v,a->c[i])) return 1;
        if (a->fold) {
            mpz_divexact_ui(t,a->c[i],power2(d[2*i+1]));
            mpz_gcd(u,t,v);
            if (mpz_cmp_ui(u,1)) { if (a->diag) fprintf(stderr,"setup: C odd parts share a factor at %d\n",i); return 1; }
        }
        uint64_t lift=a->kb/(a->fold?power2(d[2*i]):1);
        m->BrN[i]=lift*low(a->bi[i])*low(n)*m->MBinv_r&MASK52; m->Cr[i]=low(v);
        mpz_invert(t,n,a->b[i]); mpz_mul(t,t,a->inv[i]); mpz_neg(t,t);
        if (a->fold) {
            mpz_set_ui(u,lift); mpz_invert(u,u,a->b[i]); mpz_mul(t,t,u);
        }
        put(c,k12.re,i,t,a->b[i]);
        if (!mpz_invert(u,a->mb,a->c[i])) { if (a->diag) fprintf(stderr,"setup: MB not invertible mod c[%d]\n",i); return 1; }
        if (a->scaled) {
            // MB(-cj)/Cj(-cj), signed. Both products are small on these fixtures.
            int64_t num=1,den=1;
            for (int k=0;k<8;k++) {
                num*=(int64_t)d[2*k]+d[2*i+1];
                if (i!=k) den*=(int64_t)d[2*k+1]-d[2*i+1];
            }
            num*=a->L; den*=a->kb;
            if (!den || num%den || llabs(num/den)>=(1LL<<30)) { if (a->diag) fprintf(stderr,"setup: scale %d not integral\n",i); return 1; }
            a->scale[i]=(double)(num/den);
            mpz_mul_si(t,v,num/den);
            mpz_submul_ui(t,a->mb,a->L);
            mpz_divexact_ui(odd_part,a->c[i],a->fold?power2(d[2*i+1]):1);
            if (!mpz_divisible_p(t,odd_part)) return 1;
            if (a->fold) for (int j=0;j<8;j++) {
                uint64_t coeff=1;
                for (int k=0;k<8;k++) if (k!=i) coeff*=d[2*j]+d[2*k+1];
                unsigned __int128 mag=(unsigned __int128)(coeff/a->L)*llabs(num/den);
                if (mag>>60) return 1;
                split_const(mag,(num/den)<0?-1:1,a->flo+8*i+j,a->fhi+8*i+j);
            }
            mpz_mod(t,n,a->c[i]); mpz_mul(t,t,u); mpz_mul(t,t,u);
            put(c,m->Q.re,i,t,a->c[i]);
        }
        if (!a->fold) {
            mpz_mod(v,v,a->c[i]); mpz_mul(t,u,v); put(c,k12.im,i,t,a->c[i]);
            mpz_mod(t,n,a->c[i]); mpz_mul(t,t,u); mpz_mul(t,t,a->ci[i]);
            put(c,m->Q.im,i,t,a->c[i]);
        } else {
            mpz_mod(t,z,a->c[i]); mpz_mul(t,t,u); put(c,x->v.im,i,t,a->c[i]);
        }
        mpz_mul_ui(t,a->mb,5*a->kb); put(c,m->MBk.im,i,t,a->c[i]);
        mpz_divexact_ui(t,a->mc,a->kc); mpz_neg(t,t);
        if (a->fold) {
            mpz_set_ui(u,a->L); if (!mpz_invert(u,u,a->b[i])) return 1;
            mpz_mod(t,t,a->b[i]); mpz_mul(t,t,u);
        }
        put(c,m->nMC.re,i,t,a->b[i]);
        put(c,x->v.re,i,z,a->b[i]);
        if (!a->fold) {
            mpz_mod(t,z,a->c[i]); mpz_mul(t,t,a->ci[i]); put(c,x->v.im,i,t,a->c[i]);
        }
    }
    yd_carry(c,x->v.re,c->dre); yd_carry(c,x->v.im,c->dim);
    yd_carry(c,k12.re,c->dre); if (!a->fold) yd_carry(c,k12.im,c->dim);
    if (!a->fold) yd_carry(c,m->Q.im,c->dim);
    yd_carry(c,m->MBk.im,c->dim); yd_carry(c,m->nMC.re,c->dre);
    forward(a,0,k12.re,a->f);
    if (!a->fold) { forward(a,1,k12.im,a->g); forward(a,1,m->Q.im,a->h); }
    if (a->scaled) {
        yd_carry(c,m->Q.re,c->dim);
        forward(a,1,m->Q.re,a->scaled_h);
        _mm_free(m->Q.re); m->Q.re=NULL;
    }
    yd_vfree(k12); mpz_clears(p,t,u,v,z,radix,odd_part,NULL);
    return 0;
}

// The Montgomery value X mod MB, reconstructed from the B channels. The
// engine leaves results only partially reduced, so two correct computations
// of the same residue need not agree digit for digit; anything comparing
// results of *different* operation sequences has to come through here.
static void recover(trial *a,const ydm_num_t *x,mpz_t z)
{
    mpz_t t; mpz_init(t); mpz_set_ui(z,0);
    for (int i=0;i<8;i++) {
        get(a->m.c,x->v.re,i,t);
        mpz_mul(t,t,a->inv[i]); mpz_mod(t,t,a->b[i]); mpz_addmul(z,t,a->bi[i]);
    }
    mpz_mod(z,z,a->mb);
    mpz_clear(t);
}

static int verify(trial *a,ydm_num_t *x,mpz_t n,mpz_t ref,int scaled)
{
    mpz_t z,t,v; mpz_inits(z,t,v,NULL);
    for (int i=0;i<8;i++) {
        get(a->m.c,x->v.re,i,t);
        mpz_mul(t,t,a->inv[i]); mpz_mod(t,t,a->b[i]); mpz_addmul(z,t,a->bi[i]);
    }
    mpz_mod(z,z,a->mb);
    int bad=low(z)!=x->r;
    for (int i=0;i<8;i++) {
        get(a->m.c,x->v.im,i,t);
        mpz_mod(v,z,a->c[i]);
        if (scaled) mpz_mul(t,t,a->mb);
        else mpz_mul(v,v,a->ci[i]);
        bad |= !mpz_congruent_p(t,v,a->c[i]);
    }
    mpz_mul(t,ref,a->mb);
    bad |= !mpz_congruent_p(z,t,n);
    mpz_clears(z,t,v,NULL);
    return bad;
}
static void discard_tables(trial *a)
{
    yd_ctx_t *c=a->m.c,*h=a->half;
    // Only digit weights are used on c. Only FFT data and the twist are
    // used on h. The inner view borrows h's roots or owns compact roots.
#define DROP(x) do { _mm_free(x); (x)=NULL; } while (0)
    DROP(c->twr); DROP(c->twi); free(c->part); c->part=NULL;
    DROP(h->pw); DROP(h->ipw); free(h->e); h->e=NULL;
    DROP(h->dhr); DROP(h->dhi); DROP(h->dlr); DROP(h->dli);
    DROP(h->idhr); DROP(h->idhi); DROP(h->idlr); DROP(h->idli);
    DROP(a->m.MBk.im); DROP(a->m.nMC.re);
    free(a->freq); a->freq=NULL;
#undef DROP
}

static void release_scratch(trial *a)
{
    yd_vfree(a->u); a->u=(yd_vec_t){0};
    _mm_free(a->m.Q.im); a->m.Q.im=NULL;
}

static void release(trial *a)
{
    ydm_ctx_t *m=&a->m;
    yd_vfree(a->low_fft); yd_vfree(a->scaled_h); yd_vfree(a->t); yd_vfree(a->u); yd_vfree(a->f); yd_vfree(a->g); yd_vfree(a->h);
    yd_vfree(m->Q); yd_vfree(m->MBk); yd_vfree(m->nMC);
    _mm_free(a->inner.twr); _mm_free(a->ordered);
    free(a->freq); _mm_free(a->flo); _mm_free(a->fhi);
    _mm_free(m->S0); _mm_free(m->S1); _mm_free(m->e1lo); _mm_free(m->e1hi); _mm_free(m->e2lo); _mm_free(m->e2hi);
    yd_free(m->c); yd_free(a->half);
    for (int i=0;i<8;i++) mpz_clears(a->b[i],a->c[i],a->bi[i],a->inv[i],a->ci[i],NULL);
    mpz_clears(a->mb,a->mc,NULL);
}

// Base-3 Fermat PRP of a Mersenne number, in the form Prime95 uses:
// 2^p = N + 1, so 3^(2^p) = 3^(N-1) * 9 and N is a base-3 Fermat PRP exactly
// when p successive squarings of 3 end at 9. That is a pure squaring chain,
// which is what this engine is fast at.
//
// Gerbicz-Li on a pure squaring chain: with u_i = 3^(2^i) and
// d_k = prod_(j<k) u_(jL),
//     d_k^(2^L) * u_0 == d_k * u_(kL),
// since squaring the product 2^L times shifts every factor one block on.
// One multiply per block of L, and a check every M blocks costing L
// squarings and two multiplies: overhead about 1/L + 1/M. On a failure the
// chain rolls back to the last verified checkpoint.
static int prp_run(trial *a,mpz_t n,long p,int L,int M,ydm_num_t *u0,mpz_t ref,
                   int vflag,int *verdict_out)
{
    ydm_ctx_t *m=&a->m;
    ydm_num_t u=ydm_alloc(m),dd=ydm_alloc(m),dp=ydm_alloc(m);
    ydm_num_t y=ydm_alloc(m),cu=ydm_alloc(m),cd=ydm_alloc(m);
    yd_vec_t yb=yd_alloc(a->half),yc=yd_alloc(a->half);
    ydm_copy(m,&u,u0); ydm_copy(m,&dd,u0);
    ydm_copy(m,&cu,&u); ydm_copy(m,&cd,&dd);
    long nblk=p/L,blk=0,cblk=0,sqr=0,mul=0,checks=0,fails=0,alarms=0,retries=0;
    double t0=now(),peak=0;
    while (blk<nblk) {
        memset(a->peak,0,sizeof(a->peak));
        int bad=0;
        for (int i=0;i<L && !bad;i++) { bad=square(a,&u,3); sqr++; }
        ydm_copy(m,&dp,&dd);
        if (!bad) { bad=mulmod(a,&dd,&u,yb,yc,3); mul++; }
        for (int k=0;k<4;k++) if (a->peak[k]>peak) peak=a->peak[k];
        for (int k=0;k<4;k++) if (!(a->peak[k]<0.4)) bad=1;
        blk++;
        if (bad || blk%M==0 || blk==nblk) {
            int ok=0;
            if (!bad) {
                ydm_copy(m,&y,&dp);
                for (int i=0;i<L && !bad;i++) { bad=square(a,&y,3); sqr++; }
                if (!bad) { bad=mulmod(a,&y,u0,yb,yc,3); mul++; }
                // d_k = d_(k-1) * u_(kL) is already in dd; compare against
                // the shifted product. Both are Montgomery forms of the same
                // integer, so the digits match exactly when the chain is good.
                ydm_num_t r2=ydm_alloc(m);
                ydm_copy(m,&r2,&dp);
                if (!bad) { bad=mulmod(a,&r2,&u,yb,yc,3); mul++; }
                if (!bad) {
                    mpz_t z1,z2; mpz_inits(z1,z2,NULL);
                    recover(a,&y,z1); recover(a,&r2,z2);
                    ok=mpz_congruent_p(z1,z2,n)!=0;
                    mpz_clears(z1,z2,NULL);
                }
                ydm_nfree(r2);
                checks++;
            }
            if (ok) {
                ydm_copy(m,&cu,&u); ydm_copy(m,&cd,&dd); cblk=blk; retries=0;
                if (vflag>1) { printf("\rprp %ld/%ld blocks",blk,nblk); fflush(stdout); }
            }
            else {
                if (bad) alarms++; else fails++;
                ydm_copy(m,&u,&cu); ydm_copy(m,&dd,&cd); blk=cblk;
                if (++retries>3) { fprintf(stderr,"prp: stuck at block %ld\n",blk); break; }
            }
        }
    }
    int done=cblk==nblk,verdict=0;
    if (done) {
        // The blocks cover p - p%L squarings; finish the remainder.
        for (long i=0;i<p%L;i++) { if (square(a,&u,3)) done=0; sqr++; }
        if (done) { mpz_set_ui(ref,9); verdict=!verify(a,&u,n,ref,1); }
    }
    double el=now()-t0;
    if (verdict_out) *verdict_out=done?verdict:-1;
    if (vflag>1) printf("\r                              \r");
    if (vflag) printf("prp p=%ld L=%d M=%d %s  %.1f s (%.1f us/sq)  sq %ld mul %ld checks %ld"
           "  gerbicz-fail %ld  alarms %ld  overhead %.1f%%  peak %.6f\n",
        p,L,M,!done?"INCOMPLETE":(verdict?"PRP":"composite"),el,el*1e6/(sqr?sqr:1),
        sqr,mul,checks,fails,alarms,100.0*((double)(sqr+mul)/p-1.0),peak);
    fflush(stdout);
    yd_vfree(yb); yd_vfree(yc);
    ydm_nfree(u); ydm_nfree(dd); ydm_nfree(dp); ydm_nfree(y); ydm_nfree(cu); ydm_nfree(cd);
    return !done || !verdict;
}

#if !defined(SPLIT_BENCH) && !defined(YD_ENGINE_ONLY)
static int yd_mulchk;
static long yd_prp;
static int yd_prp_l=100,yd_prp_m=100;

static int cmp_time(const void *l,const void *r) {
    double x=*(const double *)l,y=*(const double *)r;
    return (x>y)-(x<y);
}

static int run(int bits,int w,int T,uint32_t *d,int scaled,int fold,int profile,int seed,int count,int opt,int compare,int direct,int packing)
{
    trial a={0}; a.opt=opt; a.scaled=scaled; a.fold=fold; a.L=fold?4:1;
    mpz_t n,start,ref,e;
    mpz_inits(n,start,ref,e,NULL);
    gmp_randstate_t rng; gmp_randinit_default(rng); gmp_randseed_ui(rng,bits+seed);
    if (yd_prp) {
        // Exactly 2^p - 1: the base has to fit the modulus, not the reverse.
        mpz_set_ui(n,0); mpz_setbit(n,yd_prp); mpz_sub_ui(n,n,1);
        mpz_set_ui(start,3);
        a.fixed_n=1; a.diag=1;
    } else {
        mpz_urandomb(n,rng,bits); mpz_setbit(n,bits-1); mpz_setbit(n,0);
        mpz_urandomm(start,rng,n);
    }
    ydm_num_t x[2];
    if (setup(&a,w,T,d,n,start,&x[0])) return 1;
    if (direct & ROOTS) init_roots(&a);
    if (direct & OUTER_TILE) init_skew(&a);
    if (direct & SPLIT_B) a.low_fft=yd_alloc(a.half);
    x[1]=ydm_alloc(&a.m); ydm_copy(&a.m,&x[1],&x[0]);
    if (scaled && !fold) {
        mpz_t tmp; mpz_init(tmp);
        for (int i=0;i<8;i++) {
            mpz_mod(tmp,start,n);
            // Start Montgomery value is reduced mod N before conversion.
            mpz_mul(tmp,tmp,a.mb); mpz_mod(tmp,tmp,n);
            mpz_invert(e,a.mb,a.c[i]); mpz_mod(tmp,tmp,a.c[i]); mpz_mul(tmp,tmp,e);
            put(a.m.c,x[1].v.im,i,tmp,a.c[i]);
        }
        mpz_set_ui(e,0); mpz_clear(tmp);
        yd_carry(a.m.c,x[1].v.im,a.m.c->dim);
    }
    if (fold) {
        // Corrupt a low C digit after the inverse. No roundoff alarm
        // can see this, so the independent alpha estimate must reject it.
        a.inject=1;
        if (!square(&a,&x[0],3)) { fprintf(stderr,"missed injected error\n"); return 1; }
        a.inject=0;
        ydm_copy(&a.m,&x[0],&x[1]);
        double bound=0;
        for (int i=0;i<8;i++) bound+=fabs(a.scale[i]);
        if (bound*a.kc>=0x1p31) { fprintf(stderr,"run: alpha bound %g too large\n",bound*a.kc); return 1; }
    }
    if (compare) {
        ydm_ctx_t *m=&a.m;
        if (!prepare_matrix(a.compact,m->c,m->e1lo,m->e1hi,m->MBk.im) ||
            !prepare_matrix(a.compact+1,m->c,a.flo,a.fhi,m->nMC.re)) {
            fprintf(stderr,"unsupported compact coefficients\n");
            return 1;
        }
        a.direct=direct;
        a.packing=packing;
        a.factored=a.inject=1;
        if (!square(&a,&x[0],3)) { fprintf(stderr,"missed compact error\n"); return 1; }
        a.inject=0;
        ydm_copy(&a.m,&x[0],&x[1]);
        printf("correction digits %d %d\n",a.compact[0].count,a.compact[1].count);
    }
    if (yd_mulchk) {
        // mulmod with y = x must reproduce square() bit for bit: that covers
        // the B operand, the C operand and the redundant 2^52 residue. Then
        // square followed by a multiply must give start^3, which is the only
        // part that exercises an operand different from x.
        a.direct=direct; a.packing=packing; a.factored=compare;
        ydm_num_t y=ydm_alloc(&a.m),z=ydm_alloc(&a.m);
        yd_vec_t yb=yd_alloc(a.half),yc=yd_alloc(a.half);
        ydm_copy(&a.m,&y,&x[1]);
        ydm_copy(&a.m,&x[0],&x[1]); ydm_copy(&a.m,&z,&x[1]);
        int bad=square(&a,&z,3);
        bad|=mulmod(&a,&x[0],&y,yb,yc,3);
        int n8=8*T;
        bad|=memcmp(z.v.re,x[0].v.re,n8*sizeof(double))!=0;
        bad|=memcmp(z.v.im,x[0].v.im,n8*sizeof(double))!=0;
        bad|=z.r!=x[0].r;
        printf("mulcheck square-vs-mul %s",bad?"MISMATCH":"identical");
        a.keep=0; a.ready=0;
        ydm_copy(&a.m,&x[0],&x[1]);
        int bad2=square(&a,&x[0],3);
        mpz_powm_ui(ref,start,2,n);
        int sqok=!verify(&a,&x[0],n,ref,1);
        bad2|=mulmod(&a,&x[0],&y,yb,yc,3);
        mpz_powm_ui(ref,start,3,n);
        bad2|=verify(&a,&x[0],n,ref,1);
        printf(" | square %s | cube %s\n",sqok?"exact":"MISMATCH",bad2?"MISMATCH":"exact"); fflush(stdout);
        yd_vfree(yb); yd_vfree(yc); ydm_nfree(y); ydm_nfree(z);
        ydm_copy(&a.m,&x[0],&x[1]);
        mpz_set_ui(ref,0);
        if (bad||bad2) { release(&a); gmp_randclear(rng); mpz_clears(n,start,ref,e,NULL); return 1; }
    }
    if (compare==2 && (direct & REUSE)) {
        discard_tables(&a);
        release_scratch(&a);
    } else if (compare==2) {
        _mm_free(a.m.MBk.im); a.m.MBk.im=NULL;
        _mm_free(a.m.nMC.re); a.m.nMC.re=NULL;
    }
    if (yd_prp) {
        a.direct=direct; a.packing=packing; a.factored=compare;
        a.keep=0; a.ready=0;
        int bad=prp_run(&a,n,yd_prp,yd_prp_l,yd_prp_m,&x[1],ref,1,NULL);
        ydm_nfree(x[0]); ydm_nfree(x[1]);
        release(&a); gmp_randclear(rng); mpz_clears(n,start,ref,e,NULL);
        return bad;
    }
    int mode=scaled+fold;
    int kernels=direct & (B_BRANCHES|RAD4|RAD7|PAIR_C);
    int reference=kernels?7:0;
    if (direct & EXPERIMENTS) reference=PREVIOUS;
    if (direct & (RAD16|OUTER_TILE|BLOCK7|FUSE74|MATRIX|REUSE)) reference=BASE8;
    if (direct & (SPLIT_B|CONTIG)) reference=BASE8|REUSE;
    enum { RUNS=5 };
    int COUNT=count;
    double times[2][RUNS],peak[2][4]={{0}};
    int rejected[2]={0},fallbacks[2]={0};
    for (int j=-1;j<RUNS;j++) for (int l=0;l<2;l++) {
        int f=(l+j+1)%2;
        if (rejected[f] || (compare==2 && !f)) continue;
        memset(a.peak,0,sizeof(a.peak));
        a.direct=f?direct:reference;
        a.packing=packing && (f || kernels);
        a.profile_index=f; a.fallbacks=0;
        a.factored=compare && (f || direct || packing);
        a.profiling=profile && j>=0;
        double t=now();
        for (int k=0;k<COUNT;k++) {
            a.keep=k+1<COUNT;
            if (square(&a,&x[f],compare?3:f+mode)) {
                printf("%d T=%d fuse=%d alpha failure group=%d i=%d peaks=%g %g %g %g\n",
                    bits,T,compare?3:f+mode,j,k,a.peak[0],a.peak[1],a.peak[2],a.peak[3]);
                fflush(stdout);
                rejected[f]=1;
                break;
            }
        }
        fallbacks[f]+=a.fallbacks;
        if (j>=0) times[f][j]=(now()-t)*1000/COUNT;
        for (int k=0;k<4;k++) peak[f][k]=fmax(peak[f][k],a.peak[k]);
    }
    mpz_setbit(e,(RUNS+1)*COUNT);
    if (!rejected[0] || !rejected[1]) mpz_powm(ref,start,e,n);
    int bad=0;
    for (int f=0;f<2;f++) {
        if (compare==2 && !f) { ydm_nfree(x[f]); continue; }
        if (rejected[f]) { bad=1; ydm_nfree(x[f]); continue; }
        qsort(times[f],RUNS,sizeof(double),cmp_time);
        int mismatch=verify(&a,&x[f],n,ref,f+mode>=2);
        if (compare) printf("factored=%d direct=%d pack=%d fallbacks=%d ",!!(f || direct || packing),f?direct:reference,packing && (f || kernels),fallbacks[f]);
        printf("%d T=%d fuse=%d ms=%.4f/%.4f/%.4f peak=",bits,T,compare?3:f+mode,times[f][0],times[f][2],times[f][4]);
        for (int k=0;k<4;k++) { printf(" %.6f",peak[f][k]); bad |= !(peak[f][k]<.4); }
        puts(mismatch?" MISMATCH":" exact"); fflush(stdout);
        if (profile) {
            printf("mean_us bsq bf1 ext1 csq cmul scale check ext2:");
            for (int k=0;k<8;k++) printf(" %.2f",a.profile[f][k]*1e6/(RUNS*COUNT));
            puts("");
        }
        bad |= mismatch; ydm_nfree(x[f]);
    }
    release(&a); gmp_randclear(rng); mpz_clears(n,start,ref,e,NULL);
    return bad;
}

int main(int argc,char **argv)
{
    int bits,w,T,n=0,failed=0;
    uint32_t d[16];
    while (scanf("%d%d%d",&bits,&w,&T)==3) {
        for (int i=0;i<16;i++) if (scanf("%u",&d[i])!=1) return 2;
        int scaled=0,fold=0,profile=0,seed=0,count=16,opt=-1,compare=0,direct=0,packing=0;
        for (int i=1;i<argc;i++) {
            if (!strcmp(argv[i],"--short")) T=T*7/8;
            else if (!strcmp(argv[i],"--scaled")) scaled=1;
            else if (!strcmp(argv[i],"--fold")) fold=scaled=1;
            else if (!strcmp(argv[i],"--direct")) direct|=DIRECT_FORWARD;
            else if (!strcmp(argv[i],"--sink")) direct|=DIRECT_INVERSE;
            else if (!strcmp(argv[i],"--branches")) direct|=C_BRANCHES;
            else if (!strcmp(argv[i],"--b-branches")) direct|=B_BRANCHES;
            else if (!strcmp(argv[i],"--radix4")) direct|=RAD4;
            else if (!strcmp(argv[i],"--radix7")) direct|=RAD7;
            else if (!strcmp(argv[i],"--b-square")) direct|=B_SQUARE;
            else if (!strcmp(argv[i],"--radix8")) direct|=RAD8;
            else if (!strcmp(argv[i],"--split-bc")) direct|=SPLIT_B|SPLIT_C;
            else if (!strcmp(argv[i],"--split-b")) direct|=SPLIT_B;
            else if (!strcmp(argv[i],"--contiguous")) direct|=CONTIG;
            else if (!strcmp(argv[i],"--matrix")) direct|=MATRIX;
            else if (!strcmp(argv[i],"--reuse")) direct|=REUSE;
            else if (!strcmp(argv[i],"--blocked")) direct|=BLOCKED;
            else if (!strcmp(argv[i],"--fuse1")) direct|=BLOCKED|FUSE1;
            else if (!strcmp(argv[i],"--nt")) direct|=BLOCKED|FUSE1|NTSTORE;
            else if (!strcmp(argv[i],"--pwv")) direct|=BLOCKED|FUSE1|NTSTORE|PWV;
            else if (!strcmp(argv[i],"--pwm")) direct|=BLOCKED|FUSE1|NTSTORE|PWM;
            else if (!strcmp(argv[i],"--sinkblk")) direct|=BLOCKED|FUSE1|NTSTORE|SINKB;
            else if (!strncmp(argv[i],"--ntmin=",8))
                yd_nt_min=(size_t)atoi(argv[i]+8)<<20;
            else if (!strncmp(argv[i],"--cut=",6)) yd_cut_size=atoi(argv[i]+6);
            else if (!strcmp(argv[i],"--transpose")) direct|=BLOCK7;
            else if (!strcmp(argv[i],"--fuse74")) direct|=FUSE74;
            else if (!strcmp(argv[i],"--radix16")) direct|=RAD16;
            else if (!strcmp(argv[i],"--skew")) direct|=OUTER_TILE;
            else if (!strcmp(argv[i],"--roots")) direct|=ROOTS;
            else if (!strcmp(argv[i],"--pair-c")) direct|=PAIR_C;
            else if (!strcmp(argv[i],"--pack")) packing=1;
            else if (!strcmp(argv[i],"--factor")) compare=1;
            else if (!strcmp(argv[i],"--compact")) compare=2;
            else if (!strcmp(argv[i],"--baseline")) opt=0;
            else if (!strcmp(argv[i],"--profile")) profile=1;
            else if (!strncmp(argv[i],"--seed=",7)) seed=atoi(argv[i]+7);
            else if (!strncmp(argv[i],"--count=",8)) count=atoi(argv[i]+8);
            else if (!strcmp(argv[i],"--mulcheck")) yd_mulchk=1;
            else if (!strncmp(argv[i],"--prp=",6)) yd_prp=atol(argv[i]+6);
            else if (!strncmp(argv[i],"--gl=",5)) yd_prp_l=atoi(argv[i]+5);
            else if (!strncmp(argv[i],"--gm=",5)) yd_prp_m=atoi(argv[i]+5);
            else return 2;
        }
        for (int i=0;i<16;i++) if (!d[i] || d[i]>63) return 2;
        if (yd_prp) {
            if (yd_prp<128 || yd_prp_l<1 || yd_prp_m<1) return 2;
            bits=(int)yd_prp;
        }
        if (w<52 || w%2 || T<16 || T%8 || bits>8*w-22) return 2;
        if (count<1 || count>10000 || (profile && !fold)) return 2;
        // The kernel experiments compare against the previous full schedule.
        if (direct & (RAD16|OUTER_TILE|BLOCK7|FUSE74|MATRIX|REUSE|SPLIT_B|CONTIG)) direct|=BASE8;
        if (direct & (SPLIT_B|CONTIG)) {
            if (direct & (RAD16|OUTER_TILE|BLOCK7|FUSE74|MATRIX)) return 2;
            direct|=REUSE;
        }
        if ((direct & REUSE) && (direct & OUTER_TILE)) return 2;
        if (direct & EXPERIMENTS) {
            if (direct & PAIR_C) return 2;
            direct|=PREVIOUS;
        }
        if (direct & (B_BRANCHES|RAD4|RAD7|PAIR_C)) {
            direct|=DIRECT_FORWARD|DIRECT_INVERSE|C_BRANCHES;
            packing=1;
            // Any length the ladder builds: r0 2^k for r0 in 1, 3, 5, 7.
            // r0 == 1 takes the fused boundaries and conjugate quarters,
            // r0 > 1 the outer butterfly and the branch loops.
            int r0v=outer_radix(T);
            if (!r0v || T>262144 || T<8*r0v) return 2;
            // guarded_square and guarded_c are written against the
            // seven-point outer stage only.
            if ((direct & (SPLIT_B|SPLIT_C)) && r0v!=7) return 2;
        }
        if ((direct || packing) && !compare) return 2;
        if (compare && (!fold || opt==0)) return 2;
        if (opt<0) opt=fold?(STREAM_EXT|LOCAL_FFT):0;
        if (fold) {
            // The protected 16 bit/digit fixture reaches v = 21.
            for (int i=0;i<8;i++) if (d[2*i]>21 || d[2*i+1]>21) return 2;
            printf("fold seed=%d squares=%d profile=%d opt=%d\n",seed,count*6,profile,opt);
        }
        // 17.5 bits a digit, or the 16 bit/digit protected layout.
        if (fold && ((w*2!=35*T && w!=16*T) || w<1024 || bits>8*w-128)) return 2;
        failed |= run(bits,w,T,d,scaled,fold,profile,seed,count,opt,compare,direct,packing);
        n++;
    }
    return n?failed:2;
}

#endif
