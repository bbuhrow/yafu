// Internal fast paths for the seven-transform trial, 17/18-bit digits.
enum { STREAM_EXT=1, LOCAL_FFT=2 };

static inline vd release_digit(vd x, vd *carry, vd pw, vd ipw)
{
    vd v=ADD(x,*carry);
    *carry=RND(MUL(v,ipw));
    return FNMA(*carry,pw,v);
}

// In packed mode only the edges of each half retain unweighted digits.
enum { EDGE=16 };
// In packed C mode only the 16 digits at either end of each half
// survive. Each half gets its own 32-slot circular edge buffer.
static inline int edge_slot(int k,int H)
{
    return (k>=H?2*EDGE:0)+(k%(2*EDGE));
}
static int repair(yd_ctx_t *c,double *dst,int k,vd carry,const double *wrap,int packed)
{
    for (;;) {
        if (k==c->N) { k=0; carry=MUL(carry,_mm512_loadu_pd(wrap)); }
        if (!_mm512_cmp_pd_mask(carry,BC(0),_CMP_NEQ_OQ)) return 1;
        if (packed) {
            int H=c->N/2,j=k%H;
            if (j>=EDGE && j<H-EDGE) return 0;
        }
        int slot=packed==2?edge_slot(k,c->N/2):k;
        vd v=release_digit(LD(dst+8*slot),&carry,BC(c->pw[k]),BC(c->ipw[k]));
        ST(dst+8*slot,v);
        k++;
    }
}

static void propagate(yd_ctx_t *c,double *dst,int k,vd carry,const double *wrap)
{
    repair(c,dst,k,carry,wrap,0);
}

// Fuse both carry chains with the dot products. Feed the balanced high
// digit directly to the low sum. Only the two final carries need repair.
static void stream_ext(yd_ctx_t *c,double *restrict dst,const double *restrict src,
    const double *lo,const double *hi,const double *add,double mul,const double *wrap)
{
    vd L[8], H[8];
    for (int j=0;j<8;j++) { L[j]=LD(lo+8*j); H[j]=LD(hi+8*j); }
    vd cy0=BC(0),cy1=BC(0);
    for (int k=0;k<c->N;k++) {
        vd low=BC(0),high=BC(0);
        for (int j=0;j<8;j++) {
            vd x=BC(src[k*8+j]);
            low=FMA(x,L[j],low);
            high=FMA(x,H[j],high);
        }
        vd pw=BC(c->pw[k]),ipw=BC(c->ipw[k]);
        high=release_digit(high,&cy1,pw,ipw);
        low=FMA(BC(mul),LD(add+8*k),FMA(BC(0x1p30),high,low));
        ST(dst+8*k,release_digit(low,&cy0,pw,ipw));
    }
    propagate(c,dst,c->N,cy0,wrap);
    // 2^30 is exactly divisible by the first digit radix. Inject at
    // digit 1 to avoid rounding a potentially >53-bit wrapped carry.
    propagate(c,dst,1,MUL(MUL(cy1,_mm512_loadu_pd(wrap)),BC(0x1p30*c->ipw[0])),wrap);
}

// Inverse radix four with three independent twiddle products. The
// ordinary inverse factors w^3 into w^2 and w, costing a fourth product.
static inline void inverse4_strip(const yd_ctx_t *c,double *r,double *i,
                                  int len,int lo,int hi,int col,int width)
{
    int q=len/4,step=c->N/len;
    for (int b=lo;b<hi;b+=len) for (int j=col;j<col+width;j++) {
        int a=8*(b+j),x=a+8*q,y=x+8*q,z=y+8*q;
        vd ar=LD(r+a),ai=LD(i+a),br=LD(r+x),bi=LD(i+x);
        vd cr=LD(r+y),ci=LD(i+y),dr=LD(r+z),di=LD(i+z);
        if (j) {
            int k=j*step;
            CMULC(br,bi,br,bi,BC(c->twr[2*k]),BC(c->twi[2*k]));
            CMULC(cr,ci,cr,ci,BC(c->twr[k]),BC(c->twi[k]));
            CMULC(dr,di,dr,di,BC(c->twr[3*k]),BC(c->twi[3*k]));
        }
        vd ur=ADD(ar,br),ui=ADD(ai,bi),vr=SUB(ar,br),vi=SUB(ai,bi);
        vd pr=ADD(cr,dr),pi=ADD(ci,di),sr=SUB(cr,dr),si=SUB(ci,di);
        ST(r+a,ADD(ur,pr)); ST(i+a,ADD(ui,pi));
        ST(r+y,SUB(ur,pr)); ST(i+y,SUB(ui,pi));
        ST(r+x,SUB(vr,si)); ST(i+x,ADD(vi,sr));
        ST(r+z,ADD(vr,si)); ST(i+z,SUB(vi,sr));
    }
}

static inline void inverse4_three(const yd_ctx_t *c,double *r,double *i,
                                  int len,int lo,int hi)
{
    inverse4_strip(c,r,i,len,lo,hi,0,len/4);
}

// Explicit constant permutations for the three conjugate output pairs.
static inline void fixed7(vd *r,vd *i,double sign)
{
    vd r0=r[0],i0=i[0],sr[3],si[3],dr[3],di[3];
    #pragma GCC unroll 3
    for (int k=1;k<=3;k++) {
        sr[k-1]=ADD(r[k],r[7-k]); si[k-1]=ADD(i[k],i[7-k]);
        dr[k-1]=SUB(r[k],r[7-k]); di[k-1]=SUB(i[k],i[7-k]);
        r[0]=ADD(r[0],sr[k-1]); i[0]=ADD(i[0],si[k-1]);
    }
    const double c1=.6234898018587335,c2=-.2225209339563144,c3=-.9009688679024191;
    const double s1=sign*.7818314824680298,s2=sign*.9749279121818236,s3=sign*.4338837391175581;
#define DOT7(a,b,c,x,t) FMA(BC(c),x[2],FMA(BC(b),x[1],FMA(BC(a),x[0],t)))
#define PAIR7(j,a,b,c,d,e,f) do { \
    vd ar=DOT7(a,b,c,sr,r0),ai=DOT7(a,b,c,si,i0); \
    vd br=DOT7(d,e,f,dr,BC(0)),bi=DOT7(d,e,f,di,BC(0)); \
    r[j]=SUB(ar,bi); r[7-j]=ADD(ar,bi); \
    i[j]=ADD(ai,br); i[7-j]=SUB(ai,br); \
} while(0)
    PAIR7(1,c1,c2,c3,s1,s2,s3);
    PAIR7(2,c2,c3,c1,s2,-s3,-s1);
    PAIR7(3,c3,c1,c2,s3,-s1,s2);
#undef PAIR7
#undef DOT7
}

// Two independent eight-lane butterflies at the same twiddle index.
// Unroll only the two transforms, leaving the point loop intact.
static inline void paired_dif(const yd_ctx_t *c,yd_vec_t t,yd_vec_t u,int len,int lo,int hi)
{
    int q=len/4,step=c->N/len;
    for (int blk=lo;blk<hi;blk+=len) for (int j=0;j<q;j++) {
        #pragma GCC unroll 2
        for (int lane=0;lane<2;lane++) {
            double *re=lane?t.re:u.re,*im=lane?t.im:u.im;
            size_t o0 = (size_t)(blk + j) * 8, o1 = o0 + (size_t)q * 8, o2 = o1 + (size_t)q * 8, o3 = o2 + (size_t)q * 8;
            vd a0r, a0i, a1r, a1i, a2r, a2i, a3r, a3i;
            a0r = LD(re + o0); a0i = LD(im + o0); a1r = LD(re + o1); a1i = LD(im + o1);
            a2r = LD(re + o2); a2i = LD(im + o2); a3r = LD(re + o3); a3i = LD(im + o3);
            vd t0r = ADD(a0r, a2r), t0i = ADD(a0i, a2i), t1r = SUB(a0r, a2r), t1i = SUB(a0i, a2i);
            vd t2r = ADD(a1r, a3r), t2i = ADD(a1i, a3i);
            vd t3r = SUB(a1i, a3i), t3i = SUB(a3r, a1r);         // -i (a1 - a3)
            vd y0r = ADD(t0r, t2r), y0i = ADD(t0i, t2i), y1r = SUB(t0r, t2r), y1i = SUB(t0i, t2i);
            vd y2r = ADD(t1r, t3r), y2i = ADD(t1i, t3i), y3r = SUB(t1r, t3r), y3i = SUB(t1i, t3i);
            if (j)
            {
                int k1 = j * step;
                CMUL(y1r, y1i, y1r, y1i, BC(c->twr[2 * k1]), BC(c->twi[2 * k1]));
                CMUL(y2r, y2i, y2r, y2i, BC(c->twr[k1]), BC(c->twi[k1]));
                CMUL(y3r, y3i, y3r, y3i, BC(c->twr[3 * k1]), BC(c->twi[3 * k1]));
            }
            ST(re + o0, y0r); ST(im + o0, y0i); ST(re + o1, y1r); ST(im + o1, y1i);
            ST(re + o2, y2r); ST(im + o2, y2i); ST(re + o3, y3r); ST(im + o3, y3i);
        }
    }
}

static void paired_forward(yd_ctx_t *h,yd_vec_t t,yd_vec_t u,int start)
{
    int end=start+h->m,bl=h->m;
    while (bl>YD_BLK) {
        paired_dif(h,t,u,bl,start,end);
        bl>>=2;
    }
    for (int b=start;b<end;b+=bl) {
        for (int len=bl;len>=4;len>>=2) paired_dif(h,t,u,len,b,b+bl);
        if (h->logm&1) {
            bfly2(t.re,t.im,b,b+bl);
            bfly2(u.re,u.im,b,b+bl);
        }
    }
}

#include "radix8.h"

// Cache blocking for the stages above the L1 block. The old schedule ran
// every stage from len down to 4*YD_BLK as a separate pass over the whole
// branch, so a branch larger than L2 was streamed once per stage. Descend
// by radix four instead, finishing each sub-block before the next. A stage
// of length l over [b, b+l) touches no other block and uses twiddles
// indexed by c->N/l and j only, so the result is bit identical.
// yd_cut is the largest sub-block, in complex points, that should keep
// both planes resident (one point is 8 lanes x 2 doubles = 128 bytes).
static int yd_cut = 0;

// Non-temporal digit stores. The digit arrays are 16.8 MiB a piece at 32M
// and every consumer streams the whole array, so these lines are never
// reused from cache and the read-for-ownership each full-line store pays is
// pure waste. nt is a constant at each call site, so no branch survives in
// the loop. Requires 64-byte alignment, which dalloc and aalloc give.
// Any reader must come after an _mm_sfence: these stores are weakly ordered.
static int yd_nt = 0;

static inline void store_digit(double *p,vd v,int nt)
{
    if (nt) _mm512_stream_pd(p,v); else ST(p,v);
}

static void one_branch(yd_ctx_t *c,double *r,double *i,int inv,int start,int len,int rad4,int rad8)
{
    if (yd_cut && len>yd_cut) {
        int q=len>>2;
        if (!inv) dif4(c,r,i,len,start,start+len,NULL,NULL);
        for (int s=0;s<4;s++) one_branch(c,r,i,inv,start+s*q,q,rad4,rad8);
        if (inv) {
            if (rad4) inverse4_three(c,r,i,len,start,start+len);
            else dit4(c,r,i,len,start,start+len);
        }
        return;
    }
    int bl=len;
    while (bl>YD_BLK) bl>>=2;
    if (!inv) for (int l=len;l>bl;l>>=2)
        dif4(c,r,i,l,start,start+len,NULL,NULL);
    for (int b=start;b<start+len;b+=bl) {
        int wide=rad8==16 && bl>=((c->logm&1)?128:16);
        int tail=wide?((c->logm&1)?128:16):((c->logm&1)?8:64);
        if (rad8 && bl>=tail) {
            if (!inv) for (int l=bl;l>tail;l>>=2) dif4(c,r,i,l,b,b+bl,NULL,NULL);
            if (wide) tail16(c,r,i,b,b+bl,inv);
            else tail8(c,r,i,b,b+bl,inv);
            if (inv) for (int l=tail*4;l<=bl;l*=4)
                inverse4_three(c,r,i,l,b,b+bl);
        } else if (inv) {
            if (c->logm&1) bfly2(r,i,b,b+bl);
            for (int l=(c->logm&1)?8:4;l<=bl;l<<=2)
                if (rad4) inverse4_three(c,r,i,l,b,b+bl); else dit4(c,r,i,l,b,b+bl);
        } else {
            for (int l=bl;l>=4;l>>=2) dif4(c,r,i,l,b,b+bl,NULL,NULL);
            if (c->logm&1) bfly2(r,i,b,b+bl);
        }
    }
    if (inv) for (int l=bl*4;l<=len;l*=4) {
        if (rad4) inverse4_three(c,r,i,l,start,start+len);
        else dit4(c,r,i,l,start,start+len);
    }
}

// Complete each independent power-of-two branch before moving on.
// Keep global lengths for twiddle indexing.
static void branch_fft(yd_ctx_t *c,yd_vec_t t,int inv,int rad4)
{
    double *r=t.re,*i=t.im;
    int len=c->m, n=c->N;

    // With blocking on, let one_branch descend from the full branch length
    // so no stage runs as a standalone pass over a larger-than-cache span.
    while (!yd_cut && len>4096) {
        if (!inv) dif4(c,r,i,len,0,n,NULL,NULL);
        len>>=2;
    }
    for (int start=0;start<n;start+=len) {
        one_branch(c,r,i,inv,start,len,rad4,0);
    }
    if (inv) for (int l=len*4;l<=c->m;l*=4) dit4(c,r,i,l,0,n);
}

static void local_fft(yd_ctx_t *c,yd_vec_t t,int inv)
{
    if (!inv && c->r0>1) first_stage(c,t.re,t.im,NULL,NULL);
    branch_fft(c,t,inv,0);
    if (inv && c->r0>1) last_stage_inv(c,t.re,t.im);
}

// Each output lane is a row of the extension matrix. Pull out its GCD
// (including all common powers of two) before the dot product.
typedef struct {
    double coeff[64],factor[8];
    struct { int k; double value[8]; } fix[16];
    int count;
} compact_matrix;

static uint64_t row_gcd(uint64_t a,uint64_t b)
{
    while (b) { uint64_t t=a%b; a=b; b=t; }
    return a;
}

static int prepare_matrix(compact_matrix *mat,yd_ctx_t *c,const double *lo,
                          const double *hi,const double *add)
{
    for (int j=0;j<8;j++) {
        int64_t v[8];
        uint64_t g=0,sum=0;
        for (int i=0;i<8;i++) {
            int p=8*i+j;
            v[i]=(int64_t)lo[p]+(int64_t)hi[p]*(1LL<<30);
            g=row_gcd(g,llabs(v[i]));
        }
        if (!g || g>=(1ULL<<34)) return 0;
        mat->factor[j]=(double)g;
        for (int i=0;i<8;i++) {
            int64_t r=v[i]/(int64_t)g;
            sum+=llabs(r);
            mat->coeff[8*i+j]=(double)r;
        }
        if (sum>=(1ULL<<31)) return 0;
    }
    mat->count=0;
    for (int k=0;k<c->N;k++) {
        if (!_mm512_cmp_pd_mask(LD(add+8*k),BC(0),_CMP_NEQ_OQ)) continue;
        if (mat->count==16) return 0;
        int idx=mat->count++;
        mat->fix[idx].k=k;
        memcpy(mat->fix[idx].value,add+8*k,64);
    }
    return 1;
}

// Two half-length chains for C, one even/odd stream for B.
typedef struct { vd inner,outer; } ext_carry;

static inline vd next_digit(yd_ctx_t *c,const double *src,int k,
                            const vd *A,vd G,ext_carry *cy)
{
    vd even=BC(0),odd=BC(0);
    for (int i=0;i<8;i+=2) {
        even=FMA(BC(src[8*k+i]),A[i],even);
        odd=FMA(BC(src[8*k+i+1]),A[i+1],odd);
    }
    vd pw=BC(c->pw[k]),ipw=BC(c->ipw[k]);
    vd x=release_digit(ADD(even,odd),&cy->inner,pw,ipw);
    return release_digit(MUL(x,G),&cy->outer,pw,ipw);
}

// Dot products stay below 2^48. Balance before restoring the common
// factor so no full-width coefficient is ever multiplied by a digit.
__attribute__((always_inline))
static inline void compact_ext_body(const compact_matrix *mat,yd_ctx_t *c,
                        double *restrict dst,const double *restrict src,
                        double mul,const double *wrap,int nt)
{
    vd G=_mm512_loadu_pd(mat->factor),A[8];
    for (int i=0;i<8;i++) A[i]=_mm512_loadu_pd(mat->coeff+8*i);
    ext_carry cy0={0};
    for (int k=0;k<c->N;k++)
        store_digit(dst+8*k,next_digit(c,src,k,A,G,&cy0),nt);
    // Every propagate below reads these digits back.
    if (nt) _mm_sfence();
    vd inner=cy0.inner;
    propagate(c,dst,c->N,cy0.outer,wrap);
    // Normalize the wrapped inner carry before multiplying by G. Restore
    // it at digits zero and one. Neither contribution exceeds 53 bits.
    vd cy=BC(0);
    vd rem=release_digit(MUL(inner,_mm512_loadu_pd(wrap)),&cy,BC(c->pw[0]),BC(c->ipw[0]));
    propagate(c,dst,0,MUL(rem,G),wrap);
    propagate(c,dst,1,MUL(cy,G),wrap);
    for (int i=0;i<mat->count;i++)
        propagate(c,dst,mat->fix[i].k,MUL(BC(mul),_mm512_loadu_pd(mat->fix[i].value)),wrap);
}

static void compact_ext(const compact_matrix *mat,yd_ctx_t *c,
                        double *restrict dst,const double *restrict src,
                        double mul,const double *wrap)
{
    if (yd_nt) compact_ext_body(mat,c,dst,src,mul,wrap,1);
    else compact_ext_body(mat,c,dst,src,mul,wrap,0);
}

static inline void weight_pair(yd_ctx_t *c,yd_ctx_t *half,int plus,int k,
                               vd x,vd y,vd *re,vd *im)
{
    vd r,i;
    if (plus) {
        vd l=MUL(x,WIM(c,k)),h=MUL(y,WIM(c,k+c->N/2));
        CMUL(r,i,l,h,BC(half->ws[k]),BC(half->iws[k]));
    } else {
        r=MUL(x,WRE(c,2*k)); i=MUL(y,WRE(c,2*k+1));
    }
    *re=r; *im=i;
}

static inline void pack_pair(yd_ctx_t *c,yd_ctx_t *half,yd_vec_t t,
                             int plus,int k,vd x,vd y)
{
    vd r,i;
    weight_pair(c,half,plus,k,x,y,&r,&i);
    ST(t.re+8*k,r); ST(t.im+8*k,i);
}

// Offset each branch by a few additional cache lines. All indexing
// inside each branch stays logical, including the conjugate pair map.
static inline yd_vec_t branch_view(yd_vec_t v,int branch,int pad)
{
    size_t extra=(size_t)branch*pad*8;
    return (yd_vec_t){v.re+extra,v.im+extra};
}

// Keep the carry boundaries in raw form until all sparse corrections
// have landed. If a carry crosses an edge the caller regenerates the
// entire extension from the untouched source.
static inline int packed_ext(const compact_matrix *mat,yd_ctx_t *c,yd_ctx_t *half,
                             yd_vec_t t,double *dst,const double *src,
                             double mul,int plus,int pad)
{
    _Alignas(64) double edges[4*EDGE*8];
    int mode=dst?1:2;
    if (!dst) {
        if (!plus || c->N%(4*EDGE)) return 0;
        dst=edges;
    }
    const double *wrap=plus?c->dim:c->dre;
    vd G=_mm512_loadu_pd(mat->factor),A[8];
    for (int i=0;i<8;i++) A[i]=_mm512_loadu_pd(mat->coeff+8*i);
    ext_carry cy[2]={0};
    int H=c->N/2;
    if (H<2*EDGE) return 0;
    for (int k=0;k<H;k++) {
        int l=plus?k:2*k,h=plus?k+H:l+1;
        vd x=next_digit(c,src,l,A,G,cy);
        vd y=next_digit(c,src,h,A,G,cy+plus);
        if (k<EDGE || k>=H-EDGE) {
            ST(dst+8*(mode==2?edge_slot(l,H):l),x); ST(dst+8*(mode==2?edge_slot(h,H):h),y);
        } else pack_pair(c,half,branch_view(t,k>>half->logm,pad),plus,k,x,y);
    }
    for (int s=0;s<=plus;s++) {
        int end=plus && !s?H:c->N;
        int k=end==H?H:0;
        vd v=cy[s].inner,q=BC(0);
        if (!k) v=MUL(v,_mm512_loadu_pd(wrap));
        vd rem=release_digit(v,&q,BC(c->pw[k]),BC(c->ipw[k]));
        if (!repair(c,dst,end,cy[s].outer,wrap,mode) ||
            !repair(c,dst,k,MUL(rem,G),wrap,mode) ||
            !repair(c,dst,k+1,MUL(q,G),wrap,mode)) return 0;
    }
    for (int i=0;i<mat->count;i++) {
        int k=mat->fix[i].k;
        if (!plus && k>=2*EDGE && k<c->N-2*EDGE) return 0;
        if (!repair(c,dst,k,MUL(BC(mul),_mm512_loadu_pd(mat->fix[i].value)),wrap,mode)) return 0;
    }
    for (int j=0;j<2*EDGE;j++) {
        int k=j<EDGE?j:H-2*EDGE+j;
        int l=plus?k:2*k,h=plus?k+H:l+1;
        pack_pair(c,half,branch_view(t,k>>half->logm,pad),plus,k,LD(dst+8*(mode==2?edge_slot(l,H):l)),LD(dst+8*(mode==2?edge_slot(h,H):h)));
    }
    return 1;
}
