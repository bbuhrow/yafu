// Forward radix-7 tiles. Each vector is one eight-channel cache line.
// A tile covers adjacent columns from each of four quarters of a branch.
enum { COLS7=4 };
typedef struct { vd r,i; } column7;

static inline void write4(yd_ctx_t *c,double *re,double *im,int base,
                          int j,int q,column7 *v)
{
    int step=7;
    int o0=8*(base+j),o1=o0+8*q,o2=o1+8*q,o3=o2+8*q;
    vd a0r=v[0].r,a0i=v[0].i,a1r=v[1].r,a1i=v[1].i;
    vd a2r=v[2].r,a2i=v[2].i,a3r=v[3].r,a3i=v[3].i;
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

// A NULL digit source denotes already weighted data in t. Read all
// four partners before overwriting any in-place packed input.
static inline column7 outer_input(trial *a,yd_vec_t t,double *x,int plus,
                                  int u,int j)
{
    yd_ctx_t *h=a->half;
    int k=j+u*h->m;
    column7 z;
    if (x) {
        int l=plus?k:2*k,b=plus?k+h->N:l+1;
        weight_pair(a->m.c,h,plus,k,LD(x+8*l),LD(x+8*b),&z.r,&z.i);
    } else {
        int off=8*(k+u*outer_pad(a));
        z.r=LD(t.re+off); z.i=LD(t.im+off);
    }
    return z;
}

static void outer_forward(trial *a,yd_vec_t t,double *x,int plus)
{
    yd_ctx_t *h=a->half;
    int stride=h->m+outer_pad(a),q=h->m/4;
    int fuse=!!(a->direct & FUSE74),blocked=!!(a->direct & BLOCK7);
    int parts=fuse?4:1,limit=fuse?q:h->m;
    for (int base=0;base<limit;base+=COLS7) {
        column7 mid[7][COLS7][4];
        for (int part=0;part<parts;part++) {
            int first=base+part*q;
            column7 tile[COLS7][7];
            if (blocked) for (int u=0;u<7;u++) for (int z=0;z<COLS7;z++)
                tile[z][u]=outer_input(a,t,x,plus,u,first+z);
            for (int z=0;z<COLS7;z++) {
                int j=first+z;
                vd xr[7],xi[7];
                for (int u=0;u<7;u++) {
                    column7 v=blocked?tile[z][u]:outer_input(a,t,x,plus,u,j);
                    xr[u]=v.r; xi[u]=v.i;
                }
                fixed7(xr,xi,-1.0);
                for (int u=0;u<7;u++) {
                    if (j && u) {
                        CMUL(xr[u],xi[u],xr[u],xi[u],BC(h->twr[j*u]),BC(h->twi[j*u]));
                    }
                    if (fuse) mid[u][z][part]=(column7){xr[u],xi[u]};
                    else {
                        int off=8*(u*stride+j);
                        ST(t.re+off,xr[u]); ST(t.im+off,xi[u]);
                    }
                }
            }
        }
        if (fuse) for (int u=0;u<7;u++) for (int z=0;z<COLS7;z++)
            write4(h,t.re,t.im,u*stride,base+z,q,mid[u][z]);
    }
}

// View a length-n branch as rows of bl contiguous complex vectors.
// Visit a strip of columns through every upper stage, retaining the
// global twiddle indices. The second pass finishes each row in L1.
// Transposition is implicit in the DIF digit reversal.
static void matrix_columns(yd_ctx_t *h,yd_vec_t t,int start,int n,int bl,int inv)
{
    int width=bl;
    while (width>1 && width*(n/bl)>256) width/=2;
    for (int col=0;col<bl;col+=width) {
        if (inv) {
            for (int l=4*bl;l<=n;l*=4) for (int j=col;j<l/4;j+=bl)
                inverse4_strip(h,t.re,t.im,l,start,start+n,j,width);
        } else {
            for (int l=n;l>bl;l/=4) for (int j=col;j<l/4;j+=bl)
                dif4_strip(h,t.re,t.im,l,start,start+n,NULL,NULL,j,width);
        }
    }
}

// n=R*C. Transpose a strip of columns into L1. A contiguous R-point
// DIF in each column followed by W_n^(frequency*column) leaves C-point
// row FFTs and the same bit reversal as the original DIF. Inverse DIT
// reverses both steps. R is a power of four on the radix-7 fixtures.
static void contiguous_columns(yd_ctx_t *h,yd_vec_t t,int start,int n,int cols,int inv)
{
    int rows=n/cols,logr=0;
    while ((1<<logr)<rows) logr++;
    int strip=256/rows;
    if (strip>16) strip=16;
    _Alignas(64) double r[256*8],i[256*8];
    for (int j=0;j<cols;j+=strip) {
        for (int u=0;u<rows;u++) {
            int f=rev(u,logr)*(h->N/n);
            for (int k=0;k<strip;k++) {
                int off=8*(start+u*cols+j+k),slot=8*(k*rows+u);
                vd x=LD(t.re+off),y=LD(t.im+off);
                if (inv && u) {
                    int p=f*(j+k);
                    CMULC(x,y,x,y,BC(h->twr[p]),BC(h->twi[p]));
                }
                ST(r+slot,x); ST(i+slot,y);
            }
        }
        if (inv) {
            for (int len=4;len<=rows;len*=4)
                inverse4_three(h,r,i,len,0,strip*rows);
        } else {
            for (int len=rows;len>1;len/=4)
                dif4(h,r,i,len,0,strip*rows,NULL,NULL);
        }
        for (int u=0;u<rows;u++) {
            int f=rev(u,logr)*(h->N/n);
            for (int k=0;k<strip;k++) {
                int off=8*(start+u*cols+j+k),slot=8*(k*rows+u);
                vd x=LD(r+slot),y=LD(i+slot);
                if (!inv && u) {
                    int p=f*(j+k);
                    CMUL(x,y,x,y,BC(h->twr[p]),BC(h->twi[p]));
                }
                ST(t.re+off,x); ST(t.im+off,y);
            }
        }
    }
}

static inline void scheduled_branch(trial *a,yd_ctx_t *h,yd_vec_t t,
                                    int start,int n,int inv,int rad4,int radix)
{
    // The default descent is one_branch's own, which honours yd_cut. Time
    // it as a single phase rather than falling back to the unblocked
    // column/row split, which would profile a schedule nobody runs.
    if (!(a->direct & (MATRIX|CONTIG))) {
        double only=tick(a);
        one_branch(h,t.re,t.im,inv,start,n,rad4,radix);
        mark(a,inv?INV_ROW:FWD_ROW,&only);
        return;
    }
    int bl=n;
    while (bl>YD_BLK) bl/=4;
    double stamp=tick(a);
    if (!inv) {
        if ((a->direct & CONTIG) && n/bl<=256) contiguous_columns(h,t,start,n,bl,0);
        else if (a->direct & MATRIX) matrix_columns(h,t,start,n,bl,0);
        else for (int l=n;l>bl;l/=4) dif4(h,t.re,t.im,l,start,start+n,NULL,NULL);
        mark(a,FWD_COL,&stamp);
    }
    for (int b=start;b<start+n;b+=bl)
        one_branch(h,t.re,t.im,inv,b,bl,rad4,radix);
    mark(a,inv?INV_ROW:FWD_ROW,&stamp);
    if (inv) {
        if ((a->direct & CONTIG) && n/bl<=256) contiguous_columns(h,t,start,n,bl,1);
        else if (a->direct & MATRIX) matrix_columns(h,t,start,n,bl,1);
        else for (int l=bl*4;l<=n;l*=4) inverse4_three(h,t.re,t.im,l,start,start+n);
        mark(a,INV_COL,&stamp);
    }
}

static inline void forward_branch(trial *a,yd_ctx_t *h,yd_vec_t t,int start)
{
    int len=(a->direct & FUSE74)?h->m/4:h->m;
    for (int j=start;j<start+h->m;j+=len)
        scheduled_branch(a,h,t,j,len,0,0,terminal_radix(a));
}

static inline void inverse_branch(trial *a,yd_ctx_t *h,yd_vec_t t,int start,int rad4,int radix)
{
    scheduled_branch(a,h,t,start,h->m,1,rad4,radix);
}
