// Terminal radix-8 DIF/DIT, in the same bit-reversed order as dif4.
// Rotate differences by exp(-i*pi*k/4) on forward, sums' partners by
// the conjugate before the inverse butterfly. k is a compile-time constant.
typedef struct { vd r,i; } eight_point;
#define R8_INLINE static inline __attribute__((always_inline))
R8_INLINE eight_point rotate8(eight_point a,int k,int inv)
{
    vd x=a.r,y=a.i,z=BC(0),s=BC(.7071067811865475244);
    if (k==2) return inv?(eight_point){SUB(z,y),x}:(eight_point){y,SUB(z,x)};
    if (!k) return a;
    vd sum=MUL(ADD(x,y),s),diff=MUL(SUB(x,y),s);
    if (k==1) return inv?(eight_point){diff,sum}:(eight_point){sum,SUB(z,diff)};
    return inv?(eight_point){SUB(z,sum),diff}:(eight_point){SUB(z,diff),SUB(z,sum)};
}

R8_INLINE void butterfly8(eight_point *a,eight_point *b,int k,int inv)
{
    eight_point x=*a,y=inv?rotate8(*b,k,1):*b;
    *a=(eight_point){ADD(x.r,y.r),ADD(x.i,y.i)};
    eight_point v={SUB(x.r,y.r),SUB(x.i,y.i)};
    *b=inv?v:rotate8(v,k,0);
}

R8_INLINE void layer8(eight_point *v,int n,int inv)
{
    for (int b=0;b<8;b+=n)
        for (int k=0;k<n/2;k++)
            butterfly8(v+b+k,v+b+k+n/2,k*(8/n),inv);
}

R8_INLINE void roots8(const yd_ctx_t *c,eight_point *v,int step,int inv)
{
    // k is the bit reversal of the slot index.
    #pragma GCC unroll 7
    for (int j=1;j<8;j++) {
        int k=((j&1)*4+(j&2)+(j>>2))*step;
        vd r=v[j].r,i=v[j].i;
        if (inv) { CMULC(r,i,r,i,BC(c->twr[k]),BC(c->twi[k])); }
        else { CMUL(r,i,r,i,BC(c->twr[k]),BC(c->twi[k])); }
        v[j]=(eight_point){r,i};
    }
}

R8_INLINE void stage8(const yd_ctx_t *c,double *r,double *i,int start,int end,int n,int inv)
{
    int q=n/8;
    for (int b=start;b<end;b+=n) for (int j=0;j<q;j++) {
        eight_point v[8];
        #pragma GCC unroll 8
        for (int k=0;k<8;k++) {
            int off=8*(b+j+k*q);
            v[k]=(eight_point){LD(r+off),LD(i+off)};
        }
        if (inv && j) roots8(c,v,j*(c->N/n),1);
        layer8(v,inv?2:8,inv);
        layer8(v,4,inv);
        layer8(v,inv?8:2,inv);
        if (!inv && j) roots8(c,v,j*(c->N/n),0);
        #pragma GCC unroll 8
        for (int k=0;k<8;k++) {
            int off=8*(b+j+k*q);
            ST(r+off,v[k].r); ST(i+off,v[k].i);
        }
    }
}
// Terminal DIF split into two eight-point transforms. The inverse
// reverses this split. Odd sixteenth roots use two fixed constants.
R8_INLINE eight_point rotate16(eight_point v,int k,int inv)
{
    if (!(k&1)) return rotate8(v,k/2,inv);
    double c=.9238795325112867,s=.3826834323650898;
    double x=k==1?c:k==3?s:k==5?-s:-c;
    double y=(inv?1:-1)*((k==1 || k==7)?s:c);
    eight_point out;
    CMUL(out.r,out.i,v.r,v.i,BC(x),BC(y));
    return out;
}

R8_INLINE void terminal16(double *r,double *i,int b,int inv)
{
    eight_point v[16];
    #pragma GCC unroll 8
    for (int k=0;k<8;k++) {
        int off=8*(b+k);
        eight_point x={LD(r+off),LD(i+off)},y={LD(r+off+64),LD(i+off+64)};
        if (inv) { v[k]=x; v[k+8]=y; }
        else {
            v[k]=(eight_point){ADD(x.r,y.r),ADD(x.i,y.i)};
            v[k+8]=rotate16((eight_point){SUB(x.r,y.r),SUB(x.i,y.i)},k,0);
        }
    }
    #pragma GCC unroll 2
    for (int u=0;u<16;u+=8) {
        layer8(v+u,inv?2:8,inv);
        layer8(v+u,4,inv);
        layer8(v+u,inv?8:2,inv);
    }
    #pragma GCC unroll 8
    for (int k=0;k<8;k++) {
        int off=8*(b+k);
        eight_point x=v[k],y=v[k+8];
        if (inv) {
            y=rotate16(y,k,1);
            ST(r+off,ADD(x.r,y.r)); ST(i+off,ADD(x.i,y.i));
            ST(r+off+64,SUB(x.r,y.r)); ST(i+off+64,SUB(x.i,y.i));
        } else {
            ST(r+off,x.r); ST(i+off,x.i);
            ST(r+off+64,y.r); ST(i+off+64,y.i);
        }
    }
}
#undef R8_INLINE

static void tail16(const yd_ctx_t *c,double *r,double *i,int lo,int hi,int inv)
{
    if (inv) {
        for (int b=lo;b<hi;b+=16) terminal16(r,i,b,1);
        if (c->logm&1) stage8(c,r,i,lo,hi,128,1);
    } else {
        if (c->logm&1) stage8(c,r,i,lo,hi,128,0);
        for (int b=lo;b<hi;b+=16) terminal16(r,i,b,0);
    }
}

static void tail8(const yd_ctx_t *c,double *r,double *i,int lo,int hi,int inv)
{
    if (inv) {
        stage8(c,r,i,lo,hi,8,1);
        if (!(c->logm&1)) stage8(c,r,i,lo,hi,64,1);
    } else {
        if (!(c->logm&1)) stage8(c,r,i,lo,hi,64,0);
        stage8(c,r,i,lo,hi,8,0);
    }
}
