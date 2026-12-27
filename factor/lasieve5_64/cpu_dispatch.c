/*
cpu_dispatch.c -- one executable, three copies of the siever.

build_boinc_windows.sh and build_boinc_linux.sh link a generic (x86-64), an
AVX2 (x86-64-v3, AVX2_ALL=1) and an AVX-512 (x86-64-v4, AVX512_ALL=1) build
of gnfs-lasieve4I<n>e into a single executable.  The AVX2 and AVX-512
copies' symbols are renamed (their mains become lasieve_main_avx2 and
lasieve_main_avx512), the generic copy's main becomes lasieve_main_generic,
and this file supplies the real main(), which picks one at startup.

Selection:
  --cpu=auto     (default) the best copy the CPU and OS can run: AVX-512 if
                 the CPU has everything the x86-64-v4 build uses AND the OS
                 saves the AVX-512 register state; else AVX2 if the CPU has
                 everything the x86-64-v3 build uses and the OS saves the
                 AVX (YMM) state; else generic.  Exception: on the Intel
                 generations where the AVX-512 copy was measured slower
                 than the AVX2 copy (avx512_slower_than_avx2 below), auto
                 takes the AVX2 copy; --cpu=avx512 still forces AVX-512.
  --cpu=generic  always the generic code.
  --cpu=avx2     the AVX2 code; refused (generic used instead, with a
                 message) if the CPU or OS cannot run it.
  --cpu=avx512   the AVX-512 code; refused (the AVX2 code if that runs,
                 else generic, with a message) if the CPU or OS cannot run it.
Values are case-insensitive; an unknown value means auto.

The option is removed before the siever parses its own arguments, so it can
go anywhere on the command line -- in particular in <cmdline> in a BOINC
app_config.xml, e.g.

  <app_config>
    <app_version>
      <app_name>APP_NAME</app_name>
      <cmdline>--cpu=generic</cmdline>
    </app_version>
  </app_config>

The choice is reported on stderr, and passed in LASIEVE_CPU_PATH so the BOINC
build can repeat it after boinc_init() has redirected stderr to stderr.txt.

This file is compiled for baseline x86-64: it runs before any copy is
chosen.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <cpuid.h>

int lasieve_main_generic(int argc, char **argv);
int lasieve_main_avx2(int argc, char **argv);
int lasieve_main_avx512(int argc, char **argv);

/* XCR0 as the OS set it: which register states it saves on a context
   switch.  Bits 1,2: SSE and AVX (YMM); bits 5-7: the AVX-512 opmask,
   ZMM0-15 upper halves and ZMM16-31. */
static unsigned int xcr0_low(void)
{
    unsigned int lo, hi;
    __asm__ __volatile__("xgetbv" : "=a"(lo), "=d"(hi) : "c"(0));
    return lo;
}

/* Returns NULL if the AVX2 (x86-64-v3) copy can run here, else the reason
   it can't.  x86-64-v3 = v2 + AVX, AVX2, BMI1, BMI2, F16C, FMA, LZCNT,
   MOVBE, OSXSAVE. */
static const char *avx2_unavailable(void)
{
    unsigned int a, b, c, d, max;

    max = __get_cpuid_max(0, NULL);
    if (max < 7)
        return "CPU has no CPUID leaf 7";
    __cpuid(1, a, b, c, d);
    if ((c & (bit_FMA | bit_MOVBE | bit_POPCNT | bit_AVX | bit_F16C)) !=
        (bit_FMA | bit_MOVBE | bit_POPCNT | bit_AVX | bit_F16C))
        return "CPU lacks FMA/MOVBE/POPCNT/AVX/F16C";
    if (!(c & bit_OSXSAVE))
        return "OS has not enabled XSAVE";
    __cpuid_count(7, 0, a, b, c, d);
    if ((b & (bit_AVX2 | bit_BMI | bit_BMI2)) != (bit_AVX2 | bit_BMI | bit_BMI2))
        return "CPU lacks AVX2/BMI1/BMI2";
    if (__get_cpuid_max(0x80000000, NULL) < 0x80000001)
        return "CPU has no extended CPUID leaf 0x80000001";
    __cpuid(0x80000001, a, b, c, d);
    if (!(c & bit_LZCNT))
        return "CPU lacks LZCNT";
    if ((xcr0_low() & 0x06) != 0x06)
        return "OS does not save AVX register state";
    return NULL;
}

/* Returns NULL if the AVX-512 (x86-64-v4) copy can run here, else the
   reason it can't.  v4 = v3 + AVX-512 F/BW/CD/DQ/VL. */
static const char *avx512_unavailable(void)
{
    unsigned int a, b, c, d;
    const char *why = avx2_unavailable();

    if (why != NULL)
        return why;
    __cpuid_count(7, 0, a, b, c, d);
    if ((b & (bit_AVX512F | bit_AVX512DQ | bit_AVX512CD | bit_AVX512BW | bit_AVX512VL)) !=
        (bit_AVX512F | bit_AVX512DQ | bit_AVX512CD | bit_AVX512BW | bit_AVX512VL))
        return "CPU lacks AVX-512 F/DQ/CD/BW/VL";
    if ((xcr0_low() & 0xE6) != 0xE6)
        return "OS does not save AVX-512 register state";
    return NULL;
}

/* Intel generations on which the AVX-512 copy runs slower than the AVX2
   copy, by CPUID family 6 display model.  Measured 2026-12-22 on the
   I14 reference job and two I16 jobs, runs alone and alternating: Xeon
   Gold 6230 (Cascade Lake, model 85) avx2 32.7 s vs avx512 35.6 s at I14,
   151.8 vs 161.2 s on a 16e job; Xeon Gold 6526Y (Emerald Rapids, model
   207) avx2 ahead by 3-5 % on every job.  The flavours differ only in the
   bucket fill, the sieve pass, ECM and two trial-division helpers; the fill
   is scattered scalar stores, which 16 lanes do not help and the lower
   clock Intel cores run at under 512-bit instructions slows directly.  On
   Zen 4 (512-bit double-pumped at full clock) the AVX-512 copy wins, so
   AMD is not touched.  Models:
     85  Skylake-SP, Cascade Lake, Cooper Lake, Skylake-X (W-2200)   measured
     143 Sapphire Rapids: the same core as 207, one refresh earlier  inferred
     207 Emerald Rapids                                                measured
   Other Intel AVX-512 generations (Ice Lake 106/126, Tiger Lake 140/141,
   Rocket Lake 167, Granite Rapids 173) are not measured and keep AVX-512.
   Returns the model number if the rule applies, else 0. */
static unsigned int avx512_slower_than_avx2(void)
{
    unsigned int a, b, c, d, family, model;
    char vendor[13];

    __cpuid(0, a, b, c, d);
    memcpy(vendor, &b, 4);
    memcpy(vendor + 4, &d, 4);
    memcpy(vendor + 8, &c, 4);
    vendor[12] = 0;
    if (strcmp(vendor, "GenuineIntel") != 0)
        return 0;
    __cpuid(1, a, b, c, d);
    family = (a >> 8) & 0xf;
    model = (a >> 4) & 0xf;
    if (family == 6 || family == 15)
        model |= ((a >> 16) & 0xf) << 4;        /* extended model */
    if (family != 6)
        return 0;
    if (model == 85 || model == 143 || model == 207)
        return model;
    return 0;
}

static void set_note(const char *note)
{
#ifdef _WIN32
    _putenv_s("LASIEVE_CPU_PATH", note);
#else
    setenv("LASIEVE_CPU_PATH", note, 1);
#endif
    fprintf(stderr, "%s\n", note);
}

enum cpu_path { PATH_GENERIC, PATH_AVX2, PATH_AVX512 };
static const char *const path_name[] = { "generic", "avx2", "avx512" };

int main(int argc, char **argv)
{
    const char *want = "auto";
    const char *no512, *no2;
    char note[240], how[80];
    int i, j, best, use;
    unsigned int slow512;

    /* take out every --cpu=... (the last one wins) */
    for (i = j = 1; i < argc; i++) {
        if (strncmp(argv[i], "--cpu=", 6) == 0)
            want = argv[i] + 6;
        else
            argv[j++] = argv[i];
    }
    argc = j;
    argv[argc] = NULL;

    /* the best path this machine can run, and why not the ones above it */
    no512 = avx512_unavailable();
    no2 = avx2_unavailable();
    best = no512 == NULL ? PATH_AVX512 : no2 == NULL ? PATH_AVX2 : PATH_GENERIC;
    slow512 = best == PATH_AVX512 ? avx512_slower_than_avx2() : 0;

    if (strcasecmp(want, "generic") == 0) {
        use = PATH_GENERIC;
        snprintf(note, sizeof(note), "cpu path: generic (--cpu=generic)");
    }
    else if (strcasecmp(want, "avx2") == 0) {
        use = best >= PATH_AVX2 ? PATH_AVX2 : PATH_GENERIC;
        if (use == PATH_AVX2)
            snprintf(note, sizeof(note), "cpu path: avx2 (--cpu=avx2)");
        else
            snprintf(note, sizeof(note),
                     "cpu path: generic (--cpu=avx2 refused: %s)", no2);
    }
    else if (strcasecmp(want, "avx512") == 0) {
        use = best;
        if (use == PATH_AVX512)
            snprintf(note, sizeof(note), "cpu path: avx512 (--cpu=avx512)");
        else
            snprintf(note, sizeof(note),
                     "cpu path: %s (--cpu=avx512 refused: %s)", path_name[use], no512);
    }
    else {
        use = slow512 ? PATH_AVX2 : best;
        if (strcasecmp(want, "auto") == 0)
            snprintf(how, sizeof(how), "auto");
        else
            snprintf(how, sizeof(how), "unknown --cpu=%.30s, using auto", want);
        if (use == PATH_AVX512)
            snprintf(note, sizeof(note), "cpu path: avx512 (%s)", how);
        else if (slow512)
            snprintf(note, sizeof(note),
                     "cpu path: avx2 (%s: Intel model %u, where the avx512 copy runs slower)", how, slow512);
        else if (use == PATH_AVX2)
            snprintf(note, sizeof(note), "cpu path: avx2 (%s: %s)", how, no512);
        else
            snprintf(note, sizeof(note), "cpu path: generic (%s: %s)", how, no2);
    }
    set_note(note);

    switch (use) {
    case PATH_AVX512: return lasieve_main_avx512(argc, argv);
    case PATH_AVX2:   return lasieve_main_avx2(argc, argv);
    default:          return lasieve_main_generic(argc, argv);
    }
}
