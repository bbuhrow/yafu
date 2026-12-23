# Linux x86_64 BOINC sievers

How to build `gnfs-lasieve4I14e`, `gnfs-lasieve4I15e` and `gnfs-lasieve4I16e`
for NFS@Home's `x86_64-pc-linux-gnu` platform.

As on Windows, each executable holds three complete copies of the siever:
one built for plain x86-64, one for x86-64-v3 with the AVX2 code paths
(`AVX2_ALL=1`), one for x86-64-v4 with the AVX-512 code paths. A small
dispatcher picks the best one the CPU can run at startup.
`build_boinc_linux.sh` does all of this; its header comment explains how the
copies are combined.

The build runs on **CentOS 7 (glibc 2.17) with GCC 11**, in the
`quay.io/pypa/manylinux2014_x86_64` container. A Linux executable runs only on
a glibc at least as new as the one it was linked against. The compiler is a
separate matter: devtoolset-11 is a modern GCC that still links against
CentOS 7's glibc. So one old build system gives both the old-glibc baseline
and the AVX-512 code.

## 1. Why glibc 2.17

### The app this replaces

`lasieve5f` 1.11 for `x86_64-pc-linux-gnu` needs glibc 2.4. `objdump -T` shows
nothing newer than `GLIBC_2.4` (`__stack_chk_fail`); everything else is 2.2.5
to 2.3.4. It also needs `libgcc_s.so.1` from GCC 4.2 or later (`GCC_4.2.0`,
`_Unwind_GetIPInfo`). It links libstdc++ and GMP statically. It was evidently
built on something like CentOS 5.

The AVX-512 copy needs GCC 5 or later, and that rules out keeping glibc 2.4 or
2.5: the CentOS 5 toolchain (manylinux1) stops at GCC 4.8. The options were:

| Build image | glibc floor | GCC | AVX-512 copy |
|---|---|---|---|
| manylinux1 (CentOS 5) | 2.5 | 4.8 | no |
| manylinux2010 (CentOS 6) | 2.12 | 8 | yes |
| **manylinux2014 (CentOS 7)** | **2.17** | 10, or 11 from devtoolset-11 | **yes** |
| manylinux_2_28 (AlmaLinux 8) | 2.28 | 14 | yes |

### Which glibc NFS@Home's Linux hosts have

Survey of 2026-11-05 on the project database. BOINC clients report the glibc
version in `host.os_version` (for example `Ubuntu 24.04 [6.8.0|libc 2.39]`).
Active means an RPC in the last 30 days.

```sql
SELECT SUBSTRING_INDEX(SUBSTRING_INDEX(os_version,'libc ',-1),' ',1) AS libc, COUNT(*)
FROM host
WHERE os_name LIKE '%Linux%' AND os_version LIKE '%libc%'
  AND rpc_time > UNIX_TIMESTAMP()-30*86400
GROUP BY libc ORDER BY libc+0, libc;
```

The query leaves a trailing `]` or `.` on some versions; those rows are merged
here. 2,031 active Linux hosts reported a glibc version:

| glibc | Hosts | | glibc | Hosts |
|---|---|---|---|---|
| 2.17 | 6 | | 2.36 | 72 |
| 2.27 | 6 | | 2.38 | 6 |
| 2.28 | 5 | | **2.39** | **1136** |
| 2.30 | 2 | | 2.40 | 19 |
| 2.31 | 70 | | 2.41 | 211 |
| 2.32 | 2 | | 2.42 | 58 |
| 2.33 | 3 | | 2.43 | 222 |
| 2.34 | 9 | | 2.44 | 116 |
| 2.35 | 87 | | (unparsed) | 1 |

Older clients don't report the glibc version. Seven active hosts didn't:

```sql
SELECT os_name, os_version, COUNT(*) n
FROM host
WHERE os_name LIKE '%Linux%' AND os_version NOT LIKE '%libc%'
  AND rpc_time > UNIX_TIMESTAMP()-30*86400
GROUP BY os_name, os_version ORDER BY n DESC;
```

| Host | glibc of that distribution |
|---|---|
| Debian 13 (trixie), 2 hosts | 2.41 |
| Fedora 31 (kernel 5.8.18) | 2.30 |
| Debian 9 (kernel 4.9.0) | 2.24 |
| openSUSE Leap 15.1 | 2.26 |
| unknown distribution, kernel 6.0 | at least 2.30, judging by the kernel's age |
| Alpine Linux edge | none: Alpine uses musl |

Conclusions:

- **No active host has a glibc older than 2.17.** A CentOS 6 build
  (manylinux2010, 2.12) would gain nothing.
- **The six 2.17 hosts are CentOS 7, RHEL 7 or Rocks 7.0** (which is
  CentOS 7). Building on CentOS 7 keeps them.
- **manylinux_2_28 would drop 12 hosts** (the six on 2.17 and the six on 2.27,
  Ubuntu 18.04), about 0.6%. CentOS 7 costs nothing extra, so it was chosen.
- **Alpine (musl) doesn't change.** 1.11 needs glibc too, so it runs there only
  with a glibc compatibility layer. A fully static build would run on musl;
  one host doesn't justify it.

To repeat the survey before a later release, run the two queries again. If
nothing older than 2.28 is left, moving to manylinux_2_28 would bring a
current toolchain.

## 2. Build container

Any x86_64 machine that runs containers will do. The release was built on
NRP Nautilus in a CPU-only pod:

```yaml
apiVersion: v1
kind: Pod
metadata:
  name: lasieve-linux-build
spec:
  restartPolicy: Never
  containers:
  - name: main
    image: quay.io/pypa/manylinux2014_x86_64
    command: ["sleep", "infinity"]
    resources:
      requests: {cpu: "8", memory: "8Gi"}
      limits:   {cpu: "8", memory: "8Gi"}
    volumeMounts:
    - {mountPath: /scratch, name: scratch}
  volumes:
  - name: scratch
    emptyDir: {sizeLimit: 20Gi}
```

Build on the pod's local disk (`/scratch` here), not on a network volume.

The image is CentOS 7.9 with glibc 2.17 and GCC 10.2 (devtoolset-10). GCC 10
doesn't know `-march=x86-64-v4`, which arrived in GCC 11. Install GCC 11.2
from CentOS 7's SCLo repository, which the image already points at
`vault.centos.org`:

```sh
yum -y install devtoolset-11-gcc devtoolset-11-gcc-c++ devtoolset-11-binutils \
    devtoolset-11-make autoconf automake libtool pkgconfig
source /opt/rh/devtoolset-11/enable     # in every shell that builds
gcc --version                           # 11.2.1
```

The image also carries current autoconf (2.73), automake (1.19) and libtool
(2.6), which come first in `PATH` and are what BOINC's `_autosetup` used.
`build_boinc_linux.sh` refuses to run with a GCC older than 11.

## 3. GMP and the BOINC libraries

Both are built in the same container, with the same compiler, for
`-march=x86-64`. The BOINC libraries run before the dispatcher has chosen a
copy, so they must not use anything beyond baseline x86-64.

```sh
source /opt/rh/devtoolset-11/enable
P=/scratch/deps                          # any directory
F="-O2 -march=x86-64 -mtune=generic"

# GMP 6.3.0, static and fat
# sha256 a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898
tar xJf gmp-6.3.0.tar.xz
mkdir -p build/gmp && cd build/gmp
../../gmp-6.3.0/configure --prefix=$P \
    --build=x86_64-pc-linux-gnu --host=x86_64-pc-linux-gnu \
    --disable-shared --enable-static --enable-fat CFLAGS="$F"
make -j8 && make check && make install
cd ../..

# BOINC libboinc.a and libboinc_api.a, commit 55a5644402 (as for the Mac release)
B=55a5644402767961451bf5ff08dd30645f3b642d
curl -sSL -o boinc.tar.gz https://codeload.github.com/BOINC/boinc/tar.gz/$B
tar xzf boinc.tar.gz
(cd boinc-$B && ./_autosetup)
mkdir -p build/boinc && cd build/boinc
../../boinc-$B/configure --prefix=$P \
    --disable-server --disable-client --disable-manager \
    --disable-shared --enable-static CFLAGS="$F" CXXFLAGS="$F"
(cd lib && make -j8 libboinc.a && make install)
(cd api && make -j8 libboinc_api.a && make install)
```

- `--enable-fat` makes GMP pick its CPU-specific code at run time, as on
  Windows and macOS. Give `--build`/`--host` explicitly; otherwise
  `config.guess` names the build machine's CPU.
- GMP's `make check` passed all 177 tests.

## 4. Build the sievers

Copy this directory and yafu's top-level `include/` into the container, keeping
their relative layout (the Makefile uses `-I../../include`). Then, from this
directory:

```sh
source /opt/rh/devtoolset-11/enable
GMP_PREFIX=/scratch/deps BOINC_PREFIX=/scratch/deps sh build_boinc_linux.sh
```

It takes under a minute on 8 cores. `JOBS` sets the parallelism (default
`nproc`). The optional argument is the output directory, which defaults to
`boinc-linux/` (gitignored):

| Output | What it is |
|---|---|
| `boinc-linux/gnfs-lasieve4I{14,15,16}e` | the combined executables; **these are what get deployed** |
| `boinc-linux/generic/`, `boinc-linux/avx2/`, `boinc-linux/avx512/` | single-flavour builds, for testing and comparison |
| `boinc-linux/build/` | the build trees, with unstripped executables |

The script ends by checking what each executable needs from the system. It
fails if one needs a glibc newer than `GLIBC_MAX` (default 2.17), loads any
shared library other than libc, libm, libpthread and the dynamic loader, or
imports any libstdc++ or libgcc symbol. To check by hand:

```sh
objdump -T gnfs-lasieve4I14e | grep -o 'GLIBC_[0-9.]*' | sort -uV | tail -1
objdump -p gnfs-lasieve4I14e | grep NEEDED
```

As with the other platforms, **don't run `make clean` in this directory**. It
deletes the prebuilt Linux binaries that are tracked in git. The script builds
each flavour in its own copy of the sources.

## 5. What the executables need at run time

- **glibc 2.17 or later.** The newest symbol version they actually use is
  `GLIBC_2.15`. `file` reports "for GNU/Linux 2.6.32", the minimum kernel
  CentOS 7's glibc was built for.
- **Shared libraries:** only `libc.so.6`, `libm.so.6`, `libpthread.so.0` and
  `ld-linux-x86-64.so.2`. GMP and BOINC are linked statically, and so are
  libstdc++ and libgcc (`-static-libstdc++ -static-libgcc`). Unlike 1.11,
  they don't need `libgcc_s.so.1`.
- **Any x86-64 CPU.** The AVX-512 copy runs only when the CPU has AVX-512
  F/BW/CD/DQ/VL and the rest of x86-64-v4, *and* the kernel saves the AVX-512
  registers (`XCR0`). Upstream Linux has done so since 3.15. Otherwise the
  AVX2 copy runs when the CPU has x86-64-v3 (AVX2, BMI1/2, FMA, LZCNT,
  MOVBE, F16C) and the kernel saves the AVX registers; otherwise the
  generic copy.
- **Not musl.** Alpine and other musl systems need a glibc compatibility
  layer, as they did for 1.11.

The `--cpu=auto|generic|avx2|avx512` option works as on Windows; see
`BOINC_WINDOWS.md`, section 5. The dispatcher prints its choice ("cpu path:
...") on stderr.

## 6. Checking a build

Standalone, outside BOINC, as on the other platforms:

```sh
mkdir t && cd t
cp ../nfs512_15300k_I14.job input_data
../boinc-linux/gnfs-lasieve4I14e -a -f 15300000 -c 200
wc -l output_data      # 539 relations
md5sum output_data     # 534e21a7169b402e2b35199075a7a633
```

Results for this release, on three machines:

| Machine | Executable | I14 `nfs512`, `-c 200` |
|---|---|---|
| AMD EPYC 7713 (Zen 3, no AVX-512), CentOS 7.9, glibc 2.17 | `generic/` | 539, `534e21a7…`, 36 s |
| | combined, `--cpu=auto` (→ generic, "CPU lacks AVX-512") | 539, `534e21a7…`, 36 s |
| | combined, `--cpu=avx512` (refused → generic) | 539, `534e21a7…`, 36 s |
| Intel Xeon Gold 6230 (Cascade Lake), Ubuntu 24.04, glibc 2.39 | `generic/` | 539, `534e21a7…`, 55 s |
| | `avx512/` | 539, `534e21a7…`, 45 s |
| | combined, `--cpu=auto` (→ avx512) | 539, `534e21a7…`, 45 s |
| | combined, `--cpu=generic` | 539, `534e21a7…`, 55 s |
| Intel Xeon E5-2640 v2 (Ivy Bridge: AVX, no AVX2), Rocks 7.0 = CentOS 7.4, glibc 2.17, kernel 3.10.0-693 | `generic/` | 539, `534e21a7…`, 60 s |
| | combined, `--cpu=auto` (→ generic, "CPU lacks FMA/MOVBE/POPCNT/AVX/F16C") | 539, `534e21a7…`, 59 s |
| | combined, `--cpu=avx512` (refused → generic) | 539, `534e21a7…`, 59 s |
| | combined, `--cpu=generic` | 539, `534e21a7…`, 59 s |

`534e21a7169b402e2b35199075a7a633` is also what the Windows and Intel macOS
builds write. The EPYC run was in the build container itself. The Rocks 7
machine (kepler.fullerton.edu) is a real host of the oldest kind in the
survey: its `ldd` lists only libpthread, libm and libc from the system.

On the Xeon Gold, I15 and I16 were also run with the combined executable in
both modes:

- I15 SNFS job, `-r -f 100000000 -c 30`: 69 relations each, the same (a,b)
  pairs, and identical after sorting each relation's prime lists. The raw
  files differ, because the AVX-512 code writes the large primes in a
  different order (see `BOINC_WINDOWS.md`, section 6).
- I16 `nfs631` job, `-a -f 50000000 -c 20`: 38 relations each,
  byte-identical.

On the Rocks 7 machine the same two jobs (generic path) wrote files
byte-identical to the Xeon Gold's generic runs.

**Check the instruction set** with the `objdump` scan in `BOINC_WINDOWS.md`,
section 6, on `boinc-linux/build/generic/gnfs-lasieve4I16e`. The Linux generic
copy prints nothing at all; it doesn't have the libstdc++ `movddup`s that the
MSYS2 build has. Run it on the single-flavour build, not the combined one.
Only global symbols get the `avx2_` / `avx512_` prefix, so in the combined
executable the AVX2 and AVX-512 copies' `static` functions (`find_triples`,
`tecm_*`, `mpqs3_*`, …) keep their names and show up in the scan. That's expected: calls to static
functions were resolved inside each copy's partial link.

**Floating-point mode.** The single-flavour executables are linked with
`-Ofast`, so they start with flush-to-zero set (`crtfastmath.o`). The
combined executable is linked without it, as on Windows. Its output is the
same in every test above.

## 7. Packaging and deploying for NFS@Home

The sievers go out under the same app names and version on every platform.
NFS@Home has **five** lattice-siever apps, two of which ship the same file as
another under the same physical name (1.60 and 1.61 were both deployed this
way; `update_versions` accepts the second copy because the file in
`download/` is identical):

| Executable | App | File (version 1.61) |
|---|---|---|
| `gnfs-lasieve4I14e` | `lasieved` | `lasieved_1.61_x86_64-pc-linux-gnu` |
| `gnfs-lasieve4I15e` | `lasievee` | `lasievee_1.61_x86_64-pc-linux-gnu` |
| `gnfs-lasieve4I15e` | `lasievee_small` | the same `lasievee_1.61_x86_64-pc-linux-gnu` |
| `gnfs-lasieve4I16e` | `lasieve5f` | `lasieve5f_1.61_x86_64-pc-linux-gnu` |
| `gnfs-lasieve4I16e` | `lasievef_small` | the same `lasieve5f_1.61_x86_64-pc-linux-gnu` |

```sh
VERSION=1.61 sh package_boinc_linux.sh [bindir [outdir]]   # APPS=... to change the set
```

This writes `<outdir>/<app>/1.61/x86_64-pc-linux-gnu/` (default
`boinc-linux/apps/`) for all five apps, each holding the file and a
`version.xml` that marks it as the main program. The `version.xml` is
optional when a version has a single file, which is the main program by
default (the 1.60 deployment had none), but it is harmless. There's no plan
class: the one executable serves every x86_64 Linux host.

**Deploying.** Copy the `apps/` tree into the project's `apps/` on the
server, then register it from the project directory:

```sh
COPYFILE_DISABLE=1 tar cf - -C boinc-linux/apps . | ssh boincadm@escatter11 'cd ~/projects/nfs/apps && tar xpf -'
ssh boincadm@escatter11 'cd ~/projects/nfs/apps && find . -name "._*" -type f -print -delete'
ssh boincadm@escatter11 'cd ~/projects/nfs && bin/update_versions --noconfirm && touch reread_db'
```

Things learned deploying 1.61 (2026-12-23):

- **AppleDouble files.** `tar` on macOS adds a `._name` entry beside every
  file *and every directory* it archives, so they land in `apps/` at every
  level (`apps/<app>/._1.61` as well as `._version.xml` inside). They would
  be taken for extra version files or versions, so delete all of them (the
  `find ... -delete` above, over the whole tree) before `update_versions`.
  Deploying 1.61 missed the per-app `._1.61` entries at first because the
  filter looked only inside the version directories. `COPYFILE_DISABLE=1`
  in front of `tar` on the Mac keeps them out of the archive altogether.
- **`update_versions`** prints one `App version added successfully; ID=n` per
  app and platform it adds (15 lines for five apps on three platforms) and
  copies each distinct file into `download/`; it skips directories it has
  seen and anything it can't interpret (`old is not a version number`, or the
  `buda` docker wrapper's `No file was marked as the main program`). Without
  `--noconfirm` it asks before each addition.
- **The feeder must reread the database** before the scheduler hands out the
  new versions: `touch reread_db` in the project directory. The feeder
  removes the file within seconds and reprints its `have apps for ...`
  summary in `log_<host>/feeder.log`. (`bin/stop; bin/start` also works.)
- **Checking.** The deployed versions per app and platform are on the
  project's `apps.php` page (log in, then click through each app). The
  `boincadm` account has no direct database access, so the `update_versions`
  output and `ls download/*_1.61_*` are the command-line evidence.
- **Test runs must pass `-a` or `-r`.** The BOINC `main` appends
  `-R -o output_data input_data` to whatever it is given, and with no side
  option the siever exits 1 after 0.3 s with `Please use -a or -r` in
  `stderr.txt`, while stdout shows only `Resuming with -f 0 -c 1` and an empty
  `output_data` is still created. A check that only looks for the output
  file would call that a pass.

**BOINC code signing.** Sign each file with the project's code-signing key
and put the `.sig` next to it:

```sh
crypt_prog -sign lasieve5f_1.60_x86_64-pc-linux-gnu code_sign_private \
    > lasieve5f_1.60_x86_64-pc-linux-gnu.sig
```

The project's `code_sign_private` has CRLF line endings, which a stock BOINC
`crypt_prog` or `sign_executable` rejects ("can't parse key"). Use one built
with the CRLF fix to `lib/crypt.cpp` (`boinc-crlf-key.patch`). The output is
the same as `sign_executable`'s. RSA signatures are deterministic, so
re-signing a Mac 1.60 file this way reproduces its `.sig` byte for byte.
To check a signature against the public key:

```sh
crypt_prog -verify <file> <file>.sig code_sign_public   # "signature is valid"
```

Put each `.sig` next to its file before the copy above; `update_versions`
reads it from `apps/` (nothing else is needed, and `download/` holds no
`.sig` files).
