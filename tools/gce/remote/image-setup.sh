#!/bin/bash
# image-setup.sh -- runs once, as root, on the temporary builder VM that
# gce-image.ps1 creates (passed as its startup-script).  Installs the
# toolchain and builds GMP + GMP-ECM into /usr/local; the builder's disk then
# becomes the yafu-env image.
#
# Progress lines start with "yafu-image:"; gce-image.ps1 follows them on the
# serial console.  The last line is YAFU-IMAGE-DONE or YAFU-IMAGE-FAILED.
#
# Portability: instances made from the image can land on any CPU of the same
# architecture, so nothing here is built with -march=native.  x86-64 GMP is a
# "fat" build (runtime CPU dispatch, full speed everywhere); arm64 GMP uses the
# generic aarch64 target.  yafu itself is built per instance by build-yafu.sh.

MARK=/var/lib/yafu-image-done
if [ -f "$MARK" ]; then echo "yafu-image: already built"; exit 0; fi

set -Eeuo pipefail
trap 'echo "YAFU-IMAGE-FAILED: line $LINENO: $BASH_COMMAND"' ERR

log() { echo "yafu-image: $*"; }
md()  { curl -sf -H 'Metadata-Flavor: Google' \
          "http://metadata.google.internal/computeMetadata/v1/instance/attributes/$1"; }

GMP_VER=$(md gmp-version || echo 6.3.0)
ECM_TAG=$(md ecm-tag || echo git-7.0.6)
SKIP_CHECKS=$(md skip-checks || echo 0)
MACH=$(uname -m)
case "$MACH" in
    x86_64)  TRIPLE=x86_64-pc-linux-gnu;      GMP_FAT=--enable-fat ;;
    aarch64) TRIPLE=aarch64-unknown-linux-gnu; GMP_FAT= ;;
    *) log "unsupported architecture $MACH"; false ;;
esac
NJ=$(nproc)
B=/root/yafu-build
mkdir -p "$B"

# run a build step with its output in $B/<name>.log; show the tail on failure
step() {
    local name=$1; shift
    if ! "$@" > "$B/$name.log" 2>&1; then
        log "$name failed; last lines of its log:"
        tail -n 40 "$B/$name.log" | sed 's/^/yafu-image:   /'
        return 1
    fi
}

log "start: $MACH, $NJ cpus, GMP $GMP_VER, GMP-ECM $ECM_TAG"

export DEBIAN_FRONTEND=noninteractive
log "waiting for cloud-init"
cloud-init status --wait > /dev/null 2>&1 || true
# instances from this image are short-lived: no background apt runs at boot
systemctl disable --now apt-daily.timer apt-daily-upgrade.timer unattended-upgrades > /dev/null 2>&1 || true

APT="apt-get -q -y -o DPkg::Lock::Timeout=900"
log "installing packages"
step apt-update  $APT update
step apt-install $APT install --no-install-recommends \
    build-essential gcc-14 g++-14 clang libomp-dev \
    m4 autoconf automake libtool pkg-config xsltproc docbook-xsl \
    git rsync curl ca-certificates xz-utils zlib1g-dev \
    python3 python3-numpy tmux htop gdb numactl
# perf is handy but optional (package names follow the kernel flavor)
$APT install --no-install-recommends linux-tools-common "linux-tools-$(uname -r)" \
    > "$B/apt-perf.log" 2>&1 || log "perf not installed (optional)"

log "building GMP $GMP_VER"
cd "$B"
curl -fsSL -o gmp.tar.xz "https://ftp.gnu.org/gnu/gmp/gmp-$GMP_VER.tar.xz" ||
    curl -fsSL -o gmp.tar.xz "https://gmplib.org/download/gmp/gmp-$GMP_VER.tar.xz"
tar xf gmp.tar.xz
cd "gmp-$GMP_VER"
step gmp-configure ./configure --prefix=/usr/local --build="$TRIPLE" $GMP_FAT
step gmp-make      make -j"$NJ"
if [ "$SKIP_CHECKS" != 1 ]; then log "checking GMP"; step gmp-check make -j"$NJ" check; fi
step gmp-install   make install
ldconfig

log "building GMP-ECM $ECM_TAG"
cd "$B"
step ecm-clone git clone -q https://gitlab.inria.fr/zimmerma/ecm.git
cd ecm
git -c advice.detachedHead=false checkout -q "$ECM_TAG"
step ecm-autoreconf autoreconf -i
step ecm-configure  ./configure --prefix=/usr/local --with-gmp=/usr/local --build="$TRIPLE"
step ecm-make       make -j"$NJ"
if [ "$SKIP_CHECKS" != 1 ]; then log "checking GMP-ECM"; step ecm-check make check; fi
step ecm-install    make install
ldconfig

log "gcc:   $(gcc --version | head -n1)"
log "clang: $(clang --version | head -n1)"
log "gmp:   $(grep -h '__GNU_MP_VERSION' /usr/local/include/gmp.h | head -n3 | awk '{print $3}' | paste -sd.)"
log "ecm:   $(/usr/local/bin/ecm -printconfig 2>/dev/null | head -n1 || echo installed)"

log "cleaning up"
cd /
rm -rf "$B"
apt-get clean
rm -f /root/.bash_history
journalctl --vacuum-time=1s > /dev/null 2>&1 || true

touch "$MARK"
sync
echo "YAFU-IMAGE-DONE"
