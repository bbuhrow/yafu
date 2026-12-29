#!/bin/sh
# Lay out the Linux x86_64 sievers as BOINC app versions for update_versions.
#
# Usage: sh package_boinc_linux.sh [bindir [outdir]]
#   bindir  holds the combined gnfs-lasieve4I{14,15,16}e (default boinc-linux,
#           as written by build_boinc_linux.sh)
#   outdir  default <bindir>/apps
# Environment:
#   VERSION  app version (default 1.60)
#   APPS     "I:appname[=filebase] ..." (default: the five NFS@Home apps,
#            "14:lasieved 15:lasievee 15:lasievee_small=lasievee
#             16:lasieve5f 16:lasievef_small=lasieve5f").
#            filebase names the physical file (<filebase>_<VERSION>_<platform>);
#            it defaults to appname. The *_small apps ship the same file under
#            the same name as lasievee / lasieve5f, which update_versions
#            accepts because the copies in download/ are identical.
#
# Each app gets
#   <outdir>/<app>/<VERSION>/x86_64-pc-linux-gnu/<app>_<VERSION>_x86_64-pc-linux-gnu
# and a version.xml that marks it as the main program.
#
# Code signing: sign each file on the signing machine with the project's
# code-signing key, e.g.
#   sign_executable <file> code_sign_private > <file>.sig
# and put the .sig next to the file before running update_versions.
set -e
BIN=${1:-boinc-linux}
OUT=${2:-$BIN/apps}
VERSION=${VERSION:-1.60}
APPS=${APPS:-"14:lasieved 15:lasievee 15:lasievee_small=lasievee 16:lasieve5f 16:lasievef_small=lasieve5f"}
PLAT=x86_64-pc-linux-gnu

md5() { if command -v md5sum >/dev/null; then md5sum < "$1" | cut -c1-32; else command md5 -q "$1"; fi; }
size() { wc -c < "$1" | tr -d ' '; }

for pair in $APPS; do
    I=${pair%%:*}; APP=${pair#*:}
    BASE=${APP#*=}; APP=${APP%%=*}        # "app=filebase", or just "app"
    SRC="$BIN/gnfs-lasieve4I${I}e"
    [ -f "$SRC" ] || { echo "missing $SRC (run build_boinc_linux.sh)"; exit 1; }
    # an x86-64 ELF executable (bytes 1-3 "ELF", byte 5 class 2 = 64-bit)
    [ "$(od -An -c -N4 "$SRC" | tr -d ' ')" = "177ELF" ] &&
    [ "$(od -An -tu1 -j4 -N1 "$SRC" | tr -d ' ')" = 2 ] ||
        { echo "$SRC is not a 64-bit ELF executable"; exit 1; }
    F=${BASE}_${VERSION}_$PLAT
    D="$OUT/$APP/$VERSION/$PLAT"
    mkdir -p "$D"
    cp "$SRC" "$D/$F"
    chmod 755 "$D/$F"
    # Optional for a single file (it is the main program by default; the
    # 1.60 deployment had none), but harmless and explicit.
    cat > "$D/version.xml" <<EOF
<version>
    <file>
        <physical_name>$F</physical_name>
        <main_program/>
    </file>
</version>
EOF
    echo "$APP $VERSION (I${I}e): $F  md5 $(md5 "$SRC")  $(size "$SRC") bytes"
done
echo "Packaged in $OUT. Each file still needs a .sig (see the comments above)."
