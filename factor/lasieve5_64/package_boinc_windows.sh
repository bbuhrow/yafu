#!/bin/sh
# Lay out the Windows x86_64 sievers as BOINC app versions for update_versions.
# Runs in an MSYS2 shell on the build machine (or anywhere with sh and od).
#
# Usage: sh package_boinc_windows.sh [bindir [outdir]]
#   bindir  holds the combined gnfs-lasieve4I{14,15,16}e.exe (default boinc-win,
#           as written by build_boinc_windows.sh)
#   outdir  default <bindir>/apps
# Environment:
#   VERSION  app version (default 1.61)
#   APPS     "I:appname[=filebase] ..." (default: the five NFS@Home apps,
#            "14:lasieved 15:lasievee 15:lasievee_small=lasievee
#             16:lasieve5f 16:lasievef_small=lasieve5f").
#            filebase names the physical file (<filebase>_<VERSION>_windows_x86_64.exe);
#            it defaults to appname. The *_small apps ship the same file under
#            the same name as lasievee / lasieve5f, which update_versions
#            accepts because the copies in download/ are identical.
#
# Each app gets
#   <outdir>/<app>/<VERSION>/windows_x86_64/<filebase>_<VERSION>_windows_x86_64.exe
# and a version.xml that marks it as the main program (optional for a single
# file, which is the main program by default; the 1.60 deployment had none).
#
# Code signing: sign each file on the signing machine with the project's
# code-signing key and put the .sig next to the file before running
# update_versions.
set -e
BIN=${1:-boinc-win}
OUT=${2:-$BIN/apps}
VERSION=${VERSION:-1.61}
APPS=${APPS:-"14:lasieved 15:lasievee 15:lasievee_small=lasievee 16:lasieve5f 16:lasievef_small=lasieve5f"}
PLAT=windows_x86_64

md5() { if command -v md5sum >/dev/null; then md5sum < "$1" | cut -c1-32; else command md5 -q "$1"; fi; }
size() { wc -c < "$1" | tr -d ' '; }

for pair in $APPS; do
    I=${pair%%:*}; APP=${pair#*:}
    BASE=${APP#*=}; APP=${APP%%=*}        # "app=filebase", or just "app"
    SRC="$BIN/gnfs-lasieve4I${I}e.exe"
    [ -f "$SRC" ] || { echo "missing $SRC (run build_boinc_windows.sh)"; exit 1; }
    # a PE executable starts with the DOS header "MZ"
    [ "$(od -An -c -N2 "$SRC" | tr -d ' ')" = "MZ" ] ||
        { echo "$SRC is not a Windows executable"; exit 1; }
    F=${BASE}_${VERSION}_$PLAT.exe
    D="$OUT/$APP/$VERSION/$PLAT"
    mkdir -p "$D"
    cp "$SRC" "$D/$F"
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
