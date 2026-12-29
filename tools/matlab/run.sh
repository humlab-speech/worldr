#!/bin/sh
# Regenerate tests/testthat/fixtures from MATLAB.
# Usage: VOXIT_REPO=... WAV_DIR=... tools/matlab/run.sh
# WAV_DIR holds the input wav files named in fixtures.m.
set -e
here=$(cd "$(dirname "$0")" && pwd)
matlab=${MATLAB:-/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab}
: "${VOXIT_REPO:?set VOXIT_REPO to a checkout of MillerLab-UCDavis/Voxit}" "${WAV_DIR:?set WAV_DIR}"
tmp=$(mktemp -d)
# -nodisplay: without it MATLAB hangs in the macOS event loop when started from a script
perl -e 'alarm shift; exec @ARGV; die $!' 1200 "$matlab" -nodisplay -nosplash -nodesktop -nojvm \
  -batch "addpath('$here'); fixtures('$VOXIT_REPO', '$WAV_DIR', '$tmp')" < /dev/null
Rscript "$here/pack.R" "$tmp" "$here/../../tests/testthat/fixtures"
rm -r "$tmp"
