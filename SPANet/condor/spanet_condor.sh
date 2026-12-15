#!/bin/bash
# One condor job: for each input RDF_/SPA_ ntuple, build the SPANet h5, predict, reconstruct, and copy the result to EOS.
# Arguments: <output EOS dir, /store/...> <input 1, /store/...> [<input 2> ...]
# Needs spanet_bundle.tar.gz (from makeSPANetBundle.sh) transferred into the job directory.
# Per input <name>.root it writes <name>_SPANet_reco.root to the output dir: tree Events_SPANet with SPANet's jets
# (slots and TIMBER indices), probabilities incl. all decay-mode classes, neutrino, VLQ masses, classical and RJR masses.
# It has the same events in the same order as the input, so it can be added as a friend of Events_Nominal.
# The predictions h5 and the spanet friend tree are intermediate files and are not kept.
# All EOS access is through xrootd (xrdcp to and from root://cmseos.fnal.gov/), never through the /eos FUSE mount.
# Every log line about an input starts with [<name>], in both the .out and .err files.

outdir=$1; shift
echo "host: $(hostname)   output: $outdir   inputs: $#"
echo "inputs: $*" >&2
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1   # one core per job
export PYTHONUNBUFFERED=1                     # log lines appear as they happen (condor_tail)
tar --warning=no-unknown-keyword -xzf spanet_bundle.tar.gz && rm spanet_bundle.tar.gz
work=$PWD; run=$(cat RUN); failed=()

for in_path in "$@"; do
  name=$(basename "$in_path" .root)
  echo "=== [$name] start $(date +%T)"; echo "=== [$name] start $(date +%T)" >&2
  if ! xrdcp -s "root://cmseos.fnal.gov/$in_path" "$work/$name.root"; then
    echo "[$name] FAILED xrdcp in" | tee /dev/stderr; failed+=("$name"); continue
  fi
  # stdout and stderr of the python steps, each line prefixed with the sample name
  python3 TIMBER/SPANet/spanetPredict.py "$work/$name.root" SPANet "$run" "$work/out/${name}_SPANet" \
      --reco --reco-python python3 > >(sed -u "s/^/[$name] /") 2> >(sed -u "s/^/[$name] /" >&2)
  status=$?
  reco="$work/out/${name}_SPANet_reco.root"
  if [ $status -ne 0 ]; then
    echo "[$name] FAILED spanetPredict (exit $status)" | tee /dev/stderr; failed+=("$name")
  elif [ ! -e "$work/out/${name}_SPANet.h5" ]; then
    echo "[$name] EMPTY (no events): nothing to copy"
  elif ! xrdcp -f -s "$reco" "root://cmseos.fnal.gov/$outdir/$(basename "$reco")"; then
    echo "[$name] FAILED xrdcp out" | tee /dev/stderr; failed+=("$name")
  else
    echo "[$name] done $(date +%T)"
  fi
  rm -rf "$work/$name.root" "$work/out"
done

if [ ${#failed[@]} -eq 0 ]; then
  echo "all inputs done"
  exit 0
fi
echo "FAILED inputs (${#failed[@]}): ${failed[*]}" | tee /dev/stderr
exit 1
