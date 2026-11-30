#!/bin/bash
# One condor job: for each input RDF_/SPA_ ntuple, build the SPANet h5, predict, reconstruct, and copy the results to EOS.
# Arguments: <output EOS dir, /store/...> <input 1, /store/...> [<input 2> ...]
# Needs spanet_bundle.tar.gz (from makeSPANetBundle.sh) transferred into the job directory.
# Per input <name>.root it writes, to the output dir:
#   <name>_SPANet_pred.h5                    spanet.predict output
#   <name>_SPANet_reco.root                  Events_SPANet tree: SPANet jets, TIMBER indices, VLQ masses, classical and RJR masses
#   <name>_SPANet_reco_spanet_friend.root    tree "spanet", same events and order as the input: add it as a friend of Events_Nominal
# All EOS access is through xrootd (xrdcp to and from root://cmseos.fnal.gov/), never through the /eos FUSE mount.

outdir=$1; shift
echo "host: $(hostname)   output: $outdir   inputs: $#"
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1   # one core per job
tar --warning=no-unknown-keyword -xzf spanet_bundle.tar.gz && rm spanet_bundle.tar.gz
work=$PWD; run=$(cat RUN); failed=0

for in_path in "$@"; do
  name=$(basename "$in_path" .root)
  echo "=== $name"
  xrdcp -s "root://cmseos.fnal.gov/$in_path" "$work/$name.root" || { echo "FAILED xrdcp in: $name"; failed=1; continue; }
  if python3 TIMBER/SPANet/spanetPredict.py "$work/$name.root" SPANet "$run" "$work/out/${name}_SPANet" \
       --reco --reco-python python3; then
    if [ ! -e "$work/out/${name}_SPANet_pred.h5" ]; then echo "EMPTY (no events): $name"; rm -rf "$work/$name.root" "$work/out"; continue; fi
    for f in "$work/out/${name}_SPANet_pred.h5" "$work/out/${name}_SPANet_reco.root" "$work/out/${name}_SPANet_reco_spanet_friend.root"; do
      xrdcp -f -s "$f" "root://cmseos.fnal.gov/$outdir/$(basename "$f")" || { echo "FAILED xrdcp out: $f"; failed=1; }
    done
  else
    echo "FAILED spanetPredict: $name"; failed=1
  fi
  rm -rf "$work/$name.root" "$work/out"
done
echo "done, failed=$failed"
exit $failed
