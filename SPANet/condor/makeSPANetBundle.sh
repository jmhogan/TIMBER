#!/bin/bash
# Pack what a SPANet condor job needs into one tarball (about 15 MB): the SPANet code, one trained model,
# the training h5 and event yaml it was trained with (spanet.predict reads them to set up the network),
# and the TIMBER scripts and C++ files for build -> predict -> reconstruct.
# Python, PyTorch, ROOT, h5py and uproot come from the LCG view on /cvmfs, so no environment is packed.
#
# Usage: SPANet/condor/makeSPANetBundle.sh <SPANet dir> <run dir, relative to the SPANet dir> <output tarball>
#   e.g. SPANet/condor/makeSPANetBundle.sh /uscms_data/d1/efreeber/SPANet local_output/nu_pxpypz_s1/version_0 spanet_bundle.tar.gz
# Run from the TIMBER repo root.
set -e
spanet_dir=$(cd "$1" && pwd); run=$2; out=$3
opts="$spanet_dir/$run/options.json"
[ -f "$opts" ] || { echo "no $opts"; exit 1; }
[ -f "$spanet_dir/$run/checkpoints/last.ckpt" ] || { echo "no $spanet_dir/$run/checkpoints/last.ckpt"; exit 1; }
event_file=$(python3 -c "import json; print(json.load(open('$opts'))['event_info_file'])")
training_file=$(python3 -c "import json; print(json.load(open('$opts'))['training_file'])")

stage=$(mktemp -d)
mkdir -p "$stage/SPANet/$run/checkpoints" "$stage/SPANet/$(dirname "$event_file")" "$stage/SPANet/$(dirname "$training_file")" \
         "$stage/TIMBER/SPANet" "$stage/TIMBER/TIMBER/Framework/include" "$stage/TIMBER/TIMBER/Framework/Tprime1lep"
cp -r "$spanet_dir/spanet" "$stage/SPANet/"
cp "$opts" "$stage/SPANet/$run/"
cp "$spanet_dir/$run/checkpoints/last.ckpt" "$stage/SPANet/$run/checkpoints/"
cp "$spanet_dir/$event_file" "$stage/SPANet/$event_file"
cp "$spanet_dir/$training_file" "$stage/SPANet/$training_file"
cp SPANet/h5Builder.py SPANet/spanetPredict.py SPANet/spanetVLQReco.py "$stage/TIMBER/SPANet/"
cp TIMBER/Framework/include/common.h "$stage/TIMBER/TIMBER/Framework/include/"
cp TIMBER/Framework/Tprime1lep/eventReco.cc TIMBER/Framework/Tprime1lep/StandardTT_fatjet_matching.cc \
   TIMBER/Framework/Tprime1lep/SPANet_functions.cc "$stage/TIMBER/TIMBER/Framework/Tprime1lep/"
echo "$run" > "$stage/RUN"
find "$stage" -name __pycache__ -prune -exec rm -rf {} +
COPYFILE_DISABLE=1 tar --no-xattrs -C "$stage" -czf "$out" SPANet TIMBER RUN   # COPYFILE_DISABLE: no macOS metadata in the tarball
rm -rf "$stage"
echo "Wrote $out ($(du -h "$out" | cut -f1)), model $run"
