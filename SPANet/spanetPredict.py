import sys, os, subprocess, argparse

# Build the SPANet h5 from a TIMBER ntuple (signal, background or data), run spanet.predict on it, and optionally
# bring the predictions back into TIMBER with spanetVLQReco.py.
# Writes <prefix>.h5 (the inputs, from h5Builder.py), <prefix>_pred.h5 (the predictions) and, with --reco, <prefix>_reco.root.
#
#   python spanetPredict.py <ntuple.root or root:// URL> <SPANet dir> <run log dir> <output prefix>
#                           [--checkpoint CKPT] [--reco] [--reco-python PYTHON] [--trained-on]
#   <run log dir>   the trained run (has options.json and checkpoints/), absolute or relative to <SPANet dir>
#   --checkpoint    default <run log dir>/checkpoints/last.ckpt
#   --reco          also run spanetVLQReco.py (needs a python with ROOT, h5py and TIMBER; set it with --reco-python)
#   --trained-on    the ntuple is the run's training file: pass options.json so the summary uses only held-out events
#
# Run with a python that has uproot, h5py and SPANet installed. spanet.predict runs inside <SPANet dir>: the run's
# options.json gives the training and event files relative to it, and SPANet loads the training file to set up the model.

ap = argparse.ArgumentParser()
ap.add_argument("ntuple"); ap.add_argument("spanet_dir"); ap.add_argument("log_dir"); ap.add_argument("prefix")
ap.add_argument("--checkpoint"); ap.add_argument("--reco", action="store_true")
ap.add_argument("--reco-python", default=sys.executable); ap.add_argument("--trained-on", action="store_true")
a = ap.parse_args()

spanet_dir = os.path.abspath(a.spanet_dir)
log_dir = a.log_dir if os.path.isabs(a.log_dir) else os.path.join(spanet_dir, a.log_dir)
checkpoint = os.path.abspath(a.checkpoint) if a.checkpoint else os.path.join(log_dir, "checkpoints", "last.ckpt")
prefix = os.path.abspath(a.prefix)
ntuple = a.ntuple if a.ntuple.startswith("root://") else os.path.abspath(a.ntuple)
inputs_file, pred_file, reco_file = prefix + ".h5", prefix + "_pred.h5", prefix + "_reco.root"
os.makedirs(os.path.dirname(prefix), exist_ok=True)

here = os.path.dirname(os.path.abspath(__file__))
# Ntuples where no event passed the selection have no Events_Nominal tree (only Runs): nothing to do, no outputs
import uproot
with uproot.open(ntuple) as f:
    if "Events_Nominal" not in f or f["Events_Nominal"].num_entries == 0:
        print(f"No events in {ntuple}: nothing to do")
        sys.exit(0)
subprocess.run([sys.executable, os.path.join(here, "h5Builder.py"), ntuple, inputs_file], check=True)
subprocess.run([sys.executable, "-m", "spanet.predict", log_dir, pred_file, "-tf", inputs_file, "-ckpt", checkpoint],
               cwd=spanet_dir, check=True)
print("Wrote", inputs_file, "and", pred_file, flush=True)

if a.reco:
    timber_dir = os.path.dirname(here)  # spanetVLQReco.py runs from the TIMBER repo root
    env = dict(os.environ, TIMBERPATH=os.environ.get("TIMBERPATH", timber_dir + "/"))
    cmd = [a.reco_python, os.path.join(here, "spanetVLQReco.py"), ntuple, pred_file, reco_file]
    if a.trained_on:
        cmd.append(os.path.join(log_dir, "options.json"))
    subprocess.run(cmd, cwd=timber_dir, env=env, check=True)
