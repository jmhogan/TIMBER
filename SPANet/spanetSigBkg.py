import sys, os, json, argparse
import numpy as np, uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Signal vs background for every VLQ mass method in spanetVLQReco.py outputs (Events_SPANet trees):
# SPANet (spa_), classical TBprimeReco (reco_) and RestFrames (R_), plus SPANet's own scores.
# For each method: fraction of events with a mass, fraction with the mass within 20% of M, for signal and background.
# Signal events SPANet trained on are removed by run/lumi/event: give the SPA_ training ntuple and the run's options.json.
# Events are weighted by the sign of genWeight (amcatnlo signal has negative weights); background is one sample, not
# normalized to a cross section, so only shapes and per-sample efficiencies are meaningful.
#
#   python spanetSigBkg.py --sig sig_reco.root --bkg ttbar_reco.root [more bkg ...] \
#       --train SPA_...root <log dir>/options.json --mass 1700 --out <dir>

ap = argparse.ArgumentParser()
ap.add_argument("--sig", required=True)
ap.add_argument("--bkg", required=True, nargs="+")
ap.add_argument("--train", nargs=2, metavar=("SPA_NTUPLE", "OPTIONS_JSON"))
ap.add_argument("--mass", type=float, default=1700)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
M = a.mass

def load(files):
    parts = [uproot.open(f)["Events_SPANet"].arrays(library="np") for f in files]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0] if all(k in p for p in parts)}

sig, bkg = load([a.sig]), load(a.bkg)
keep = np.ones(len(sig["spa_VLQ1_jet"]), bool)
if a.train:
    t = uproot.open(a.train[0])["Events_Nominal"].arrays(["run", "luminosityBlock", "event"], library="np")
    n = len(t["event"])
    opt = json.load(open(a.train[1]))
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(n) if opt["dataset_randomization"] > 0 else np.arange(n)
    trained = order[:int(round(opt["dataset_limit"] * opt["train_validation_split"] * n))]
    trained_ids = set(zip(t["run"][trained], t["luminosityBlock"][trained], t["event"][trained]))
    keep = np.array([k not in trained_ids for k in zip(sig["run"], sig["luminosityBlock"], sig["event"])])
    print(f"Signal: {len(keep)} events, {np.sum(~keep)} were in SPANet training and are removed")
sig = {k: v[keep] for k, v in sig.items()}
w = {"signal": np.sign(sig.get("genWeight", np.ones(len(keep)))), "ttbar": np.sign(bkg.get("genWeight", np.ones(1)))}
if "genWeight" not in bkg:
    w["ttbar"] = np.ones(len(bkg["spa_VLQ1_jet"]))
samples = {"signal": sig, "ttbar": bkg}

methods = {"SPANet": ("spa_VLQ1_mass", "spa_VLQ2_mass"), "classical": ("reco_VLQ1_mass", "reco_VLQ2_mass"),
           "RJR": ("R_VLQ1_Mass", "R_VLQ2_Mass")}
methods = {k: v for k, v in methods.items() if all(c in sig and c in bkg for c in v)}
# Average of the two VLQ masses, (VLQ1 + VLQ2) / 2, where the method gives both (-1 otherwise)
for m, (c1, c2) in methods.items():
    for d in samples.values():
        d[f"avg_{m}"] = np.where((d[c1] > 0) & (d[c2] > 0), 0.5 * (d[c1] + d[c2]), -1)
methods = {m: (c1, c2, f"avg_{m}") for m, (c1, c2) in methods.items()}
NAMES = ("VLQ1", "VLQ2", "(VLQ1+VLQ2)/2", "both")

def frac(sel, wt):
    return np.sum(wt[sel]) / np.sum(wt)

rows = []
print(f"\n{'method':10s} {'mass':14s} {'':8s} {'found':>7s} {'in window':>10s}   window = |m - {M:.0f}| < 20%; both = VLQ1 and VLQ2 in it")
for m, cols in methods.items():
    for j, c in enumerate(cols + ("both",)):
        for s, d in samples.items():
            if c == "both":
                x1, x2 = d[cols[0]], d[cols[1]]
                found, win = (x1 > 0) & (x2 > 0), (np.abs(x1 - M) < 0.2 * M) & (np.abs(x2 - M) < 0.2 * M)
            else:
                found, win = d[c] > 0, np.abs(d[c] - M) < 0.2 * M
            name = NAMES[j]
            rows.append((m, name, s, float(frac(found, w[s])), float(frac(win, w[s]))))
            print(f"{m:10s} {name:14s} {s:8s} {rows[-1][3]:7.3f} {rows[-1][4]:10.3f}")
json.dump(rows, open(os.path.join(a.out, "window_efficiencies.json"), "w"), indent=1)

# SPANet scores as discriminants: area under the ROC curve (0.5 = no separation)
def auc(xs, ws, xb, wb):
    # P(score_sig > score_bkg) + P(equal) / 2, weighted; ties (e.g. many scores of exactly 1) count half
    vals, inv = np.unique(np.concatenate([xs, xb]), return_inverse=True)
    hs = np.bincount(inv[:len(xs)], ws, len(vals)); hb = np.bincount(inv[len(xs):], wb, len(vals))
    return np.sum(hs * (np.cumsum(hb) - hb / 2)) / (hs.sum() * hb.sum())
print("\nSPANet scores, ROC AUC signal vs ttbar:")
for c in ("spa_VLQ1_detection", "spa_VLQ2_detection", "spa_VLQ1_assignment", "spa_VLQ2_assignment", "spa_signal_prob"):
    print(f"  {c:22s} {auc(sig[c], w['signal'], bkg[c], w['ttbar']):.3f}")

# Mass shapes: one row per method, VLQ1, VLQ2 and their average; signal solid blue, ttbar dashed orange, each normalized to unit area
style = {"signal": dict(color="#2a78d6", linestyle="-"), "ttbar": dict(color="#eb6834", linestyle="--")}
bins = np.linspace(0, 3400, 35)
fig, axes = plt.subplots(len(methods), 3, figsize=(15, 2.9 * len(methods)), sharex=True, squeeze=False)
for i, (m, cols) in enumerate(methods.items()):
    for j, c in enumerate(cols):
        ax = axes[i, j]
        for s, d in samples.items():
            ok = d[c] > 0
            mean = np.average(d[c][ok], weights=w[s][ok])  # average of the masses found (all of them, not only 0-3400)
            print(f"mean {m} {NAMES[j]} {s}: {mean:.0f} GeV")
            ax.hist(d[c][ok], bins=bins, weights=w[s][ok], density=True, histtype="step", linewidth=2,
                    label=f"{s}: mean {mean:.0f} GeV", **style[s])
        ax.axvspan(0.8 * M, 1.2 * M, color="#8a8a85", alpha=0.12, linewidth=0)
        ax.set_title(f"{m}: {NAMES[j]}", fontsize=13, loc="left")
        ax.tick_params(labelsize=11)
        ax.set_yticks([])
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
for ax in axes[-1]:
    ax.set_xlabel("mass [GeV]", fontsize=12)
for ax in axes.flat:
    ax.legend(frameon=False, fontsize=10.5, loc="upper right")
fig.suptitle(f"Reconstructed VLQ mass: T'T' signal (M = {M:.0f} GeV) vs ttbar   (each curve unit area; gray band = {M:.0f} GeV ± 20%)", fontsize=13)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(a.out, f"mass_shapes_sig_vs_ttbar.{ext}"), dpi=200, bbox_inches="tight")
print("\nWrote", os.path.join(a.out, "mass_shapes_sig_vs_ttbar.png"))
