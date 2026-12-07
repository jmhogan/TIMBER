import sys, os, json, argparse
import numpy as np
import ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 1D histograms of SPANet outputs for signal vs background, read the way analysis code should read them:
# open the TIMBER ntuple's Events_Nominal and add the reco file's Events_SPANet tree as a friend (same events, same order).
#   - SPANet's decay mode (highest-probability class), as a fraction of events per class
#   - SPANet's signal score
# Signal events SPANet trained on are removed (run/lumi/event) when --train is given. Events are weighted by the sign of
# genWeight (amcatnlo signal has negative weights); each sample is normalized to unit area.
#
#   python spanetHistograms.py --sig <RDF signal ntuple> <its _SPANet_reco.root> --bkg <RDF ttbar ntuple> <its _SPANet_reco.root> \
#       --out <dir> [--label "model name"] [--train SPA_ntuple options.json]

ap = argparse.ArgumentParser()
ap.add_argument("--sig", nargs=2, required=True, metavar=("NTUPLE", "RECO"))
ap.add_argument("--bkg", nargs=2, required=True, metavar=("NTUPLE", "RECO"))
ap.add_argument("--train", nargs=2, metavar=("SPA_NTUPLE", "OPTIONS_JSON"))
ap.add_argument("--label", default="")
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

DECAY_CODES = [101, 105, 106, 1002, 1003, 1004, 1005, 1006]
FINAL = {1: "bWbW", 2: "tZtZ", 3: "tHtH", 4: "tZtH", 5: "tZbW", 6: "tHbW"}
COLS = ["spa_decay_mode", "spa_signal_prob", "genWeight", "run", "luminosityBlock", "event"]

def load(ntuple, reco):
    # Same friend recipe as spanetVLQReco.py: TIMBER's multithreaded Snapshot marks the tree "entries reshuffled",
    # and ROOT then refuses friends; the reco tree was written in the ntuple's stored order, so they line up.
    f = ROOT.TFile.Open(ntuple)
    t = f.Get("Events_Nominal")
    t.ResetBit(ROOT.TTree.kEntriesReshuffled)
    t.AddFriend("Events_SPANet", reco)
    d = ROOT.RDataFrame(t).AsNumpy(COLS)
    f.Close()
    return d

samples = {"signal": load(*a.sig), "ttbar": load(*a.bkg)}
keep = np.ones(len(samples["signal"]["event"]), bool)
if a.train:
    import uproot
    s = uproot.open(a.train[0])["Events_Nominal"].arrays(["run", "luminosityBlock", "event"], library="np")
    opt = json.load(open(a.train[1])); m = len(s["event"])
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(m) if opt["dataset_randomization"] > 0 else np.arange(m)
    tr = order[:int(round(opt["dataset_limit"] * opt["train_validation_split"] * m))]
    ids = set(zip(s["run"][tr], s["luminosityBlock"][tr], s["event"][tr]))
    d = samples["signal"]
    keep = np.array([k not in ids for k in zip(d["run"], d["luminosityBlock"], d["event"])])
samples["signal"] = {k: v[keep] for k, v in samples["signal"].items()}
for name, d in samples.items():
    d["w"] = np.sign(d["genWeight"]).astype(float)
    print(f"{name}: {len(d['w'])} events")

style = {"signal": dict(color="#2a78d6"), "ttbar": dict(color="#eb6834")}
title_tail = f"  ({a.label})" if a.label else ""

# --- Decay mode: fraction of each sample per SPANet class
fig, ax = plt.subplots(figsize=(10, 4.6))
x = np.arange(len(DECAY_CODES)); width = 0.38
print("\nSPANet decay mode, fraction of events:")
print(f"  {'class':18s} {'signal':>7s} {'ttbar':>7s}")
fracs = {}
for k, (name, d) in enumerate(samples.items()):
    fr = np.array([d["w"][d["spa_decay_mode"] == c].sum() for c in DECAY_CODES]) / d["w"].sum()
    fracs[name] = fr
    hatch = None if name == "signal" else "//"
    ax.bar(x + (k - 0.5) * width, fr, width=width * 0.94, label=name, edgecolor=style[name]["color"],
           facecolor=style[name]["color"] if name == "signal" else "none", hatch=hatch, linewidth=1.5)
for c, fs, fb in zip(DECAY_CODES, fracs["signal"], fracs["ttbar"]):
    print(f"  {c:5d} {FINAL[c % 10]:12s} {fs:7.3f} {fb:7.3f}")
ax.set_xticks(x, [f"{c}\n{FINAL[c % 10]} ({'ℓ W' if c < 1000 else 'ℓ top'})" for c in DECAY_CODES], fontsize=10)
ax.set_ylabel("fraction of events", fontsize=12)
ax.set_title(f"SPANet decay mode (highest probability): signal (M = 1700 GeV, held out) vs ttbar{title_tail}", fontsize=12)
ax.legend(frameon=False, fontsize=11)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.grid(axis="y", color="#e6e5e0", linewidth=0.8); ax.set_axisbelow(True)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(a.out, f"spanet_decay_mode_sig_vs_ttbar.{ext}"), dpi=200, bbox_inches="tight")
plt.close(fig)

# --- Signal score. SPANet was trained on signal only, so scores pile up near 1: show it linearly and as -log10(1 - score)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
print("\nSPANet signal score:")
allp = np.concatenate([d["spa_signal_prob"] for d in samples.values()]).astype(float)
lo, hi = np.percentile(-np.log10(np.clip(1 - allp, 1e-12, 1)), [0.05, 99.95])
lbins = np.linspace(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo), 41)
for name, d in samples.items():
    p = d["spa_signal_prob"].astype(float)
    axes[0].hist(p, bins=np.linspace(0, 1, 41), weights=d["w"], density=True, histtype="step", linewidth=2, label=name,
                 linestyle="-" if name == "signal" else "--", **style[name])
    lp = -np.log10(np.clip(1 - p, 1e-12, 1))
    axes[1].hist(lp, bins=lbins, weights=d["w"], density=True, histtype="step", linewidth=2, label=name,
                 linestyle="-" if name == "signal" else "--", **style[name])
    print(f"  {name:7s} median {np.median(p):.6f}   fraction > 0.5: {d['w'][p > 0.5].sum() / d['w'].sum():.3f}")
axes[0].set_xlabel("SPANet signal score", fontsize=12); axes[0].set_yscale("log")
axes[1].set_xlabel("-log10(1 - signal score)   (higher = more signal-like)", fontsize=12)
for ax in axes:
    ax.set_ylabel("unit area", fontsize=12); ax.legend(frameon=False, fontsize=11)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
fig.suptitle(f"SPANet signal score: signal (M = 1700 GeV, held out) vs ttbar{title_tail}", fontsize=12)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(a.out, f"spanet_signal_score_sig_vs_ttbar.{ext}"), dpi=200, bbox_inches="tight")
print("\nWrote", a.out)
