import sys, os, json, argparse
import numpy as np
import ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# SPANet's decay mode from the labels of the jets it assigned, built with the manual reconstruction's rules
# (TBprimeReco in TIMBER/Framework/Tprime1lep/eventReco.cc, result in man_decays_TT / tagTdecays):
#   jet IDs from the labels: J 0, t 1, H 2, Z 3, W 4, b 5 (labels 0, 6, 25, 23, 24, 5)
#   1-6 valid T'T' final state (bWbW, tZtZ, tHtH, tZtH, tZbW, tHbW), given the leptonic side (lepton_source: 0 W, 1 top):
#       leptonic top + H with {W,b} -> 6, + H with {t,H} -> 3, + H with {t,Z} or + Z with {t,H} -> 4,
#       + Z with {W,b} -> 5, + Z with {t,Z} -> 2;   leptonic W + b with {W,b} -> 1, + b with {t,Z} -> 5, + b with {t,H} -> 6
#   7-9 VLQ1 not a valid combination but VLQ2 is: VLQ2 {t,H} -> 7, {t,Z} -> 8, {W,b} -> 9;   0 neither.
# The manual method chooses its own 3 fat jets and pairing; here SPANet's assignment fixes them
# (VLQ1 = its leptonic-side fat jet, VLQ2 = its fat-jet pair). Labels are either the ParticleNet tags (gcFatJet_PNWMtags,
# what the manual method uses) or the gen-matched labels (gcFatJet_truth).
# Reads the TIMBER tree with the reco tree as a friend, as in spanetVLQReco.py.
#
#   python spanetLabelDecayMode.py <RDF_ signal ntuple> <its _SPANet_reco.root> <output.png> [--train SPA_ntuple options.json]

ap = argparse.ArgumentParser()
ap.add_argument("ntuple"); ap.add_argument("reco"); ap.add_argument("out")
ap.add_argument("--train", nargs=2, metavar=("SPA_NTUPLE", "OPTIONS_JSON"))
ap.add_argument("--label", default="")
a = ap.parse_args()

CODES = [101, 105, 106, 1002, 1003, 1004, 1005, 1006]
FINAL = {0: "none", 1: "bWbW", 2: "tZtZ", 3: "tHtH", 4: "tZtH", 5: "tZbW", 6: "tHbW", 7: "tH*", 8: "tZ*", 9: "bW*"}   # *: only VLQ2 valid
J, T, H, Z, W, B = 0, 1, 2, 3, 4, 5
TO_ID = {0: J, 6: T, 25: H, 23: Z, 24: W, 5: B}
VALID = {1: {(H, frozenset([W, B])): 6, (H, frozenset([T, H])): 3, (H, frozenset([T, Z])): 4, (Z, frozenset([T, H])): 4,
             (Z, frozenset([W, B])): 5, (Z, frozenset([T, Z])): 2},
         0: {(B, frozenset([W, B])): 1, (B, frozenset([T, Z])): 5, (B, frozenset([T, H])): 6}}
HAD = {frozenset([T, H]): 7, frozenset([T, Z]): 8, frozenset([W, B]): 9}

f = ROOT.TFile.Open(a.ntuple)
t = f.Get("Events_Nominal")
t.ResetBit(ROOT.TTree.kEntriesReshuffled)   # TIMBER's multithreaded Snapshot marks it; the reco tree is in stored order
t.AddFriend("Events_SPANet", a.reco)
df = ROOT.RDataFrame(t)
pick = "({s} >= 1 && {s} <= (int){v}.size()) ? (int){v}[{s} - 1] : -2"
for lab, v in (("tag", "gcFatJet_PNWMtags"), ("gen", "gcFatJet_truth")):
    for role, s in (("v1", "spa_VLQ1_jet"), ("v2a", "spa_VLQ2_jet1"), ("v2b", "spa_VLQ2_jet2")):
        df = df.Define(f"{lab}_{role}", pick.format(s=s, v=v))
df = df.Define("true_code", "true_decays_TT.size() ? (int)true_decays_TT[0] : -1")
cols = ["true_code", "man_decays_TT", "lepton_source", "spa_decay_mode", "genWeight", "run", "luminosityBlock", "event"] + \
       [f"{l}_{r}" for l in ("tag", "gen") for r in ("v1", "v2a", "v2b")]
d = df.AsNumpy(cols)
f.Close()

keep = np.isin(d["true_code"], CODES)
if a.train:
    import uproot
    s = uproot.open(a.train[0])["Events_Nominal"].arrays(["run", "luminosityBlock", "event"], library="np")
    opt = json.load(open(a.train[1])); m = len(s["event"])
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(m) if opt["dataset_randomization"] > 0 else np.arange(m)
    tr = order[:int(round(opt["dataset_limit"] * opt["train_validation_split"] * m))]
    ids = set(zip(s["run"][tr], s["luminosityBlock"][tr], s["event"][tr]))
    keep &= np.array([k not in ids for k in zip(d["run"], d["luminosityBlock"], d["event"])])
d = {k: v[keep] for k, v in d.items()}
w = np.sign(d["genWeight"]).astype(float)
true_fs = d["true_code"] % 10   # final state 1-6
print(f"{len(w)} single-lepton signal events not used in training")

def label_mode(lab):
    out = np.zeros(len(w), dtype=int)
    for i in range(len(w)):
        ids = [TO_ID.get(int(d[f"{lab}_{r}"][i]), -1) for r in ("v1", "v2a", "v2b")]
        pair = frozenset(ids[1:])
        out[i] = VALID[int(d["lepton_source"][i])].get((ids[0], pair), HAD.get(pair, 0)) if -1 not in ids else 0
    return out

modes = {"Manual reconstruction (man_decays_TT)": d["man_decays_TT"].astype(int),
         "SPANet jets + ParticleNet tags": label_mode("tag"),
         "SPANet jets + gen-matched labels": label_mode("gen"),
         "SPANet decay-mode classifier": d["spa_decay_mode"] % 100}

print(f"\n{'method':40s} {'correct (1-6)':>13s} {'any 1-6':>8s} {'7-9':>6s} {'0':>6s}   (fractions of events, weighted)")
for name, m in modes.items():
    fr = lambda sel: w[sel].sum() / w.sum()
    print(f"{name:40s} {fr(m == true_fs):13.3f} {fr((m >= 1) & (m <= 6)):8.3f} {fr(m >= 7):6.3f} {fr(m == 0):6.3f}")
print("\nCorrect when the method gives a 1-6 mode (purity of its 1-6 calls):")
for name, m in modes.items():
    sel = (m >= 1) & (m <= 6)
    print(f"  {name:40s} {w[sel & (m == true_fs)].sum() / max(w[sel].sum(), 1):.3f}")

# Confusion matrices: rows = true final state 1-6, columns = 0-9 (classifier: 1-6), row-normalized
rows = [1, 2, 3, 4, 5, 6]
seq = LinearSegmentedColormap.from_list("seq_blue", ["#f7fafe", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
fig, axes = plt.subplots(1, 4, figsize=(24, 6.6), gridspec_kw={"width_ratios": [10, 10, 10, 6]})
for ax, (name, m) in zip(axes, modes.items()):
    cols_ = rows if "classifier" in name else list(range(10))
    cnt = np.array([[w[(true_fs == r) & (m == c)].sum() for c in cols_] for r in rows])
    frac = cnt / np.maximum(cnt.sum(1, keepdims=True), 1e-9)
    im = ax.imshow(frac, cmap=seq, vmin=0, vmax=1, aspect="auto")
    for i, r in enumerate(rows):
        if r in cols_:
            j = cols_.index(r)
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#1f1f1f", linewidth=2))
        for j in range(len(cols_)):
            if frac[i, j] >= 0.005:
                ax.text(j, i, f"{frac[i, j]:.2f}", ha="center", va="center", fontsize=9, color="white" if frac[i, j] > 0.55 else "#1f1f1f")
    if not "classifier" in name:
        ax.axvline(0.5, color="#555", linewidth=1); ax.axvline(6.5, color="#555", linewidth=1)
    ax.set_xticks(range(len(cols_)), [f"{c}\n{FINAL[c]}" for c in cols_], fontsize=8.5)
    ax.set_yticks(range(len(rows)), [f"{r} {FINAL[r]}" for r in rows] if ax is axes[0] else [], fontsize=10)
    ax.set_title(name, fontsize=12)
    ax.set_xlabel("assigned decay mode", fontsize=11)
    for sp in ax.spines.values(): sp.set_visible(False)
axes[0].set_ylabel("true final state (true_decays_TT % 100)", fontsize=11)
fig.colorbar(im, ax=axes, label="fraction of the true final state (row)", shrink=0.8, pad=0.01)
tail = f", {a.label}" if a.label else ""
fig.suptitle(f"Decay mode from jet labels with the manual-reconstruction rules: {len(w):,} single-lepton signal events "
             f"(M = 1700 GeV, held out{tail}). \n7-9 (*): only VLQ2 has a valid label pair; 0: neither.", fontsize=13)
for ext in ("png", "pdf"):
    fig.savefig(os.path.splitext(a.out)[0] + "." + ext, dpi=170, bbox_inches="tight")
print("\nWrote", a.out)
