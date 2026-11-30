import sys, os, json, argparse
import h5py, numpy as np, uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Decay-mode confusion matrix from a signal ntuple and its spanet.predict output:
# Y = true decay mode from the ntuple (true_T_decays in SPA_ files, true_decays_TT in RDF_ files),
# X = SPANet's highest-probability Decay_Mode class. Rows are normalized to 1; the diagonal is outlined.
# True codes that are not one of SPANet's 8 classes (no lepton, two leptons) are drawn as extra rows below a line.
# Events SPANet trained on are removed (by run/lumi/event) when --train is given.
#
#   python spanetDecayConfusion.py <ntuple.root> <predictions.h5> <output.png> [--train SPA_ntuple.root options.json]
#          [--mode full | truncate | final] [--all-events]
#   full      8 SPANet classes on X; Y = the 8 classes, plus extra rows for true modes SPANet has no class for (default)
#   truncate  only the 8 x 8 block (events whose true mode is one of the 8 classes)
#   final     code % 100 on both axes: the T'T' final state (bWbW ... tHbW), merging leptonic-W and leptonic-top versions.
#             Uses the same events as truncate, or every event with --all-events (0 and 2 lepton modes then merge in too).

ap = argparse.ArgumentParser()
ap.add_argument("ntuple"); ap.add_argument("pred"); ap.add_argument("out")
ap.add_argument("--train", nargs=2, metavar=("SPA_NTUPLE", "OPTIONS_JSON"))
ap.add_argument("--mode", choices=("full", "truncate", "final"), default="full")
ap.add_argument("--all-events", action="store_true")
a = ap.parse_args()

DECAY_CODES = [101, 105, 106, 1002, 1003, 1004, 1005, 1006]  # SPANet classes 0-7, as in h5Builder.py
FINAL = {1: "bWbW", 2: "tZtZ", 3: "tHtH", 4: "tZtH", 5: "tZbW", 6: "tHbW"}
def name(code):
    # last digit: T'T' final state; +100 per leptonic W from a T', +1000 per leptonic top
    nW, nt = code // 100 % 10, code // 1000
    tag = "no ℓ" if nW + nt == 0 else ", ".join(([f"{nt}× ℓ top"] if nt else []) + ([f"{nW}× ℓ W"] if nW else []))
    return f"{code}  {FINAL.get(code % 10, '?')} ({tag})"

t = uproot.open(a.ntuple)["Events_Nominal"]
branch = "true_T_decays" if "true_T_decays" in t.keys() else "true_decays_TT"
d = t.arrays([branch, "run", "luminosityBlock", "event"], library="np")
true = d[branch] if d[branch].dtype != object else np.array([x[0] if len(x) else -1 for x in d[branch]])
pred = h5py.File(a.pred, "r")
probs = pred["Classifications/EVENT/Decay_Mode" if "Classifications" in pred else "SpecialKey.Classifications/EVENT/Decay_Mode"][:]
assert len(probs) == len(true), "predictions must come from this ntuple"
guess = np.array(DECAY_CODES)[probs.argmax(axis=1)]

keep = np.ones(len(true), bool)
if a.train:
    s = uproot.open(a.train[0])["Events_Nominal"].arrays(["run", "luminosityBlock", "event"], library="np")
    n = len(s["event"])
    opt = json.load(open(a.train[1]))
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(n) if opt["dataset_randomization"] > 0 else np.arange(n)
    tr = order[:int(round(opt["dataset_limit"] * opt["train_validation_split"] * n))]
    ids = set(zip(s["run"][tr], s["luminosityBlock"][tr], s["event"][tr]))
    keep = np.array([k not in ids for k in zip(d["run"], d["luminosityBlock"], d["event"])])
true, guess = true[keep], guess[keep]
print(f"{len(true)} events ({np.sum(~keep)} SPANet training events removed), truth from {branch}")

in_scope = np.isin(true, DECAY_CODES)
print(f"accuracy on the 8 SPANet classes: {np.mean(true[in_scope] == guess[in_scope]):.3f} ({in_scope.sum()} events); "
      f"{np.sum(~in_scope)} events have a mode SPANet was not trained on")

if a.mode == "full":
    cols = DECAY_CODES
    rows = DECAY_CODES + sorted(set(true.tolist()) - set(DECAY_CODES))
    t_, g_ = true, guess
    col_label, row_label = name, name
elif a.mode == "truncate":
    cols = rows = DECAY_CODES
    t_, g_ = true[in_scope], guess[in_scope]
    col_label = row_label = name
else:
    cols = rows = sorted(FINAL)
    sel = np.ones(len(true), bool) if a.all_events else in_scope
    t_, g_ = true[sel] % 100, guess[sel] % 100
    col_label = row_label = lambda c: FINAL[c]
counts = np.array([[np.sum((t_ == r) & (g_ == c)) for c in cols] for r in rows])
n_shown = int(counts.sum())
if a.mode != "full":
    print(f"{a.mode}: accuracy {np.trace(counts) / n_shown:.3f} on {n_shown} events")

frac = counts / np.maximum(counts.sum(1, keepdims=True), 1)
seq = LinearSegmentedColormap.from_list("seq_blue", ["#f7fafe", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
square = a.mode != "full"
fs = 11 if square else 8
fig, ax = plt.subplots(figsize=(0.95 * len(cols) + 3.6, 0.95 * len(rows) + 2.4) if square else (11, 0.48 * len(rows) + 2.6))
im = ax.imshow(frac, cmap=seq, vmin=0, vmax=1, aspect="equal" if square else "auto")
for i in range(len(cols)):
    ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#1f1f1f", linewidth=2, zorder=3))
for i in range(len(rows)):
    for j in range(len(cols)):
        if counts[i, j]:
            ax.text(j, i, f"{frac[i, j]:.2f}", ha="center", va="center", fontsize=fs, color="white" if frac[i, j] > 0.55 else "#1f1f1f")
if len(rows) > len(cols):
    ax.axhline(len(cols) - 0.5, color="#1f1f1f", linewidth=1.5)
ax.set_xticks(range(len(cols)), [col_label(c) for c in cols], rotation=35 if a.mode != "final" else 0, ha="right" if a.mode != "final" else "center", fontsize=fs)
ax.set_yticks(range(len(rows)), [f"{row_label(r)}  (n={counts[i].sum()})" for i, r in enumerate(rows)], fontsize=fs)
what = {"full": "decay mode", "truncate": "decay mode", "final": "T'T' final state (code % 100)"}[a.mode]
ax.set_xlabel(f"SPANet {what}, highest probability", fontsize=fs + 1); ax.set_ylabel(f"true {what}", fontsize=fs + 1)
if a.mode == "full":
    note = "\nrows below the line: true modes SPANet has no class for" if len(rows) > len(cols) else ""
    title = f"Decay mode: truth vs SPANet ({n_shown} signal events not used in training){note}"
else:
    scope = "all signal events" if a.all_events and a.mode == "final" else "single-lepton signal events"
    title = f"Accuracy {np.trace(counts) / n_shown:.0%}  ({n_shown:,} {scope} not used in training)"
ax.set_title(title, fontsize=fs + 1)
ax.set_xticks(np.arange(-0.5, len(cols)), minor=True); ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
ax.grid(which="minor", color="white", linewidth=2); ax.tick_params(which="minor", length=0)
for sp in ax.spines.values(): sp.set_visible(False)
fig.colorbar(im, ax=ax, label="fraction of the true mode (row)", shrink=0.8)
fig.tight_layout()
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
fig.savefig(a.out, dpi=200, bbox_inches="tight")
print("Wrote", a.out)
