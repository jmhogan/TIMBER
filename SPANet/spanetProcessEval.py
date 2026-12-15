import sys, os, json, argparse
import numpy as np
import ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Signal vs ttbar vs W+jets for a SPANet model trained with background (Decay_Mode classes 8 ttbar, 9 W+jets;
# "Signal" classifier either 0/1 or 1 signal / 2 ttbar / 3 W+jets). For each sample the TIMBER tree is opened with its
# spanetVLQReco.py output as a friend. Signal events SPANet trained on are removed with --train (run/lumi/event).
# Writes, into --out:
#   process_confusion.png     true process (rows) vs SPANet's process: from Decay_Mode (8 signal classes -> signal) and,
#                             for a multi-value Signal classifier, from its argmax
#   decay_confusion_10.png    true decay mode / process vs SPANet's 10 Decay_Mode classes
#   process_scores.png        score distributions: P(signal) = sum of the 8 signal Decay_Mode classes, and the Signal
#                             classifier's P(signal); ROC AUC signal vs ttbar and signal vs W+jets
#
#   python spanetProcessEval.py --sig NTUPLE RECO --ttbar NTUPLE RECO --wjets NTUPLE RECO --out DIR [--train SPA options.json] [--label NAME]

ap = argparse.ArgumentParser()
for s in ("sig", "ttbar", "wjets"):
    ap.add_argument(f"--{s}", nargs=2, required=True, metavar=("NTUPLE", "RECO"))
ap.add_argument("--train", nargs=2, metavar=("SPA_NTUPLE", "OPTIONS_JSON"))
ap.add_argument("--out", required=True); ap.add_argument("--label", default="")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

CODES = [101, 105, 106, 1002, 1003, 1004, 1005, 1006]
FINAL = {1: "bWbW", 2: "tZtZ", 3: "tHtH", 4: "tZtH", 5: "tZbW", 6: "tHbW"}
NAMES = [f"{c} {FINAL[c % 10]}" for c in CODES] + ["ttbar", "W+jets"]
PROCS = ["signal", "ttbar", "W+jets"]

def load(ntuple, reco, is_sig):
    f = ROOT.TFile.Open(ntuple); t = f.Get("Events_Nominal")
    t.ResetBit(ROOT.TTree.kEntriesReshuffled)   # as in spanetVLQReco.py: TIMBER's Snapshot marks it, the order is kept
    t.AddFriend("Events_SPANet", reco)
    df = ROOT.RDataFrame(t)
    names = [str(c) for c in df.GetColumnNames()]
    if is_sig:
        df = df.Define("true_code", "true_decays_TT.size() ? (int)true_decays_TT[0] : -1")
    cols = ["spa_decay_mode", "spa_signal_prob", "genWeight", "run", "luminosityBlock", "event"]
    plain = [c.replace("Events_SPANet.", "") for c in names]   # friend columns may be listed with the tree name prefix
    cols += [c for c in plain if c.startswith("spa_decay_prob_") or c in ("spa_ttbar_prob", "spa_wjets_prob", "spa_process")]
    cols = list(dict.fromkeys(cols))
    d = df.AsNumpy(cols + (["true_code"] if is_sig else []))
    f.Close()
    return d

S = {"signal": load(*a.sig, True), "ttbar": load(*a.ttbar, False), "W+jets": load(*a.wjets, False)}
keep = np.isin(S["signal"]["true_code"], CODES)   # single-lepton signal: the modes SPANet has classes for
if a.train:
    import uproot
    s = uproot.open(a.train[0])["Events_Nominal"].arrays(["run", "luminosityBlock", "event"], library="np")
    opt = json.load(open(a.train[1])); m = len(s["event"])
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(m) if opt["dataset_randomization"] > 0 else np.arange(m)
    tr = order[:int(round(opt["dataset_limit"] * opt["train_validation_split"] * m))]
    ids = set(zip(s["run"][tr], s["luminosityBlock"][tr], s["event"][tr]))
    d = S["signal"]; keep &= np.array([k not in ids for k in zip(d["run"], d["luminosityBlock"], d["event"])])
S["signal"] = {k: v[keep] for k, v in S["signal"].items()}
for k, d in S.items():
    d["w"] = np.sign(d["genWeight"]).astype(float)
    d["proc_dm"] = np.where(np.isin(d["spa_decay_mode"], CODES), 0, np.where(d["spa_decay_mode"] == 8, 1, 2))
    d["p_sig_dm"] = sum(d[f"spa_decay_prob_{c}"] for c in CODES)
    print(f"{k:7s}: {len(d['w'])} events")
multi = "spa_process" in S["signal"]
tail = f" ({a.label})" if a.label else ""
seq = LinearSegmentedColormap.from_list("seq_blue", ["#f7fafe", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])

def matrix(ax, cnt, rows, cols, title, diag=True):
    frac = cnt / np.maximum(cnt.sum(1, keepdims=True), 1e-9)
    im = ax.imshow(frac, cmap=seq, vmin=0, vmax=1, aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            if frac[i, j] >= 0.005:
                ax.text(j, i, f"{frac[i, j]:.2f}", ha="center", va="center", fontsize=9, color="white" if frac[i, j] > 0.55 else "#1f1f1f")
        if diag and i < len(cols):
            ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#1f1f1f", linewidth=2))
    ax.set_xticks(range(len(cols)), cols, rotation=30, ha="right", fontsize=9); ax.set_yticks(range(len(rows)), rows, fontsize=9)
    ax.set_title(title, fontsize=11)
    for sp in ax.spines.values(): sp.set_visible(False)
    return im

# --- process confusion
methods = [("Decay_Mode classes", "proc_dm")] + ([("Signal classifier (1/2/3)", "spa_process")] if multi else [])
fig, axes = plt.subplots(1, len(methods), figsize=(5.2 * len(methods) + 1, 4.4), squeeze=False)
print("\nProcess identification (rows: true, fraction of each true sample):")
for ax, (title, key) in zip(axes[0], methods):
    off = 1 if key == "spa_process" else 0      # spa_process is 1/2/3
    cnt = np.array([[S[p]["w"][S[p][key] - off == j].sum() for j in range(3)] for p in PROCS])
    im = matrix(ax, cnt, PROCS, PROCS, f"SPANet process from {title}")
    ax.set_xlabel("SPANet says"); ax.set_ylabel("true sample" if ax is axes[0][0] else "")
    frac = cnt / cnt.sum(1, keepdims=True)
    print(f"  {title}:"); [print(f"    {p:7s} -> " + "  ".join(f"{q} {frac[i, j]:.3f}" for j, q in enumerate(PROCS))) for i, p in enumerate(PROCS)]
fig.colorbar(im, ax=axes[0].tolist(), shrink=0.8, label="fraction of the true sample (row)")
fig.suptitle(f"Signal vs ttbar vs W+jets, events not used in training{tail}", fontsize=12)
fig.savefig(os.path.join(a.out, "process_confusion.png"), dpi=170, bbox_inches="tight"); plt.close(fig)

# --- 10-class decay-mode confusion
rows = NAMES
sig = S["signal"]
cnt = [[sig["w"][(sig["true_code"] == c) & (sig["spa_decay_mode"] == k)].sum() for k in CODES + [8, 9]] for c in CODES]
for p, code in (("ttbar", 8), ("W+jets", 9)):
    cnt.append([S[p]["w"][S[p]["spa_decay_mode"] == k].sum() for k in CODES + [8, 9]])
cnt = np.array(cnt)
fig, ax = plt.subplots(figsize=(11, 8))
im = matrix(ax, cnt, [f"{r}  (n={int(cnt[i].sum())})" for i, r in enumerate(rows)], NAMES, f"Decay_Mode: truth vs SPANet{tail}")
ax.axhline(7.5, color="#555", linewidth=1); ax.axvline(7.5, color="#555", linewidth=1)
ax.set_xlabel("SPANet Decay_Mode (highest probability)"); ax.set_ylabel("true decay mode / sample")
fig.colorbar(im, ax=ax, shrink=0.8, label="fraction of the true row")
fig.savefig(os.path.join(a.out, "decay_confusion_10.png"), dpi=170, bbox_inches="tight"); plt.close(fig)
acc_sig = (sig["w"] * (sig["spa_decay_mode"] == sig["true_code"])).sum() / sig["w"].sum()
print(f"\nDecay_Mode accuracy on single-lepton signal: {acc_sig:.3f}")

# --- scores
def auc(xs, ws, xb, wb):
    vals, inv = np.unique(np.concatenate([xs, xb]), return_inverse=True)
    hs = np.bincount(inv[:len(xs)], ws, len(vals)); hb = np.bincount(inv[len(xs):], wb, len(vals))
    return np.sum(hs * (np.cumsum(hb) - hb / 2)) / (hs.sum() * hb.sum())
scores = [("P(signal) from Decay_Mode", "p_sig_dm"), ("Signal classifier P(signal)", "spa_signal_prob")]
style = {"signal": dict(color="#2a78d6", linestyle="-"), "ttbar": dict(color="#eb6834", linestyle="--"), "W+jets": dict(color="#1baf7a", linestyle=":")}
fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
print("\nROC AUC (1 = perfect, 0.5 = no separation):")
for ax, (title, key) in zip(axes, scores):
    for p, d in S.items():
        ax.hist(d[key], bins=np.linspace(0, 1, 41), weights=d["w"], density=True, histtype="step", linewidth=2, label=p, **style[p])
    a_t = auc(sig[key], sig["w"], S["ttbar"][key], S["ttbar"]["w"]); a_w = auc(sig[key], sig["w"], S["W+jets"][key], S["W+jets"]["w"])
    print(f"  {title:30s} signal vs ttbar {a_t:.3f}   signal vs W+jets {a_w:.3f}")
    ax.set_title(f"{title}\nAUC vs ttbar {a_t:.2f}, vs W+jets {a_w:.2f}", fontsize=11); ax.set_xlabel("score"); ax.set_ylabel("unit area")
    ax.set_yscale("log"); ax.legend(frameon=False)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
fig.suptitle(f"SPANet signal scores, events not used in training{tail}", fontsize=12)
fig.tight_layout(); fig.savefig(os.path.join(a.out, "process_scores.png"), dpi=170, bbox_inches="tight"); plt.close(fig)
print("\nWrote", a.out)
