import sys, os, json
import h5py, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Confusion plots comparing SPANet predictions (spanet.predict output) to the truth in the training h5.
# Usage: python spanetConfusion.py <truth.h5> <predictions.h5> <output dir> [<run options.json> | train_validation_split=0.9]
# Only validation events are used. Pass the run's options.json (in its log dir): with dataset_randomization > 0
# SPANet validates on a seeded random subset, not the last events of the file.

truth_file, pred_file, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
opt = {"dataset_limit": 1.0, "train_validation_split": 0.9, "dataset_randomization": 0}
if len(sys.argv) > 4:
    if sys.argv[4].endswith(".json"): opt.update(json.load(open(sys.argv[4])))
    else: opt["train_validation_split"] = float(sys.argv[4])
os.makedirs(out_dir, exist_ok=True)

truth = h5py.File(truth_file, "r")
pred = h5py.File(pred_file, "r")
# spanet.predict names its groups "SpecialKey.Targets" etc. on python 3.11
def pkey(name):
    return name if name in pred else "SpecialKey." + name

n_events = truth["INPUTS/Momenta/pt"].shape[0]
# Same as JetReconstructionDataset.compute_limit_index
split = opt["dataset_limit"] * opt["train_validation_split"]
order = np.random.RandomState(opt["dataset_randomization"]).permutation(n_events) if opt["dataset_randomization"] > 0 else np.arange(n_events)
val = np.sort(order[int(round(split * n_events)):int(round(opt["dataset_limit"] * n_events))])
n_val = len(val)
print(f"Using {n_val} validation events (dataset_randomization = {opt['dataset_randomization']})")

def T(path): return truth[path][val]
def P(group, path): return pred[f"{pkey(group)}/{path}"][val]

# Truth and predicted slots. VLQ2 jets are symmetric, so sort each pair.
t_v1 = np.stack([T("TARGETS/VLQ1/jet"), T("TARGETS/VLQ1/b")], axis=1)
p_v1 = np.stack([P("Targets", "VLQ1/jet"), P("Targets", "VLQ1/b")], axis=1)
t_v2 = np.sort(np.stack([T("TARGETS/VLQ2/jet1"), T("TARGETS/VLQ2/jet2")], axis=1), axis=1)
p_v2 = np.sort(np.stack([P("Targets", "VLQ2/jet1"), P("Targets", "VLQ2/jet2")], axis=1), axis=1)
mask = T("INPUTS/Momenta/MASK")

v1_present = np.all(t_v1 >= 0, axis=1)
v2_present = np.all(t_v2 >= 0, axis=1)
v1_correct = v1_present & np.all(p_v1 == t_v1, axis=1)
v2_correct = v2_present & np.all(p_v2 == t_v2, axis=1)

# Cross-check against SPANet's validation_average_jet_accuracy (no VLQ1<->VLQ2 swap; see notes)
avg_acc = ((v1_correct.astype(int) + v2_correct) / (v1_present.astype(int) + v2_present)).mean()
print(f"VLQ1 correct {v1_correct.sum()}/{v1_present.sum()}, VLQ2 correct {v2_correct.sum()}/{v2_present.sum()}, average jet accuracy {avg_acc:.3f}")

seq = LinearSegmentedColormap.from_list("seq_blue", ["#f7fafe", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])

def draw_matrix(counts, row_labels, col_labels, xlabel, ylabel, title, fname):
    # Standard confusion matrix: rows = truth, columns = prediction, same classes on both axes, so the
    # diagonal (outlined) is "correct". Each row is normalised to 1.
    assert list(row_labels) == list(col_labels), "confusion axes must use the same classes"
    rows = counts.sum(axis=1, keepdims=True)
    frac = np.divide(counts, rows, out=np.zeros_like(counts, dtype=float), where=rows > 0)
    n = len(col_labels)
    fig, ax = plt.subplots(figsize=(0.95 * n + 3.2, 0.95 * n + 2.2))
    im = ax.imshow(frac, cmap=seq, vmin=0, vmax=1, aspect="equal")
    for i in range(n):
        ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#1f1f1f", linewidth=2, zorder=3))
    for i in range(counts.shape[0]):
        for j in range(counts.shape[1]):
            if counts[i, j] == 0: continue
            ax.text(j, i, f"{frac[i, j]:.2f}\n({counts[i, j]})", ha="center", va="center", fontsize=8,
                    color="white" if frac[i, j] > 0.55 else "#1f1f1f")
    ax.set_xticks(range(len(col_labels)), col_labels, rotation=30, ha="right")
    ax.xaxis.set_label_position("bottom")
    ax.set_yticks(range(len(row_labels)), [f"{l}  (n={int(r)})" for l, r in zip(row_labels, rows[:, 0])])
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); ax.set_title(title, fontsize=11)
    ax.set_xticks(np.arange(-0.5, len(col_labels)), minor=True); ax.set_yticks(np.arange(-0.5, len(row_labels)), minor=True)
    ax.grid(which="minor", color="white", linewidth=2); ax.tick_params(which="minor", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    fig.colorbar(im, ax=ax, label="fraction of true class (row)", shrink=0.8)
    fig.tight_layout(); fig.savefig(os.path.join(out_dir, fname), dpi=150); plt.close(fig)
    print("Wrote", os.path.join(out_dir, fname))

# 1. Decay mode: true vs predicted (argmax over all classifier outputs)
t_dm = T("CLASSIFICATIONS/EVENT/Decay_Mode")
p_dm = P("Classifications", "EVENT/Decay_Mode").argmax(axis=1)
modes = np.unique(truth["CLASSIFICATIONS/EVENT/Decay_Mode"][:])
# h5s from h5Builder.py store class numbers, with their true_T_decays codes in an attribute (older h5s store the codes)
codes = truth["CLASSIFICATIONS/EVENT/Decay_Mode"].attrs.get("true_T_decays_codes")
labels = [str(codes[m] if codes is not None else m) for m in modes]
dm_counts = np.zeros((len(modes), len(modes)), dtype=int)
for t, p in zip(t_dm, p_dm):
    if p in modes:
        dm_counts[np.searchsorted(modes, t), np.searchsorted(modes, p)] += 1
    else:
        print("Warning: predicted decay mode", p, "is not a true mode; event left out of the matrix")
print(f"Decay_Mode accuracy {np.mean(t_dm == p_dm):.3f}")
draw_matrix(dm_counts, labels, labels, "predicted decay mode (true_T_decays)", "true decay mode (true_T_decays)",
            f"SPANet Decay_Mode, validation ({n_val} events)", "decay_mode_confusion.png")

# 2. Jet assignment, per jet. Every real (non-lepton) jet slot in an event gets a true class and a predicted class
# from the same list, so the matrix is square and the diagonal is "correct". VLQ2's two fat jets are one class
# ("VLQ2 fat jet"), which makes the comparison independent of their order: this is where SPANet's own metric
# under-counts (it does not sort the true VLQ2 pair), and it is not affected here.
# Only events where VLQ1 and VLQ2 are both fully matched are used (b != -1), so every class is scoreable.
classes = ["VLQ1 fat jet", "VLQ1 b-jet", "VLQ2 fat jet", "not assigned"]
both = v1_present & v2_present
jet_counts = np.zeros((4, 4), dtype=int)
n_conflict = 0
for ev in np.where(both)[0]:
    true_cls = {t_v1[ev, 0]: 0, t_v1[ev, 1]: 1, t_v2[ev, 0]: 2, t_v2[ev, 1]: 2}
    pred_cls = {}
    for slot, c in [(p_v1[ev, 0], 0), (p_v1[ev, 1], 1), (p_v2[ev, 0], 2), (p_v2[ev, 1], 2)]:
        if slot in pred_cls and pred_cls[slot] != c: n_conflict += 1   # one slot given two roles: keep the first
        pred_cls.setdefault(slot, c)
    for slot in np.where(mask[ev])[0]:
        if slot == 0: continue   # the lepton is an input, never a target
        jet_counts[true_cls.get(slot, 3), pred_cls.get(slot, 3)] += 1
print(f"Jet matrix over {both.sum()} events with VLQ1 and VLQ2 both matched; {n_conflict} predicted slots given two roles")
draw_matrix(jet_counts, classes, classes, "predicted role of the jet", "true role of the jet",
            f"Jet assignment per jet, validation\n({both.sum()} fully matched events)", "assignment_confusion.png")

# 3. VLQ1 detection: is VLQ1 reconstructable (b matched) vs predicted (detection_probability >= 0.5)
det = P("Targets", "VLQ1/detection_probability") >= 0.5
det_counts = np.array([[np.sum(~v1_present & ~det), np.sum(~v1_present & det)],
                       [np.sum(v1_present & ~det), np.sum(v1_present & det)]])
det_labels = ["absent (b = -1)", "present"]
draw_matrix(det_counts, det_labels, det_labels, "predicted VLQ1", "true VLQ1",
            "VLQ1 detection, validation", "vlq1_detection_confusion.png")
