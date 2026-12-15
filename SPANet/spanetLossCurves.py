import sys, os, glob, argparse
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tensorboard.backend.event_processing.event_accumulator import EventAccumulator

# Loss vs epoch for the training events and the held-back (validation) events, from a SPANet run's TensorBoard log.
# Training losses (loss/*) are logged per step and averaged here per epoch; validation losses (val_loss/*, logged by our
# SPANet copy's validation_step) are already per-epoch averages. When the validation loss turns up while the training loss
# keeps falling, the network is overtraining. Also plots the validation accuracies SPANet logs.
# Runs from before val_loss was added only get the training loss and the validation accuracies.
#
#   python spanetLossCurves.py <run dir (has events.out.tfevents*)> <output.png> [--label NAME]

ap = argparse.ArgumentParser()
ap.add_argument("run"); ap.add_argument("out"); ap.add_argument("--label", default="")
a = ap.parse_args()

f = sorted(glob.glob(os.path.join(a.run, "events.out.tfevents*")))[-1]
ea = EventAccumulator(f, size_guidance={"scalars": 0}); ea.Reload()
tags = ea.Tags()["scalars"]
step_epoch = sorted((e.step, e.value) for e in ea.Scalars("epoch"))
steps, epochs = np.array([s for s, _ in step_epoch]), np.array([e for _, e in step_epoch])

def per_epoch(tag):
    out = defaultdict(list)
    for e in ea.Scalars(tag):
        i = np.searchsorted(steps, e.step, side="right") - 1
        out[int(epochs[max(i, 0)])].append(e.value)
    ep = np.array(sorted(out)); return ep, np.array([np.mean(out[k]) for k in ep])

parts = [("total_loss", "total loss"), ("VLQ1/assignment_loss", "VLQ1 assignment"), ("VLQ2/assignment_loss", "VLQ2 assignment"),
         ("classification/EVENT/Decay_Mode", "Decay_Mode classification"), ("classification/EVENT/Signal", "Signal classification"),
         ("regression/EVENT/neutrino_pz", "neutrino pz regression")]
parts = [(k, n) for k, n in parts if f"loss/{k}" in tags]
accs = [t for t in ("validation_average_jet_accuracy", "CLASSIFICATION/EVENT/Decay_Mode_accuracy", "CLASSIFICATION/EVENT/Signal_accuracy") if t in tags]
has_val = any(t.startswith("val_loss/") for t in tags)

n = len(parts) + 1
cols = 4; rows = (n + cols - 1) // cols
fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 3.3 * rows), squeeze=False)
axes = axes.flat
print(f"{'quantity':28s} {'best val epoch':>14s} {'val at best':>11s} {'val at end':>10s} {'train at end':>12s}")
for (k, name), ax in zip(parts, axes):   # parts first: zip must not take an extra panel from axes
    ep, tr = per_epoch(f"loss/{k}")
    ax.plot(ep, tr, color="#2a78d6", linewidth=1.8, label="training events")
    if f"val_loss/{k}" in tags:
        ev, va = per_epoch(f"val_loss/{k}")
        ax.plot(ev, va, color="#eb6834", linewidth=1.8, linestyle="--", label="held-back events")
        b = int(np.argmin(va)); ax.axvline(ev[b], color="#8a8a85", linewidth=1, linestyle=":")
        print(f"{name:28s} {ev[b]:14d} {va[b]:11.3f} {va[-1]:10.3f} {tr[-1]:12.3f}")
    ax.set_title(name, fontsize=11, loc="left"); ax.set_xlabel("epoch")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax = next(axes)
colors = ["#1baf7a", "#7a5cc6", "#d4a017"]
for t, c in zip(accs, colors):
    ep, v = per_epoch(t)
    ax.plot(ep, v, color=c, linewidth=1.8, label=t.split("/")[-1].replace("validation_average_", "").replace("_accuracy", ""))
ax.set_title("validation accuracy", fontsize=11, loc="left"); ax.set_xlabel("epoch"); ax.legend(frameon=False, fontsize=8)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
for rest in axes: rest.axis("off")
fig.axes[0].legend(frameon=False, fontsize=9)
note = "" if has_val else "  (no held-back loss logged in this run: it predates val_loss)"
fig.suptitle(f"SPANet loss vs epoch{(': ' + a.label) if a.label else ''}{note}", fontsize=12)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.splitext(a.out)[0] + "." + ext, dpi=170, bbox_inches="tight")
print("Wrote", a.out)
