import sys, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# Pipeline diagram for slides: TIMBER ntuple -> h5 -> SPANet -> back into TIMBER.
# Usage: python talkPipelineDiagram.py <output dir>
out = sys.argv[1] if len(sys.argv) > 1 else "talk_figures"
os.makedirs(out, exist_ok=True)

INK, MUTED, LINE = "#1f1f1f", "#55555a", "#8a8a85"
FILL, ACCENT_FILL, ACCENT = "#f4f4f1", "#e3eefc", "#2a78d6"

steps = [
    ("TIMBER", "Tprime1lepSPANet.py\nTprime1lepRUN3.py",
     "NanoAOD → selected events\n1 lepton, MET > 60 GeV,\nHT > 510 GeV,\n≥ 3 AK8 jets, ≥ 1 b tag\n\nsignal: gen-matched jets\n= training targets"),
    ("h5 builder", "h5Builder.py",
     "21 input slots per event:\n1 lepton\n10 AK8 jets\n10 b-tagged AK4 jets\n+ MET\n\ntargets: slots of VLQ1, VLQ2"),
    ("SPANet", "attention network",
     "assigns jets to VLQ1, VLQ2;\nsymmetric under swapping\nidentical jets\n\ntrained on T'T' signal\n(M = 1700 GeV)"),
    ("SPANet outputs", "spanet.predict",
     "VLQ1 = AK8 + b jet\nVLQ2 = AK8 + AK8\nneutrino px, py, pz\ndecay mode (8 classes)\n\nany sample: signal,\nbackground, data"),
    ("Back in TIMBER", "spanetVLQReco.py",
     "slots → TIMBER jet indices\nVLQ1 = jet + b + ℓ + ν\nVLQ2 = jet1 + jet2\n\ncompared with the\nclassical method and RJR"),
]

W, H, GAP = 4.1, 4.6, 0.6
fig, ax = plt.subplots(figsize=(len(steps) * (W + GAP) * 0.78, 5.4))
for i, (title, code, body) in enumerate(steps):
    x = i * (W + GAP)
    accent = title.startswith("SPANet")
    ax.add_patch(FancyBboxPatch((x, 0), W, H, boxstyle="round,pad=0.02,rounding_size=0.12",
                                facecolor=ACCENT_FILL if accent else FILL, edgecolor=ACCENT if accent else LINE, linewidth=1.6))
    ax.text(x + W / 2, H - 0.32, title, ha="center", va="center", fontsize=15, fontweight="bold", color=INK)
    ax.text(x + W / 2, H - 0.72, code, ha="center", va="top", fontsize=10.5, color=MUTED, family="monospace")
    ax.text(x + W / 2, H - 1.45, body, ha="center", va="top", fontsize=11.5, color=INK, linespacing=1.35)
    if i < len(steps) - 1:
        ax.add_patch(FancyArrowPatch((x + W + 0.06, H / 2), (x + W + GAP - 0.06, H / 2), arrowstyle="-|>", mutation_scale=18,
                                     color=INK, linewidth=1.6))

# One command runs build -> predict -> back into TIMBER
x0, x1 = 1 * (W + GAP), 4 * (W + GAP) + W
ax.annotate("", xy=(x0, -0.35), xytext=(x1, -0.35), arrowprops=dict(arrowstyle="|-|", color=MUTED, linewidth=1.2, mutation_scale=6))
ax.text((x0 + x1) / 2, -0.62, "spanetPredict.py: one command for any ntuple, local file or root:// URL",
        ha="center", va="top", fontsize=11.5, color=MUTED)

ax.set_xlim(-0.2, len(steps) * (W + GAP) - GAP + 0.2)
ax.set_ylim(-1.1, H + 0.2)
ax.set_aspect("equal"); ax.axis("off")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, f"pipeline.{ext}"), dpi=200, bbox_inches="tight")
print("Wrote", os.path.join(out, "pipeline.png"))
