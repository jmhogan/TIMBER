import sys, os, json
import h5py, numpy as np, uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# VLQ1 / VLQ2 masses built from the gen-matched jet assignment, from SPANet's assignment, and (if the ntuple has the
# reco_* branches from Tprime1lepSPANet.py) from the classical TBprimeReco. Same slot layout as h5Builder.py:
# 0 = lepton, 1-10 = gcFatJets, 11-20 = b-tagged gcJets. VLQ1 = jet + b + lepton + neutrino, VLQ2 = jet1 + jet2.
# The neutrino is the W-mass-constraint solution (WReco in eventReco.cc) unless SPANet regressed one:
# either px, py, pz, or eta alone (then MET pt and phi, with pz = MET sinh(eta)).
# Only SPANet's validation events are used, taken from the run's options.json (seeded split).
# Usage: python spanetVLQCompare.py <ntuple.root> <predictions.h5> <SPANet log dir (has options.json)> <output dir>

root_file, pred_file, log_dir, out_dir = sys.argv[1:5]
os.makedirs(out_dir, exist_ok=True)
n_Ak8 = 10
MW = 80.4

t = uproot.open(root_file)["Events_Nominal"].arrays(library="np")
pred = h5py.File(pred_file, "r")
def P(path):
    return pred[path if path in pred else "SpecialKey." + path][:]
n = len(t["lepton_pt"])
for old, new in {"gcFatJet_lep2idx": "vlqjetmatching_vlq1_jetidx", "gcFatJet_had1idx": "vlqjetmatching_vlq2_jet1idx",
                 "gcFatJet_had2idx": "vlqjetmatching_vlq2_jet2idx", "gcBJet_bidx": "vlqjetmatching_vlq1_bjetidx"}.items():
    if new not in t and old in t:
        t[new] = t[old]  # older ntuples

# SPANet validation events: same as JetReconstructionDataset.compute_limit_index
opt = json.load(open(os.path.join(log_dir, "options.json")))
split = opt["dataset_limit"] * opt["train_validation_split"]
lo, hi = int(round(split * n)), int(round(opt["dataset_limit"] * n))
order = np.random.RandomState(opt["dataset_randomization"]).permutation(n) if opt["dataset_randomization"] > 0 else np.arange(n)
val = np.sort(order[lo:hi])
print(f"{len(val)} validation events (dataset_randomization = {opt['dataset_randomization']})")

def p4(pt, eta, phi, m):
    px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
    return np.array([px, py, pz, np.sqrt(px**2 + py**2 + pz**2 + m**2)])

def mass(v):
    return np.sqrt(max(v[3]**2 - v[0]**2 - v[1]**2 - v[2]**2, 0.0))

def wreco_nu(lep, met_pt, met_phi):
    # numpy port of WReco in eventReco.cc: neutrino with the W mass constraint, pick the solution closest to MW
    mpx, mpy = met_pt * np.cos(met_phi), met_pt * np.sin(met_phi)
    lm2 = lep[3]**2 - lep[0]**2 - lep[1]**2 - lep[2]**2
    D = MW**2 - lm2 + 2 * (lep[0] * mpx + lep[1] * mpy)
    A = 4 * (lep[3]**2 - lep[2]**2)
    B = -4 * D * lep[2]
    C = 4 * lep[3]**2 * met_pt**2 - D**2
    det = B**2 - 4 * A * C
    if det >= 0:
        sols = [(mpx, mpy, (-B + s * np.sqrt(det)) / (2 * A)) for s in (1, -1)]
    else:
        pz = -B / (2 * A)
        alpha = (lep[0] * mpx + lep[1] * mpy) / met_pt
        delta = MW**2 - lm2
        A2 = 4 * (lep[2]**2 - lep[3]**2 + alpha**2)
        B2 = 4 * alpha * delta
        det2 = B2**2 - 4 * A2 * delta**2
        sols = [(mpx * pt / met_pt, mpy * pt / met_pt, pz) for pt in ((-B2 + s * np.sqrt(det2)) / (2 * A2) for s in (1, -1))]
    nus = [np.array([px, py, pz, np.sqrt(px**2 + py**2 + pz**2)]) for px, py, pz in sols]
    return min(nus, key=lambda nu: abs(mass(lep + nu) - MW))

def slot_p4(ev, slot, lep, bjets):
    if slot == 0: return lep
    if 1 <= slot <= n_Ak8 and slot - 1 < len(t["gcFatJet_pt"][ev]):
        i = slot - 1
        return p4(t["gcFatJet_pt"][ev][i], t["gcFatJet_eta"][ev][i], t["gcFatJet_phi"][ev][i], t["gcFatJet_mass"][ev][i])
    if slot > n_Ak8 and slot - 1 - n_Ak8 < len(bjets): return bjets[slot - 1 - n_Ak8]
    return np.zeros(4)

def vlq_masses(ev, jet, b, jet1, jet2, nu):
    lep = p4(t["lepton_pt"][ev], t["lepton_eta"][ev], t["lepton_phi"][ev], t["lepton_mass"][ev])
    btag = np.asarray(t["gcJet_BTagM"][ev]).astype(bool)
    bjets = [p4(*(t[f"gcJet_{v}"][ev][btag][i] for v in ("pt", "eta", "phi", "mass"))) for i in range(btag.sum())]
    v1 = lep + nu + slot_p4(ev, jet, lep, bjets) + (slot_p4(ev, b, lep, bjets) if b >= 0 else 0)
    v2 = slot_p4(ev, jet1, lep, bjets) + slot_p4(ev, jet2, lep, bjets)
    return mass(v1), mass(v2)

# Slots: gen-matched as written by h5Builder.py, SPANet from spanet.predict
truth_b = np.where((t["vlqjetmatching_vlq1_bjetidx"] >= 0) & (t["vlqjetmatching_vlq1_bjetidx"] < 10), t["vlqjetmatching_vlq1_bjetidx"] + 11, -1)
truth = np.stack([t["vlqjetmatching_vlq1_jetidx"] + 1, truth_b, t["vlqjetmatching_vlq2_jet1idx"] + 1, t["vlqjetmatching_vlq2_jet2idx"] + 1], 1)
# SPANet always predicts a b slot; keep it only when SPANet says VLQ1 is complete (detection probability >= 0.5),
# since VLQ1 is "absent" in the targets exactly when it has no b (T -> bW with a leptonic W)
spa_b = np.where(P("Targets/VLQ1/detection_probability") >= 0.5, P("Targets/VLQ1/b"), -1)
spanet = np.stack([P("Targets/VLQ1/jet"), spa_b, P("Targets/VLQ2/jet1"), P("Targets/VLQ2/jet2")], 1)
has_spa_nu = "Regressions/EVENT/neutrino_px" in pred or "SpecialKey.Regressions/EVENT/neutrino_px" in pred
if has_spa_nu:
    spa_nu = np.stack([P(f"Regressions/EVENT/neutrino_{v}") for v in ("px", "py", "pz")], 1)
elif "Regressions/EVENT/neutrino_eta" in pred or "SpecialKey.Regressions/EVENT/neutrino_eta" in pred:
    has_spa_nu = True
    met, phi = t["corrMET_pt"], t["corrMET_phi"]
    spa_nu = np.stack([met * np.cos(phi), met * np.sin(phi), met * np.sinh(P("Regressions/EVENT/neutrino_eta"))], 1)

methods = {"gen-matched assignment": [], "SPANet": []}
for ev in val:
    lep = p4(t["lepton_pt"][ev], t["lepton_eta"][ev], t["lepton_phi"][ev], t["lepton_mass"][ev])
    nu = wreco_nu(lep, t["corrMET_pt"][ev], t["corrMET_phi"][ev])
    methods["gen-matched assignment"].append(vlq_masses(ev, *truth[ev], nu))
    if has_spa_nu:
        px, py, pz = spa_nu[ev]
        nu = np.array([px, py, pz, np.sqrt(px**2 + py**2 + pz**2)])
    methods["SPANet"].append(vlq_masses(ev, *spanet[ev], nu))
if "reco_VLQ1_mass" in t:
    methods["classical (TBprimeReco)"] = list(zip(t["reco_VLQ1_mass"][val], t["reco_VLQ2_mass"][val]))
methods = {k: np.array(v, dtype=float) for k, v in methods.items()}

# Assignment agreement with the truth (VLQ2 pair compared as a set)
same_v1 = (spanet[val, 0] == truth[val, 0]) & (spanet[val, 1] == truth[val, 1])
same_v2 = np.all(np.sort(spanet[val, 2:], 1) == np.sort(truth[val, 2:], 1), 1)
print(f"SPANet matches the gen-matched assignment: VLQ1 {same_v1.mean():.3f}, VLQ2 {same_v2.mean():.3f}, both {(same_v1 & same_v2).mean():.3f}")
if "reco_VLQ1_jet_idx" in t:
    c1 = t["reco_VLQ1_jet_idx"][val] + 1 == truth[val, 0]
    c2 = np.all(np.sort(np.stack([t["reco_VLQ2_jet1_idx"][val], t["reco_VLQ2_jet2_idx"][val]], 1) + 1, 1) == np.sort(truth[val, 2:], 1), 1)
    print(f"Classical matches the gen-matched fat jets: VLQ1 jet {c1.mean():.3f}, VLQ2 pair {c2.mean():.3f}")

M = 1700
print(f"{'method':26s} {'VLQ':4s} {'median':>7s} {'IQR/2':>7s} {'|m-M|<20%':>10s}")
for k, v in methods.items():
    for j, name in enumerate(("VLQ1", "VLQ2")):
        m = v[:, j][v[:, j] > 0]
        q1, q2, q3 = np.percentile(m, [25, 50, 75])
        print(f"{k:26s} {name:4s} {q2:7.0f} {(q3 - q1) / 2:7.0f} {np.mean(np.abs(m - M) < 0.2 * M):10.3f}")

colors = {"gen-matched assignment": "#2a78d6", "SPANet": "#eb6834", "classical (TBprimeReco)": "#1baf7a"}
bins = np.linspace(0, 3400, 35)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, j, name in zip(axes, (0, 1), ("VLQ1 (leptonic: jet + b + lepton + neutrino)", "VLQ2 (hadronic: jet1 + jet2)")):
    for k, v in methods.items():
        ax.hist(v[:, j], bins=bins, histtype="step", linewidth=2, color=colors[k], label=k)
    ax.axvline(M, color="#8a8a85", linestyle="--", linewidth=1)
    ax.set_title(name, fontsize=13); ax.set_xlabel("mass [GeV]", fontsize=12); ax.tick_params(labelsize=11)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(axis="y", color="#e6e5e0", linewidth=0.8); ax.set_axisbelow(True)
axes[0].set_ylabel("events", fontsize=12)
axes[0].legend(frameon=False, fontsize=11, loc="upper left")
fig.suptitle(f"T' (M = {M} GeV) mass reconstruction, SPANet held-out events ({len(val)})", fontsize=13)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out_dir, f"vlq_mass_comparison.{ext}"), dpi=200, bbox_inches="tight")
print("Wrote", os.path.join(out_dir, "vlq_mass_comparison.png"))
