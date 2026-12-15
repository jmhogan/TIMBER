import sys, os, json, argparse
import numpy as np, uproot

# Does SPANet's decay-mode prediction agree with what is actually in the jets SPANet picked?
# Each true_T_decays code implies what VLQ1's fat jet and VLQ2's two fat jets contain:
#   leptonic side (VLQ1 jet): b (T -> bW, leptonic W, codes 10x) or the Z / H next to a leptonic top (codes 100x)
#   hadronic side (VLQ2 pair): {b, W}, {t, Z} or {t, H}
# From SPANet's chosen fat jets we rebuild a decay code twice: with their gen-matched labels (gcFatJet_truth) and with
# their ParticleNet tags (gcFatJet_PNWMtags), and compare those and SPANet's own Decay_Mode prediction with the truth.
# Labels: 0 light, 5 b, 6 t, 23 Z, 24 W, 25 H. Only single-lepton events (the 8 codes SPANet has classes for).
#
#   python spanetJetDecayCompare.py <RDF_ signal ntuple> <spanet friend root (spanetVLQReco.py)> [--train SPA_ntuple options.json]

ap = argparse.ArgumentParser()
ap.add_argument("ntuple"); ap.add_argument("friend")
ap.add_argument("--train", nargs=2, metavar=("SPA_NTUPLE", "OPTIONS_JSON"))
a = ap.parse_args()

CODES = [101, 105, 106, 1002, 1003, 1004, 1005, 1006]
FINAL = {1: "bWbW", 2: "tZtZ", 3: "tHtH", 4: "tZtH", 5: "tZbW", 6: "tHbW"}
SIDE = {"bW": 0, "tZ": 1, "tH": 2}
FS = {frozenset(["bW"]): 1, frozenset(["tZ"]): 2, frozenset(["tH"]): 3, frozenset(["tZ", "tH"]): 4,
      frozenset(["tZ", "bW"]): 5, frozenset(["tH", "bW"]): 6}

def lep_side(label):   # VLQ1's fat jet: b -> leptonic W (T -> bW); Z / H -> leptonic top (T -> tZ / tH)
    return {5: ("bW", 100), 23: ("tZ", 1000), 25: ("tH", 1000)}.get(int(label))

def had_side(l1, l2):  # VLQ2's two fat jets
    return {frozenset([5, 24]): "bW", frozenset([6, 23]): "tZ", frozenset([6, 25]): "tH"}.get(frozenset([int(l1), int(l2)]))

def code_from_jets(l_lep, l1, l2):
    lep, had = lep_side(l_lep), had_side(l1, l2)
    if lep is None or had is None:
        return -1
    return lep[1] + FS[frozenset([lep[0], had])]

t = uproot.open(a.ntuple)["Events_Nominal"].arrays(["gcFatJet_truth", "gcFatJet_PNWMtags", "true_decays_TT", "run", "luminosityBlock", "event"], library="np")
f = uproot.open(a.friend)["spanet"].arrays(["spa_VLQ1_jet", "spa_VLQ2_jet1", "spa_VLQ2_jet2", "spa_decay_mode"], library="np")
true = np.array([x[0] if len(x) else -1 for x in t["true_decays_TT"]])
n = len(true)

keep = np.isin(true, CODES)
if a.train:
    s = uproot.open(a.train[0])["Events_Nominal"].arrays(["run", "luminosityBlock", "event"], library="np")
    opt = json.load(open(a.train[1])); m = len(s["event"])
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(m) if opt["dataset_randomization"] > 0 else np.arange(m)
    tr = order[:int(round(opt["dataset_limit"] * opt["train_validation_split"] * m))]
    ids = set(zip(s["run"][tr], s["luminosityBlock"][tr], s["event"][tr]))
    keep &= np.array([k not in ids for k in zip(t["run"], t["luminosityBlock"], t["event"])])

def jet_label(labels, slot):   # slot 1-10 = gcFatJet index slot - 1
    i = slot - 1
    return labels[i] if 0 <= i < len(labels) else -2

from_truth, from_tags = np.full(n, -1), np.full(n, -1)
for ev in np.where(keep)[0]:
    s1, s2, s3 = f["spa_VLQ1_jet"][ev], f["spa_VLQ2_jet1"][ev], f["spa_VLQ2_jet2"][ev]
    from_truth[ev] = code_from_jets(*(jet_label(t["gcFatJet_truth"][ev], s) for s in (s1, s2, s3)))
    from_tags[ev] = code_from_jets(*(jet_label(t["gcFatJet_PNWMtags"][ev], s) for s in (s1, s2, s3)))
spa = f["spa_decay_mode"]
T, S, J, G = true[keep], spa[keep], from_truth[keep], from_tags[keep]
print(f"{keep.sum()} single-lepton signal events not used in training")

def rate(x):
    return f"{np.mean(x):6.1%}"
print("\nHow often each decay-mode estimate equals the true decay mode (full code / final state = code % 100):")
for name, est in [("SPANet Decay_Mode classifier", S), ("SPANet's jets, gen-matched labels", J), ("SPANet's jets, ParticleNet tags", G)]:
    ok = est >= 0
    print(f"  {name:36s} full {rate(est == T)}   final state {rate(est % 100 == T % 100)}   (defined in {rate(ok)})")

print("\nDoes the SPANet classifier agree with what is in the jets SPANet picked?")
okJ = J >= 0
print(f"  jets' gen labels form a valid decay: {rate(okJ)} of events")
print(f"  classifier == decay from jets' gen labels (where valid): {rate(S[okJ] == J[okJ])}")
print(f"  ... when the jets are the right ones (jet decay == truth): {rate(S[okJ & (J == T)] == T[okJ & (J == T)])}")
print(f"  ... when they are not:                                    {rate(S[okJ & (J != T)] == J[okJ & (J != T)])} agree with the jets, "
      f"{rate(S[okJ & (J != T)] == T[okJ & (J != T)])} with the truth")
okG = G >= 0
print(f"  classifier == decay from jets' ParticleNet tags (where valid): {rate(S[okG] == G[okG])}")

print("\nPer true decay mode: fraction correct")
print(f"  {'true mode':22s} {'n':>6s} {'classifier':>11s} {'jets (gen)':>11s} {'jets (tags)':>12s}")
for c in CODES:
    m = T == c
    print(f"  {c:5d} {FINAL[c % 10]:16s} {m.sum():6d} {rate(S[m] == c):>11s} {rate(J[m] == c):>11s} {rate(G[m] == c):>12s}")

print("\nWhat do SPANet's chosen VLQ1 jets contain (gen label), by true leptonic side?")
lab = {0: "light", 5: "b", 6: "t", 23: "Z", 24: "W", 25: "H", -2: "no jet"}
for side, codes in (("leptonic W (10x): expect b", [101, 105, 106]), ("leptonic top (100x): expect Z or H", [1002, 1003, 1004, 1005, 1006])):
    m = np.isin(true, codes) & keep
    labels = np.array([jet_label(t["gcFatJet_truth"][ev], f["spa_VLQ1_jet"][ev]) for ev in np.where(m)[0]])
    vals, cnt = np.unique(labels, return_counts=True)
    print(f"  {side:36s} " + ", ".join(f"{lab.get(int(v), v)} {c / cnt.sum():.0%}" for v, c in sorted(zip(vals, cnt), key=lambda x: -x[1])))
