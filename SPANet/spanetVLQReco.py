import sys, os, json
import h5py, numpy as np
import ROOT
try:
    from TIMBER.Tools.Common import CompileCpp
except Exception:
    # No TIMBER installed (e.g. a condor job with only ROOT): declare the C++ files directly, as CompileCpp does for them
    def CompileCpp(path):
        ROOT.gInterpreter.Declare(open(path).read())

# Bring spanet.predict output back into TIMBER and compare it to the gen-matched jets and to the classical reconstruction.
#
# 1. Decode the predictions h5 into a friend tree "spanet" (same events, same order as the ntuple):
#      spa_VLQ1_jet, spa_VLQ1_b, spa_VLQ2_jet1, spa_VLQ2_jet2   SPANet input slots (0 = lepton, 1-10 = gcFatJets,
#                                                             11-20 = b-tagged gcJets, as in h5Builder.py)
#      spa_VLQ{1,2}_detection     probability the VLQ is fully reconstructable (VLQ1 is not when it has no b)
#      spa_VLQ{1,2}_assignment    probability of the chosen jets
#      spa_decay_mode             argmax of Decay_Mode, as a true_T_decays code
#      spa_decay_mode_prob, spa_signal_prob
#      spa_nu_px/py/pz            regressed neutrino, if the model has the regression
#      spa_nu_eta                 regressed neutrino eta, if the model has it: the neutrino is then MET pt and phi, with pz = MET sinh(eta)
#      spa_is_validation          1 for events SPANet did not train on (needs the run's options.json)
# 2. In RDataFrame, turn slots into TIMBER indices (spa_VLQ1_fatjet_idx, spa_VLQ1_bjet_idx (gcJet index), ...)
#    and build VLQ1 = jet + b + lepton + neutrino, VLQ2 = jet1 + jet2 with SPAVLQReco for the gen-matched and SPANet
#    assignments. The classical TBprimeReco results come from the ntuple if it has them (reco_* and tagTdecays from
#    Tprime1lepSPANet.py, or just the masses from the TBp vector in RDF_ files), and so do the RJR masses (R_VLQ*_Mass).
#    Files without gen matching (background, data, RDF_ files) skip the gen-matched masses and the match rates.
# 3. Write histograms and a tree "Events_SPANet" with all of the above to <output.root>, and print a summary.
#    The summary uses only spa_is_validation events: events SPANet trained on are not a fair comparison.
#
# The predictions h5 must come from the h5 built from this same ntuple (spanetPredict.py makes both).
# Run from the TIMBER repo root, with TIMBERPATH set to it (export TIMBERPATH=$PWD/):
#   python SPANet/spanetVLQReco.py <ntuple.root> <predictions.h5> <output.root> [<SPANet log dir>/options.json]
# Leave out options.json for a file SPANet did not train on (every event is then held out).

ntuple, pred_file, out_file = sys.argv[1:4]
options_file = sys.argv[4] if len(sys.argv) > 4 else None
tree = "Events_Nominal"
n_Ak8 = 10
DECAY_CODES = np.array([101, 105, 106, 1002, 1003, 1004, 1005, 1006]) # same list as h5Builder.py
# Models trained with background have two more Decay_Mode classes (h5Builder.py --decay-mode-label): 8 ttbar, 9 W+jets.
# spa_decay_mode then reports 8 or 9 for them, and their probabilities are spa_decay_prob_ttbar / spa_decay_prob_wjets.
BKG_CLASSES = {8: "ttbar", 9: "wjets"}

# ------------------ 1. Decode the predictions h5 into a friend tree -----------------
pred = h5py.File(pred_file, "r")
def P(path):
    return pred[path if path in pred else "SpecialKey." + path][:]
decay_probs = P("Classifications/EVENT/Decay_Mode")
# Models trained on the raw codes have 1007 outputs, and argmax is already the code
decay_argmax = decay_probs.argmax(axis=1)
n_dc = decay_probs.shape[1]
known = n_dc in (len(DECAY_CODES), len(DECAY_CODES) + len(BKG_CLASSES))
codes = np.concatenate([DECAY_CODES, list(BKG_CLASSES)])[:n_dc] if known else None
signal_probs = P("Classifications/EVENT/Signal")
cols = {
    "spa_VLQ1_jet": P("Targets/VLQ1/jet").astype(np.int32),
    "spa_VLQ1_b": P("Targets/VLQ1/b").astype(np.int32),
    "spa_VLQ2_jet1": P("Targets/VLQ2/jet1").astype(np.int32),
    "spa_VLQ2_jet2": P("Targets/VLQ2/jet2").astype(np.int32),
    "spa_VLQ1_detection": P("Targets/VLQ1/detection_probability").astype(np.float32),
    "spa_VLQ2_detection": P("Targets/VLQ2/detection_probability").astype(np.float32),
    "spa_VLQ1_assignment": P("Targets/VLQ1/assignment_probability").astype(np.float32),
    "spa_VLQ2_assignment": P("Targets/VLQ2/assignment_probability").astype(np.float32),
    "spa_decay_mode": (codes[decay_argmax] if known else decay_argmax).astype(np.int32),
    "spa_decay_mode_prob": decay_probs.max(axis=1).astype(np.float32),
    "spa_signal_prob": signal_probs[:, 1].astype(np.float32),
}
# "Signal" classifier trained with several values (1 signal, 2 ttbar, 3 W+jets): every class probability and the argmax
if signal_probs.shape[1] == 4:
    cols["spa_ttbar_prob"] = signal_probs[:, 2].astype(np.float32)
    cols["spa_wjets_prob"] = signal_probs[:, 3].astype(np.float32)
    cols["spa_process"] = signal_probs[:, 1:].argmax(axis=1).astype(np.int32) + 1   # 1 signal, 2 ttbar, 3 W+jets
# All Decay_Mode probabilities, one column per class (spa_decay_prob_101 ... spa_decay_prob_1006), so the reco tree
# keeps everything from the predictions h5 that the analysis uses
if known:
    for k, code in enumerate(codes):
        cols[f"spa_decay_prob_{BKG_CLASSES.get(int(code), code)}"] = decay_probs[:, k].astype(np.float32)
has_spa_nu = "Regressions/EVENT/neutrino_px" in pred or "SpecialKey.Regressions/EVENT/neutrino_px" in pred
if has_spa_nu:
    for v in ("px", "py", "pz"):
        cols[f"spa_nu_{v}"] = P(f"Regressions/EVENT/neutrino_{v}").astype(np.float32)
has_spa_eta = not has_spa_nu and ("Regressions/EVENT/neutrino_eta" in pred or "SpecialKey.Regressions/EVENT/neutrino_eta" in pred)
if has_spa_eta:
    cols["spa_nu_eta"] = P("Regressions/EVENT/neutrino_eta").astype(np.float32)

# Validation events: same as JetReconstructionDataset.compute_limit_index in SPANet
n = len(cols["spa_VLQ1_jet"])
is_val = np.ones(n, dtype=np.int32)
if options_file:
    opt = json.load(open(options_file))
    split = opt["dataset_limit"] * opt["train_validation_split"]
    order = np.random.RandomState(opt["dataset_randomization"]).permutation(n) if opt["dataset_randomization"] > 0 else np.arange(n)
    is_val[:] = 0
    is_val[order[int(round(split * n)):int(round(opt["dataset_limit"] * n))]] = 1
else:
    print("No options.json given: treating every event as held out. Only true if SPANet never trained on this file.")
cols["spa_is_validation"] = is_val

os.makedirs(os.path.dirname(os.path.abspath(out_file)), exist_ok=True)
friend_file = os.path.splitext(out_file)[0] + "_spanet_friend.root"
from_numpy = getattr(ROOT.RDF, "FromNumpy", None) or ROOT.RDF.MakeNumpyDataFrame  # renamed in ROOT 6.28
from_numpy(cols).Snapshot("spanet", friend_file)

ntuple_tfile = ROOT.TFile.Open(ntuple)
events = ntuple_tfile.Get(tree)
if events.GetEntries() != len(is_val):
    sys.exit(f"ntuple has {events.GetEntries()} events but the predictions have {len(is_val)}")
# TIMBER's multithreaded Snapshot marks the tree "entries reshuffled", and ROOT then refuses friends. The friend is still
# aligned: h5Builder.py reads the tree in stored entry order, which is the order of the predictions and of the friend.
events.ResetBit(ROOT.TTree.kEntriesReshuffled)
events.AddFriend("spanet", friend_file)

CompileCpp('TIMBER/Framework/include/common.h')
CompileCpp('TIMBER/Framework/Tprime1lep/eventReco.cc')
CompileCpp('TIMBER/Framework/Tprime1lep/StandardTT_fatjet_matching.cc')  # defines get_daughters, used by SPANet_functions.cc
CompileCpp('TIMBER/Framework/Tprime1lep/SPANet_functions.cc')

df = ROOT.RDataFrame(events)
columns = [str(c) for c in df.GetColumnNames()]
# Gen-matched jet indices (SPA_ signal ntuples from Tprime1lepSPANet.py only): without them, skip the gen-matched masses
# and the match rates. Older ntuples use the old names (gcFatJet_lep2idx, gcFatJet_had1idx, gcFatJet_had2idx, gcBJet_bidx).
for old, new in {"gcFatJet_lep2idx": "vlqjetmatching_vlq1_jetidx", "gcFatJet_had1idx": "vlqjetmatching_vlq2_jet1idx",
                 "gcFatJet_had2idx": "vlqjetmatching_vlq2_jet2idx", "gcBJet_bidx": "vlqjetmatching_vlq1_bjetidx"}.items():
    if new not in columns and old in columns:
        df = df.Define(new, old)
        columns.append(new)
has_genmatch = all(c in columns for c in ("vlqjetmatching_vlq1_jetidx", "vlqjetmatching_vlq2_jet1idx", "vlqjetmatching_vlq2_jet2idx", "vlqjetmatching_vlq1_bjetidx", "true_T_decays"))
if not has_genmatch:
    print("No gen-matched columns in the ntuple (background, data, or an RDF_ file): only SPANet and the classical methods are written")
# Classical TBprimeReco: reco_* from Tprime1lepSPANet.py (with fat jet indices), or else masses from the TBp vector that
# RDF_ files from Tprime1lepRUN3.py keep (TBp[2], TBp[3] are the T'T' masses, -999 if TBprimeReco found none)
has_reco = "reco_VLQ1_mass" in columns
has_reco_idx = has_reco and "reco_VLQ1_jet_idx" in columns
if not has_reco and "TBp" in columns:
    df = df.Define("reco_VLQ1_mass", "TBp[2]").Define("reco_VLQ2_mass", "TBp[3]")
    has_reco = True
if not has_reco:
    print("No reco_* or TBp columns in the ntuple: rerun Tprime1lepSPANet.py with recoVars for the classical comparison")
# RestFrames (RJR) masses, in RDF_ files
has_rjr = "R_VLQ1_Mass" in columns and "R_VLQ2_Mass" in columns

# ------------------ 2. Slots -> TIMBER indices, and the VLQs -----------------
def fatjet_idx(slot):
    return f"{slot} >= 1 && {slot} <= {n_Ak8} && {slot} - 1 < (int)gcFatJet_pt.size() ? {slot} - 1 : -1"

# SPANet always predicts a b slot; keep it only when SPANet says VLQ1 is complete,
# since VLQ1 is "absent" in the targets exactly when it has no b (T -> bW with a leptonic W)
df = (df.Define("spa_b", "spa_VLQ1_detection >= 0.5 ? spa_VLQ1_b : -1")
        .Define("spa_VLQ1_fatjet_idx", fatjet_idx("spa_VLQ1_jet"))
        .Define("spa_VLQ1_bjet_idx", "SPABSlotToJetIdx(spa_b, gcJet_BTagM)")
        .Define("spa_VLQ2_fatjet1_idx", fatjet_idx("spa_VLQ2_jet1"))
        .Define("spa_VLQ2_fatjet2_idx", fatjet_idx("spa_VLQ2_jet2")))
if has_genmatch:
    df = df.Define("genmatched_b", "vlqjetmatching_vlq1_bjetidx >= 0 && vlqjetmatching_vlq1_bjetidx < 10 ? vlqjetmatching_vlq1_bjetidx + 11 : -1")

# b-jets: the ntuple's gcBJet_* (= gcJet_*[gcJet_BTagM == 1] in Tprime1lepSPANet.py / Tprime1lepRUN3.py), in gcJet order,
# which is the order of the b slots 11-20 in h5Builder.py. Made the same way if an ntuple lacks them.
for v in ("pt", "eta", "phi", "mass"):
    if f"gcBJet_{v}" not in columns:
        df = df.Define(f"gcBJet_{v}", f"gcJet_{v}[gcJet_BTagM == 1]")
df = (df.Define("rec_lepton_lv", "TLorentzVector v; v.SetPtEtaPhiM(lepton_pt, lepton_eta, lepton_phi, lepton_mass); return v;")
        .Define("rec_Wnu_nu_lv", "WReco(corrMET_pt, corrMET_phi, rec_lepton_lv)[1]"))

objects = "lepton_pt, lepton_eta, lepton_phi, lepton_mass, gcFatJet_pt, gcFatJet_eta, gcFatJet_phi, gcFatJet_mass, gcBJet_pt, gcBJet_eta, gcBJet_phi, gcBJet_mass"
wnu = "rec_Wnu_nu_lv.Px(), rec_Wnu_nu_lv.Py(), rec_Wnu_nu_lv.Pz()"
spa_nu = "spa_nu_px, spa_nu_py, spa_nu_pz" if has_spa_nu else wnu
if has_spa_eta:
    spa_nu = "corrMET_pt * cos(corrMET_phi), corrMET_pt * sin(corrMET_phi), corrMET_pt * sinh(spa_nu_eta)"
df = df.Define("spa_VLQ", f"SPAVLQReco(spa_VLQ1_jet, spa_b, spa_VLQ2_jet1, spa_VLQ2_jet2, {spa_nu}, {objects})")
methods = {"spa": ("spa_VLQ1_mass", "spa_VLQ2_mass")}
if has_genmatch:
    df = df.Define("genmatched_VLQ", f"SPAVLQReco(vlqjetmatching_vlq1_jetidx + 1, genmatched_b, vlqjetmatching_vlq2_jet1idx + 1, vlqjetmatching_vlq2_jet2idx + 1, {wnu}, {objects})")
    methods = {"genmatched": ("genmatched_VLQ1_mass", "genmatched_VLQ2_mass"), **methods}
for m in methods:
    df = df.Define(f"{m}_VLQ1_mass", f"{m}_VLQ[0]").Define(f"{m}_VLQ2_mass", f"{m}_VLQ[2]")
if has_reco:
    methods["reco"] = ("reco_VLQ1_mass", "reco_VLQ2_mass")
if has_rjr:
    methods["rjr"] = ("R_VLQ1_Mass", "R_VLQ2_Mass")

# Does each method pick the gen-matched jets? Fat jets are compared by gcFatJet index, the VLQ2 pair as a set.
# The classical method's b is chosen among all gcJets, so only its fat jets are compared.
def same_pair(a1, a2):
    return (f"std::min({a1}, {a2}) == std::min(vlqjetmatching_vlq2_jet1idx, vlqjetmatching_vlq2_jet2idx) && "
            f"std::max({a1}, {a2}) == std::max(vlqjetmatching_vlq2_jet1idx, vlqjetmatching_vlq2_jet2idx)")
rate_cols = []
if has_genmatch:
    df = (df.Define("spa_VLQ1_correct", "int(spa_VLQ1_fatjet_idx == vlqjetmatching_vlq1_jetidx && spa_b == genmatched_b)")
            .Define("spa_VLQ1_fatjet_correct", "int(spa_VLQ1_fatjet_idx == vlqjetmatching_vlq1_jetidx)")
            .Define("spa_VLQ2_correct", f"int({same_pair('spa_VLQ2_fatjet1_idx', 'spa_VLQ2_fatjet2_idx')})")
            .Define("spa_decay_correct", "int(spa_decay_mode == true_T_decays)"))
    rate_cols += ["spa_VLQ1_correct", "spa_VLQ1_fatjet_correct", "spa_VLQ2_correct", "spa_decay_correct"]
if has_genmatch and has_reco_idx:
    rate_cols += ["reco_VLQ1_fatjet_correct", "reco_VLQ2_correct", "reco_decay_correct"]
    # tagTdecays uses 1-6 for bWbW, tZtZ, tHtH, tZtH, tZbW, tHbW; true_T_decays adds 100 (leptonic W) or 1000 (leptonic t)
    df = (df.Define("reco_VLQ1_fatjet_correct", "int(reco_VLQ1_jet_idx == vlqjetmatching_vlq1_jetidx)")
            .Define("reco_VLQ2_correct", f"int({same_pair('reco_VLQ2_jet1_idx', 'reco_VLQ2_jet2_idx')})")
            .Define("reco_decay_correct", "int(tagTdecays == true_T_decays % 100)"))

# ------------------ 3. Outputs -----------------
held_out = df.Filter("spa_is_validation == 1", "SPANet held-out events")
hists = []
for m, (m1, m2) in methods.items():
    hists.append(held_out.Histo1D((f"{m}_VLQ1_mass", f"{m} VLQ1;VLQ1 mass [GeV];events", 68, 0, 3400), m1))
    hists.append(held_out.Histo1D((f"{m}_VLQ2_mass", f"{m} VLQ2;VLQ2 mass [GeV];events", 68, 0, 3400), m2))
rates = {c: held_out.Mean(c) for c in rate_cols}
n_held = held_out.Count()
# Fraction of held-out events with a mass within 20% of the signal mass, and with any mass at all (TBp gives -999 if none)
M = 1700
window = {c: held_out.Define("in_window", f"abs({c} - {M}) < {0.2 * M}").Mean("in_window") for pair in methods.values() for c in pair}
found = {c: held_out.Define("found", f"{c} > 0").Mean("found") for pair in methods.values() for c in pair}

keep = [c for c in cols] + ["spa_b", "spa_VLQ1_fatjet_idx", "spa_VLQ1_bjet_idx", "spa_VLQ2_fatjet1_idx", "spa_VLQ2_fatjet2_idx"]
if has_genmatch:
    keep += ["genmatched_b", "true_T_decays", "vlqjetmatching_vlq1_jetidx", "vlqjetmatching_vlq2_jet1idx", "vlqjetmatching_vlq2_jet2idx", "vlqjetmatching_vlq1_bjetidx"]
keep += [c for c in rates] + [c for pair in methods.values() for c in pair]
keep += [c for c in ("tagTdecays", "reco_VLQ1_jet_idx", "reco_VLQ2_jet1_idx", "reco_VLQ2_jet2_idx", "genWeight", "run", "luminosityBlock", "event") if c in columns]
# Events_SPANet keeps the input's event order (this script runs single-threaded: do not enable ROOT.EnableImplicitMT),
# so it can be added as a friend of Events_Nominal: events.AddFriend("Events_SPANet", out_file)
df.Snapshot("Events_SPANet", out_file, keep)

out = ROOT.TFile.Open(out_file, "UPDATE")
for h in hists:
    h.Write()
out.Close()

print(f"Held-out events: {n_held.GetValue()}")
for c, r in rates.items():
    print(f"  {c:26s} {r.GetValue():.3f}")
print(f"  {'mass':16s} {'mean':>6s} {'RMS':>5s} {'found':>6s} {f'|m-{M}|<20%':>11s}   (mean, RMS: found masses in 0-3400)")
for h in hists:
    c = dict(zip((f"{m}_VLQ{j}_mass" for m in methods for j in (1, 2)), (c for pair in methods.values() for c in pair)))[h.GetName()]
    print(f"  {h.GetName():16s} {h.GetMean():6.0f} {h.GetRMS():5.0f} {found[c].GetValue():6.3f} {window[c].GetValue():11.3f}")
print("Wrote", out_file)
