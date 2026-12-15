import sys, os, argparse
import h5py, numpy as np
import uproot

# Usage: python h5Builder.py [input.root] [output.h5] [--signal-label N] [--decay-mode-label N] [--max-events N]
# The input can be a local file or a root:// URL (needs a grid proxy).
#   --signal-label, --decay-mode-label   Signal / Decay_Mode values for events without truth (background, data), e.g. to
#                                        train with background: Signal 0 and Decay_Mode 8 (ttbar) or 9 (W+jets).
#                                        Defaults: Signal 0 for background MC (-1 for data), Decay_Mode -1 (ignored by SPANet).
#   --max-events                         only the first N events of the file
ap = argparse.ArgumentParser()
ap.add_argument("input", nargs="?", default="SPA_TprimeTprime_Par-M-1700_TuneCP5_13p6TeV_amcatnlo-pythia8_2024_0.root")
ap.add_argument("output", nargs="?", default="training2.h5")
ap.add_argument("--signal-label", type=int)
ap.add_argument("--decay-mode-label", type=int)
ap.add_argument("--max-events", type=int, default=0)
args = ap.parse_args()
file_str, out_file = args.input, args.output

# Sample type from the file name, as in Tprime1lepSPANet.py. Only signal has truth; for background and data the
# targets are written as -1, Decay_Mode as -1 and the neutrino as NaN, which SPANet ignores and spanet.predict needs.
sample_name = os.path.basename(file_str)
is_sig = "prime" in sample_name
is_mc = not any(s in sample_name for s in ("Single", "Muon", "EGamma"))
print(f"Sample type: {'signal' if is_sig else 'background' if is_mc else 'data'}")

# true_T_decays codes, in class order: Decay_Mode is the position in this list (same list in spanetVLQReco.py)
DECAY_CODES = [101, 105, 106, 1002, 1003, 1004, 1005, 1006]

tree = uproot.open(file_str)["Events_Nominal"]
print("Opened ROOT file")

n_events = min(tree.num_entries, args.max_events) if args.max_events > 0 else tree.num_entries
n_Ak8 = 10
n_Ak4 = 10
n_features = n_Ak4 + n_Ak8 + 1

# Read only the branches used here (RDF_ files have ~280); t.<branch> in the loop below is the arrays for one event
used = [f"{o}_{v}" for o in ("lepton", "gcFatJet", "gcJet") for v in ("pt", "eta", "phi", "mass", "sin_phi", "cos_phi")]
used += ["gcJet_BTagM", "corrMET_pt", "corrMET_phi", "corrMET_sin_phi", "corrMET_cos_phi", "isSig", "true_T_decays",
         "vlqjetmatching_vlq1_jetidx", "vlqjetmatching_vlq2_jet1idx", "vlqjetmatching_vlq2_jet2idx", "vlqjetmatching_vlq1_bjetidx"] + [f"true_nu_{v}" for v in ("px", "py", "pz", "eta")]
# Gen-matched jet indices: Tprime1lepSPANet.py names since 2026-11 (vlqjetmatching_*), or the older names
OLD_NAMES = {"vlqjetmatching_vlq1_jetidx": "gcFatJet_lep2idx", "vlqjetmatching_vlq2_jet1idx": "gcFatJet_had1idx",
             "vlqjetmatching_vlq2_jet2idx": "gcFatJet_had2idx", "vlqjetmatching_vlq1_bjetidx": "gcBJet_bidx"}
used += list(OLD_NAMES.values())
branches = tree.arrays([b for b in used if b in tree.keys()], library="np", entry_stop=n_events)
for new, old in OLD_NAMES.items():
    if new not in branches and old in branches:
        branches[new] = branches.pop(old)

# Some ntuples (e.g. the RDF_ files) have only phi: make sin_phi / cos_phi from it
for obj in ("lepton", "gcFatJet", "gcJet", "corrMET"):
    phi = branches[f"{obj}_phi"]
    for func, name in ((np.sin, "sin_phi"), (np.cos, "cos_phi")):
        if f"{obj}_{name}" in branches: continue
        if phi.dtype == object: # one array per event
            values = np.empty(len(phi), dtype=object)
            values[:] = [func(x) for x in phi]
        else:
            values = func(phi)
        branches[f"{obj}_{name}"] = values

# Truth (jet assignment, decay mode) is only in SPA_ signal ntuples from Tprime1lepSPANet.py. A signal file without it
# (e.g. an RDF_ file) gets the same placeholders as background, but Signal = 1.
has_truth = is_sig and "true_T_decays" in branches
if is_sig and not has_truth:
    print("Signal file without truth branches (true_T_decays): writing -1 targets and Decay_Mode, Signal = 1")

# Initialize jet and lepton arrays
mask_all = np.zeros((n_events, n_features))
mass_all = np.zeros((n_events, n_features))
pt_all = np.zeros((n_events, n_features))
eta_all = np.zeros((n_events, n_features))
cos_phi_all = np.zeros((n_events, n_features))
sin_phi_all = np.zeros((n_events, n_features))
btag_all = np.zeros((n_events, n_features))
leptag_all = np.zeros((n_events, n_features))

# Initialize MET arrays
met = np.zeros(n_events)
met_cos_phi = np.zeros(n_events)
met_sin_phi = np.zeros(n_events)

# Initialize True Index Arrays
# Integer dtype: SPANet uses these as jet-slot indices
lep2idx = np.zeros(n_events, dtype=np.int64)
had1idx = np.zeros(n_events, dtype=np.int64)
had2idx = np.zeros(n_events, dtype=np.int64)
bidx = np.zeros(n_events, dtype=np.int64)
lepidx = np.zeros(n_events, dtype=np.int64)

# Initialize Classifications arrays
# Integer dtype: SPANet's classification loss (cross entropy) needs integer labels
isSig = np.zeros(n_events, dtype=np.int64)
decayMode = np.zeros(n_events, dtype=np.int64)

# Regression targets: the gen neutrino from the leptonic W, if the ntuple has it (NaN = no target, ignored by SPANet)
has_nu = "true_nu_px" in branches
if has_nu:
    nu = {v: branches[f"true_nu_{v}"].astype(np.float64) for v in ("px", "py", "pz", "eta")}
    for values in nu.values():
        values[values == -99999] = np.nan # TIMBER's "not filled" default
    # An integer eta branch has lost its decimals, so recompute it from the momenta (each cut off by at most 1 GeV)
    if np.issubdtype(branches["true_nu_eta"].dtype, np.integer):
        print("true_nu_eta is an integer branch: computing neutrino_eta from px, py, pz")
        nu["eta"] = np.arcsinh(nu["pz"] / np.hypot(nu["px"], nu["py"]))
    neutrino = {f"neutrino_{v}": values for v, values in nu.items()}
elif not has_truth:
    has_nu = True
    neutrino = {f"neutrino_{v}": np.full(n_events, np.nan) for v in ("px", "py", "pz", "eta")}
else:
    print("No true_nu_* branches in the ntuple: writing no regression targets")

print("Initialized np arrays, beginning to loop over events")

class _Event:
    """Attribute access to one event's branch values (stands in for a PyROOT TTree entry)."""
    def __init__(self, branches, event):
        self._b, self._i = branches, event
    def __getattr__(self, name):
        return self._b[name][self._i]

for event in range(0,n_events):
    holder = 0 # initialize holder for transferring b index values
    t = _Event(branches, event)

    #print(f"Event #{event}")

    # Initialize padded fatjet arrays
    fatjet_padded_mass = np.full(n_Ak8, 0.0)
    fatjet_padded_pt = np.full(n_Ak8, 0.0)
    fatjet_padded_eta = np.full(n_Ak8, 0.0)
    fatjet_padded_sin_phi = np.full(n_Ak8, 0.0)
    fatjet_padded_cos_phi = np.full(n_Ak8, 0.0)
    fatjet_padded_btag = np.full(n_Ak8, 0.0)
    fatjet_padded_leptag = np.full(n_Ak8, 0.0)

    # Load fatjets from ROOT, keeping at most n_Ak8 (pt-ordered, so the softest are dropped)
    fatjet_mass = t.gcFatJet_mass[:n_Ak8]
    fatjet_pt = t.gcFatJet_pt[:n_Ak8]
    fatjet_eta = t.gcFatJet_eta[:n_Ak8]
    fatjet_sin_phi = t.gcFatJet_sin_phi[:n_Ak8]
    fatjet_cos_phi = t.gcFatJet_cos_phi[:n_Ak8]

    # Pad the arrays
    fatjet_padded_mass[:len(fatjet_mass)] = fatjet_mass
    fatjet_padded_pt[:len(fatjet_pt)] = fatjet_pt
    fatjet_padded_eta[:len(fatjet_eta)] = fatjet_eta
    fatjet_padded_sin_phi[:len(fatjet_sin_phi)] = fatjet_sin_phi
    fatjet_padded_cos_phi[:len(fatjet_cos_phi)] = fatjet_cos_phi

    # Initialize padded ak4 jet arrays
    jet_padded_mass = np.full(n_Ak4, 0.0)
    jet_padded_pt = np.full(n_Ak4, 0.0)
    jet_padded_eta = np.full(n_Ak4, 0.0)
    jet_padded_sin_phi = np.full(n_Ak4, 0.0)
    jet_padded_cos_phi = np.full(n_Ak4, 0.0)
    jet_padded_btag = np.full(n_Ak4, 0.0)

    btag_mask = np.asarray(t.gcJet_BTagM).astype(bool)

    # Get the ROOT branches and filter by btag, keeping at most n_Ak4
    bjets_mass = t.gcJet_mass[btag_mask][:n_Ak4]
    bjets_pt = t.gcJet_pt[btag_mask][:n_Ak4]
    bjets_eta = t.gcJet_eta[btag_mask][:n_Ak4]
    bjets_sin_phi = t.gcJet_sin_phi[btag_mask][:n_Ak4]
    bjets_cos_phi = t.gcJet_cos_phi[btag_mask][:n_Ak4]
    bjets_btag = t.gcJet_BTagM[btag_mask][:n_Ak4]

    # Fill the padded arrays with the filtered b-jets
    jet_padded_mass[:len(bjets_mass)] = bjets_mass
    jet_padded_pt[:len(bjets_pt)] = bjets_pt
    jet_padded_eta[:len(bjets_eta)] = bjets_eta
    jet_padded_sin_phi[:len(bjets_sin_phi)] = bjets_sin_phi
    jet_padded_cos_phi[:len(bjets_cos_phi)] = bjets_cos_phi
    jet_padded_btag[:len(bjets_btag)] = bjets_btag

    # Concatenate the arrays
    mass = np.concatenate(([t.lepton_mass], fatjet_padded_mass, jet_padded_mass))
    pt = np.concatenate(([t.lepton_pt], fatjet_padded_pt, jet_padded_pt))
    eta = np.concatenate(([t.lepton_eta], fatjet_padded_eta, jet_padded_eta))
    sin_phi = np.concatenate(([t.lepton_sin_phi], fatjet_padded_sin_phi, jet_padded_sin_phi))
    cos_phi = np.concatenate(([t.lepton_cos_phi], fatjet_padded_cos_phi, jet_padded_cos_phi))
    btag = np.concatenate(([0.0], np.full(n_Ak8, 0.0), jet_padded_btag))
    leptag = np.concatenate(([1.0], np.full(n_Ak8, 0.0), np.full(n_Ak4, 0.0)))

    # Append to 2d array
    mass_all[event] = mass
    pt_all[event] = pt
    eta_all[event] = eta
    cos_phi_all[event] = cos_phi
    sin_phi_all[event] = sin_phi
    btag_all[event] = btag
    leptag_all[event] = leptag
    
    # Append the MET values
    met[event] = t.corrMET_pt
    met_sin_phi[event] = t.corrMET_sin_phi
    met_cos_phi[event] = t.corrMET_cos_phi

    lepidx[event] = 0 # Lepton is always in the first slot
    if not has_truth:
        # No truth: -1 targets and Decay_Mode; Signal is 1 for signal, 0 for background MC and unknown (-1) for data
        lep2idx[event] = had1idx[event] = had2idx[event] = bidx[event] = -1
        isSig[event] = args.signal_label if args.signal_label is not None else 1 if is_sig else 0 if is_mc else -1
        decayMode[event] = args.decay_mode_label if args.decay_mode_label is not None else -1
        continue

    # Pass in training truth indices
    lep2idx[event] = t.vlqjetmatching_vlq1_jetidx + 1 # +1 in order to account for leptons in the front of the array
    had1idx[event] = t.vlqjetmatching_vlq2_jet1idx + 1
    had2idx[event] = t.vlqjetmatching_vlq2_jet2idx + 1
    if t.vlqjetmatching_vlq1_bjetidx != -1 and t.vlqjetmatching_vlq1_bjetidx < n_Ak4:
        holder = t.vlqjetmatching_vlq1_bjetidx + 11 # vlqjetmatching_vlq1_bjetidx indexes gcBJet (the b-tagged gcJets), matching the slots filled above
    else:
         holder = -1
    bidx[event] = holder # Need +11 since this is an ak4 index
    #print(f"{t.vlqjetmatching_vlq1_bjetidx}, {bidx[event]}")

    # Assign Classifications
    isSig[event] = t.isSig
    decayMode[event] = DECAY_CODES.index(t.true_T_decays)

# Fill MASK array
mask_all = (mass_all != 0) | (btag_all != 0) | (leptag_all != 0)
# Some jets have a negative mass (down to about -20 GeV for AK4 jets). SPANet log-normalizes mass, so a mass below -1
# gives NaN predictions for the whole event: clip at 0, after the mask so these jets stay in.
mass_all = np.maximum(mass_all, 0)

print("Finished looping events, now writing to h5")
                
with h5py.File(out_file, 'w') as f:
    Classifications = f.create_group('CLASSIFICATIONS')
    cEvent = Classifications.create_group('EVENT')
    Signal = cEvent.create_dataset('Signal', data=isSig)
    DecayMode = cEvent.create_dataset('Decay_Mode', data=decayMode)
    DecayMode.attrs['true_T_decays_codes'] = DECAY_CODES

    Inputs = f.create_group('INPUTS')
    Momenta = Inputs.create_group('Momenta')
    ds_mask = Momenta.create_dataset('MASK', data=mask_all)
    ds_mass = Momenta.create_dataset('mass', data=mass_all)
    ds_pt = Momenta.create_dataset('pt', data=pt_all)
    ds_eta = Momenta.create_dataset('eta', data=eta_all)
    ds_cos_phi = Momenta.create_dataset('cos_phi', data=cos_phi_all)
    ds_sin_phi = Momenta.create_dataset('sin_phi', data=sin_phi_all)
    ds_btag = Momenta.create_dataset('btag', data=btag_all)
    ds_leptag = Momenta.create_dataset('leptag', data=leptag_all)

    Met = Inputs.create_group('MET')
    ds_met = Met.create_dataset('met', data=met)
    ds_met_cos_phi = Met.create_dataset('cos_phi', data=met_cos_phi)
    ds_met_sin_phi = Met.create_dataset('sin_phi', data=met_sin_phi)

    Targets = f.create_group('TARGETS')
    VLQ1 = Targets.create_group('VLQ1')
    jet = VLQ1.create_dataset('jet', data=lep2idx)
    #lep = VLQ1.create_dataset('lep', data=lepidx)
    b = VLQ1.create_dataset('b', data=bidx)

    VLQ2 = Targets.create_group('VLQ2')
    jet1 = VLQ2.create_dataset('jet1', data=had1idx)
    jet2 = VLQ2.create_dataset('jet2', data=had2idx)

    if has_nu:
        Regressions = f.create_group('REGRESSIONS')
        rEvent = Regressions.create_group('EVENT')
        for name, values in neutrino.items():
            rEvent.create_dataset(name, data=values)