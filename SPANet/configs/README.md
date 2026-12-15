# SPANet configs for the single-lepton T'T' VLQ setup

Copies of the files used in our SPANet checkout (`event_files/` and `options_files/single_lepton_VLQ/` there).
Paths inside the options files are relative to the SPANet directory, so copy them there to train:

```bash
python -m spanet.train -of options_files/single_lepton_VLQ/nu_pxpypz.json -g 0 -e 200 -r 1 -l local_output -n nu_pxpypz_s1
```

| Options file | Event file | Regression |
|---|---|---|
| `timber_nobalance.json` | `single_lepton_VLQ_bfix_test.yaml` | none (`balance_particles: false`) |
| `nu_base.json` | `single_lepton_VLQ_bfix_test.yaml` | none |
| `nu_eta.json` | `single_lepton_VLQ_nueta.yaml` | neutrino eta |
| `nu_pxpypz.json` | `single_lepton_VLQ_nupxpypz.yaml` | neutrino px, py, pz (used for the Nov 2026 talk figures) |
| `nu_pxpypz_noperm.json` | `single_lepton_VLQ_nupxpypz_noperm.yaml` | neutrino px, py, pz; VLQ1 and VLQ2 not interchangeable (no EVENT permutation). Current model |
| `bkg_A.json`, `bkg_B.json` | `single_lepton_VLQ_nupxpypz_noperm.yaml` | as nu_pxpypz_noperm, trained on signal + ttbar + W+jets (3,409 each, `mergeH5.py`); Decay_Mode 8 ttbar, 9 W+jets; Signal 0/1 (A) or 1/2/3 (B); 100 epochs |

The `nu_*` files train on the h5 that `SPANet/h5Builder.py` makes from the SPA_ M-1700 2024 signal ntuple with neutrino truth.
