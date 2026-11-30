# Re-score SPANet checkpoints on their own validation split: SPANet's metric as-is vs with the symmetric-pair sort fixed.
# Usage (from the SPANet directory): PYTHONPATH=. python <path>/spanetRescore.py <log_dir> [<log_dir> ...]
# Columns: validation_average_jet_accuracy, validation_accuracy (both VLQs right), jet/accuracy_1_of_1, jet/accuracy_1_of_2
import sys, glob, os, numpy as np, torch
from spanet.evaluation import load_model

KEYS = ["validation_average_jet_accuracy", "validation_accuracy", "jet/accuracy_1_of_1", "jet/accuracy_1_of_2"]

def score(m, fixed):
    out = []
    with torch.no_grad():
        for sources, num_jets, targets, reg, cls in m.val_dataloader():
            jp, ps, r, c = m.predict(sources)
            st = np.zeros(len(targets), dtype=object); sm = np.zeros((len(targets), len(num_jets)), bool); sw = np.zeros((len(targets), len(num_jets)))
            for i, (tg, mk, w) in enumerate(targets): st[i] = tg.numpy().copy(); sm[i] = mk.numpy(); sw[i] = w.numpy()
            for tgt, pr, dec in zip(st, jp, m.branch_decoders):
                for idx in dec.permutation_indices:
                    if fixed and len(idx) == 1: idx = list(idx[0])   # the fix: unwrap [(0, 1)] -> [0, 1]
                    if len(idx) > 1: pr[:, idx] = np.sort(pr[:, idx]); tgt[:, idx] = np.sort(tgt[:, idx])
            out.append(m.compute_metrics(jp, ps, st, sm, sw))
    return {k: float(np.nanmean([o[k] for o in out])) for k in KEYS}

for log_dir in sys.argv[1:]:
    for ck in sorted(glob.glob(f"{log_dir}/checkpoints/*.ckpt")):
        m = load_model(log_dir, None, checkpoint=ck)
        m.options.num_dataloader_workers = 0
        a, b = score(m, False), score(m, True)
        print(f"{log_dir.split('/')[-2]:14s} {os.path.basename(ck)[:60]:60s} | as-is " +
              " ".join(f"{a[k]:.3f}" for k in KEYS) + " | fixed " + " ".join(f"{b[k]:.3f}" for k in KEYS), flush=True)
