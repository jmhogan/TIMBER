import sys, argparse
import h5py, numpy as np

# Concatenate SPANet h5 files (from h5Builder.py) into one training file, e.g. signal + ttbar + W+jets.
# Every input must have the same datasets with the same shapes apart from the number of events.
# Attributes (e.g. Decay_Mode's true_T_decays_codes) are taken from the first input that has them.
# SPANet picks its validation events at random (dataset_randomization), so the order of the inputs does not matter.
#
#   python mergeH5.py <output.h5> <input1.h5> [<input2.h5> ...]

ap = argparse.ArgumentParser()
ap.add_argument("output"); ap.add_argument("inputs", nargs="+")
a = ap.parse_args()

files = [h5py.File(f, "r") for f in a.inputs]
names = []
files[0].visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
for f, path in zip(files[1:], a.inputs[1:]):
    other = []
    f.visititems(lambda n, o: other.append(n) if isinstance(o, h5py.Dataset) else None)
    if sorted(other) != sorted(names):
        sys.exit(f"{path} has different datasets: {sorted(set(names) ^ set(other))}")

with h5py.File(a.output, "w") as out:
    for n in names:
        data = np.concatenate([f[n][:] for f in files])
        ds = out.create_dataset(n, data=data)
        for f in files:
            if f[n].attrs:
                ds.attrs.update(f[n].attrs)
                break
counts = [f[names[0]].shape[0] for f in files]
print(f"Wrote {a.output}: {sum(counts)} events = " + " + ".join(f"{c} ({p.split('/')[-1]})" for c, p in zip(counts, a.inputs)))
