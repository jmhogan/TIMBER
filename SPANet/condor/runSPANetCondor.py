#!/usr/bin/env python3
# Submit condor jobs that run SPANet build -> predict -> reconstruct on every ntuple in an EOS folder.
# Modelled on condor/runCondor.py and condor/condor.sh; EOS is accessed only through xrootd ("eos root://cmseos.fnal.gov ...").
#
# Without --submit this is a dry run: it lists inputs, groups them into jobs and writes the .job files, but creates
# nothing on EOS and submits nothing.
#
#   python3 SPANet/condor/runSPANetCondor.py --bundle spanet_bundle.tar.gz --condor-dir ~/nobackup/condor_SPANet_Nov2026 \
#       [--indir /store/user/lpchtop/TTBB_Jun2026_Run3/] [--outdir /store/user/lpchtop/TTBB_Nov2026_Run3_SPAnet/] \
#       [--match TprimeTprime] [--gb-per-job 1.5] [--max-jobs 1] [--missing-only] [--submit]
#
#   --missing-only   only inputs without an output (<name>_SPANet_reco.root) in --outdir (use this to resubmit failed or crashed jobs)
#                    (inputs with no events never get outputs, so they are resubmitted too; they take seconds)
#   --max-jobs N     submit only the first N jobs (for a test)
# Needs a grid proxy for the jobs to write to EOS: voms-proxy-init --voms cms --valid 168:00

import argparse, os, subprocess, sys, time

ap = argparse.ArgumentParser()
ap.add_argument("--indir", default="/store/user/lpchtop/TTBB_Jun2026_Run3/")
ap.add_argument("--outdir", default="/store/user/lpchtop/TTBB_Nov2026_Run3_SPAnet/")
ap.add_argument("--bundle", required=True, help="tarball from makeSPANetBundle.sh")
ap.add_argument("--condor-dir", required=True, help="where .job/.out/.err/.log files go (outside the git area)")
ap.add_argument("--match", default="", help="only input files whose name contains this")
ap.add_argument("--gb-per-job", type=float, default=1.5)
ap.add_argument("--max-files-per-job", type=int, default=25)
ap.add_argument("--max-jobs", type=int, default=0)
ap.add_argument("--missing-only", action="store_true")
ap.add_argument("--submit", action="store_true")
a = ap.parse_args()

EOS = ["eos", "root://cmseos.fnal.gov"]
OUTPUTS = ("_SPANet_reco.root",)
indir, outdir = a.indir.rstrip("/") + "/", a.outdir.rstrip("/") + "/"
here = os.path.dirname(os.path.abspath(__file__))
bundle = os.path.abspath(a.bundle)
if not os.path.exists(bundle):
    sys.exit("no bundle " + bundle)

def eos_ls_l(path):
    r = subprocess.run(EOS + ["ls", "-l", path], capture_output=True, text=True)
    files = {}
    for line in r.stdout.splitlines():
        w = line.split()
        if len(w) >= 9 and not line.startswith("d"):
            files[w[-1]] = int(w[4])
    return files, r.returncode

inputs, rc = eos_ls_l(indir)
if rc:
    sys.exit("cannot list " + indir)
inputs = {n: s for n, s in inputs.items() if n.endswith(".root") and a.match in n}
if a.missing_only:
    done, _ = eos_ls_l(outdir)
    inputs = {n: s for n, s in inputs.items() if not all(n[:-5] + o in done for o in OUTPUTS)}
print(f"{len(inputs)} input files, {sum(inputs.values()) / 1e9:.1f} GB")
if not inputs:
    sys.exit(0)

# Group into jobs of about --gb-per-job, largest files first so the big signal files spread out
jobs, cur, size = [], [], 0
for n, s in sorted(inputs.items(), key=lambda x: -x[1]):
    if cur and (size + s > a.gb_per_job * 1e9 or len(cur) >= a.max_files_per_job):
        jobs.append(cur); cur, size = [], 0
    cur.append(n); size += s
jobs.append(cur)
if a.max_jobs:
    jobs = jobs[:a.max_jobs]
print(f"{len(jobs)} jobs")

stamp = time.strftime("%Y%m%d_%H%M%S")
cdir = os.path.join(os.path.abspath(os.path.expanduser(a.condor_dir)), stamp)
os.makedirs(cdir, exist_ok=True)
if a.submit:
    subprocess.run(EOS + ["mkdir", "-p", outdir], check=True)
# Job files are named after the job number and its first sample; jobs_index.txt lists every job's samples
index = open(os.path.join(cdir, "jobs_index.txt"), "w")
for i, files in enumerate(jobs):
    args = " ".join([outdir] + [indir + f for f in files])
    tag = f"spanet_{i}_{files[0][:-5]}"
    index.write(f"{tag}: {len(files)} inputs: {' '.join(files)}\n")
    job = os.path.join(cdir, f"{tag}.job")
    with open(job, "w") as j:
        j.write(f"""use_x509userproxy = true
universe = vanilla
Executable = {here}/spanet_condor.sh
Should_Transfer_Files = YES
WhenToTransferOutput = ON_EXIT
Transfer_Input_Files = {bundle}
request_cpus = 1
request_memory = 4000
Output = {tag}.out
Error = {tag}.err
Log = {tag}.log
Notification = Never
Arguments = {args}

Queue 1
""")
    if a.submit:
        # through the shell: on cmslpc condor_submit is a wrapper script without a #! line
        subprocess.run(f"condor_submit {job}", shell=True, cwd=cdir, check=True)
        time.sleep(0.5)
index.close()
print(("Submitted" if a.submit else "Dry run: wrote") + f" {len(jobs)} job files in {cdir} (list: jobs_index.txt)")
