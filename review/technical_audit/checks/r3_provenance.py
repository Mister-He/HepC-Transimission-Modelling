"""r3_provenance.py -- round-3 reviewer 2. Do the code hashes recorded by the 31 Dec refits (mcmc_run_config.json
code_md5) match the files committed at fc9e8cf? Also reports git_sha and git_dirty_files as recorded.
Run: python3 -I review/technical_audit/checks/r3_provenance.py"""
import json, glob, hashlib, os, subprocess
ROOT = "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
def md5_at(rev, rel):
    try: return hashlib.md5(subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{rel}"], capture_output=True, check=True).stdout).hexdigest()
    except subprocess.CalledProcessError: return None
for f in sorted(glob.glob(f"{ROOT}/output/calibration/sens_*/mcmc/mcmc_run_config.json")):
    c = json.load(open(f)); v = f.split("/")[-3]
    cm = c.get("code_md5")
    if not cm: print(f"{v:22s} no code_md5 (git_sha {c.get('git_sha','')[:7]}, sim {c.get('sim_cpp_md5','')[:8]})"); continue
    mism = []
    for p, h in cm.items():
        rel = p.split("/frozen_20261231_audit/")[-1].split("/frozen_20261231_second/")[-1].replace(ROOT + "/", "")
        cur = md5_at("fc9e8cf", rel)
        if cur != h: mism.append((rel, h[:8], (cur or "absent")[:8]))
    print(f"{v:22s} files {len(cm):2d} mismatches vs fc9e8cf {len(mism)} {mism[:4]} git_sha {c.get('git_sha','')[:7]} dirty {c.get('git_dirty_files')}")
