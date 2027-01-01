# a5_provenance_check.py — reviewer A5: recompute sha256 of every file listed in
# docs/result/provenance.json and compare (read-only). Also git tracking status of each file.
import json, hashlib, os, subprocess, sys
root = "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
prov = json.load(open(os.path.join(root, "docs/result/provenance.json")))
tracked = set(subprocess.run(["git", "-C", root, "ls-files"], capture_output=True, text=True).stdout.split("\n"))
n_ok = n_bad = n_missing = 0
for path, h in prov.items():
    p = os.path.join(root, path)
    if not os.path.exists(p):
        print(f"MISSING  {path}"); n_missing += 1; continue
    d = hashlib.sha256(open(p, "rb").read()).hexdigest()
    status = "OK" if d == h else "MISMATCH"
    if d == h: n_ok += 1
    else: n_bad += 1
    print(f"{status:8} {'tracked' if path in tracked else 'UNTRACKED'} {path}")
print(f"\n{len(prov)} entries: {n_ok} match, {n_bad} mismatch, {n_missing} missing")
