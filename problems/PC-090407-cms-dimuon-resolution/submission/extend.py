"""Extended paired bootstrap, reuses the first 100 from audit.py.
python -I extend.py TASK_ROOT SKIM ENTRY_DIR EVIDENCE_JSON EXTENDED_JSON
"""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","RAYON_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
from pathlib import Path
import sys
import json
import numpy as np
task, skim, entry, saved, output = map(Path,sys.argv[1:])
sys.path.insert(0,str(task.resolve()))
import check as C
import dimuon as D

d = D.load_skim(skim)
if D.skim_digest(d)!=C.SKIM_DIGEST:
    raise ValueError("skim")
ev = D.load_json(saved)
dt = D.subset(d,np.isin(d["run"],ev["split"]["test"]["runs"]))
m = D.corrected_mass(dt,D.load_json(C.SET_DOC))[0]
cats = [c & (m>70) & (m<110) for c in C.categories(dt)]
key = dt["run"].astype(np.int64)*100000+dt["lumi"].astype(np.int64)
uniq, inv = np.unique(key, return_inverse=True)
weights = np.array([c.sum() for c in cats])/sum(c.sum() for c in cats)
hist = {}
for name,path in (("final",entry/"corrections.json"),("gain0",entry/"control0.json"),("pilot",C.SCORING_LINE_DOC)):
    m = D.corrected_mass(dt,D.load_json(path))[0]
    hist[name] = [D.z_hist_by_unit(m[c],inv[c],len(uniq)) for c in cats]
rng = np.random.default_rng(C.BOOT_SEED)
samples = {name:[] for name in hist}
invalid = {name:0 for name in hist}
for i in range(500):
    w = rng.poisson(1.,len(uniq)).astype(float)
    if i < 100:
        continue
    for name, hh in hist.items():
        fits = [D.fit_z(None, counts=w@h) for h in hh]
        invalid[name] += sum(not f.valid for f in fits)
        samples[name].append([float(f.values["sigma"]) for f in fits])
    if i%100==99:
        print("resamples",i+1,flush=True)
output.write_text(json.dumps({"extra":samples, "invalid":invalid},sort_keys=True,separators=(",",":"))+"\n")
values = {k:np.array(ev["bootstrap"][k]+v)@weights for k,v in samples.items()}
for k,v in values.items():
    print(k, np.std(v,ddof=1), np.std(values["pilot"]-v,ddof=1), invalid[k])

