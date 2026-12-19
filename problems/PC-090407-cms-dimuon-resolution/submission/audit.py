"""Recompute the empirical certificate. python -I audit.py TASK_ROOT SKIM ENTRY_DIR OUTPUT_JSON
Run train.py --controls first. The .npz must be the complete official skim.
"""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","RAYON_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
import json
import sys
import hashlib
from pathlib import Path
import numpy as np

task, skim, entry, out = map(Path, sys.argv[1:5])
sys.path.insert(0, str(task.resolve()))
import check as C
import dimuon as D
import split_check as SC

def require(cond, message):
    if not cond:
        raise ValueError(message)

def pack(f):
    return {"ok": bool(f.valid), "dev": float(f.chi2),
            "p": [float(x) for x in f.values.values()],
            "n": [int(x) for x in f.counts]}

def filehash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

split = D.load_json(task/"split.json")
d = D.load_skim(skim)
digest = D.skim_digest(d)
require(digest == C.SKIM_DIGEST and not SC.check(split,d), "data integrity")
report = {"skim": digest, "split": split, "sha": {s:filehash(task/s) for s in
          ["check.py","dimuon.py","split.json","reference/pilot_table.json",
           "reference/geofit_2016_rochester.json","reference/rochester_2016bUL.json"]},
          "model":filehash(entry/"corrections.json")}
models = {"final":D.load_json(entry/"corrections.json"),
          "gain0":D.load_json(entry/"control0.json"), "gain1":D.load_json(entry/"control1.json"),
          "pilot":D.load_json(C.SCORING_LINE_DOC), "geo":D.load_json(C.PUBLIC_BEST_DOC),
          "roch":D.load_json(C.SET_DOC), "raw":None}
for part in ("validation","test"):
    dt = D.subset(d, np.isin(d["run"],split[part]["runs"]))
    ref = D.corrected_mass(dt, models["roch"])[0]
    z = (ref>70)&(ref<110)
    prompt = np.maximum(np.abs(dt["mu1_dxybs"]), np.abs(dt["mu2_dxybs"]))<.01
    j = (ref>2.8)&(ref<3.4)&prompt
    u = (ref>8.7)&(ref<10.3)&prompt
    cats = [z & mask for mask in C.categories(dt)]
    size = [int(c.sum()) for c in cats]
    key = dt["run"].astype(np.int64)*100000+dt["lumi"].astype(np.int64)
    uniq, inv = np.unique(key, return_inverse=True)
    weights = np.array(size)/sum(size)
    record = {"sizes":size, "onia":[int(j.sum()),int(u.sum())], "units":len(uniq)}
    report[part] = record
    hist = {}
    s = {}
    for name, model in models.items():
        if model is not None:
            D.validate_table_doc(model)
        m, p1, p2 = D.corrected_mass(dt, model)
        require(np.all(np.isfinite(m)), "nonfinite mass")
        S, sig, ff = C.score_of(m,cats,weights)
        s[name] = S
        print(part,name,S,sig,flush=True)
        item = {"cats":[pack(f) for f in ff],
                "window":int((z & (m>75) & (m<105)).sum())}
        record[name] = item
        if name in ("final","gain0","gain1"):
            a, b = [D.correction_size(model,dt,i) for i in (1,2)]
            err = np.r_[a[1],b[1]]
            item["size"] = [float(np.quantile(np.r_[a[0],b[0]],.99)),
                            float(np.quantile(err,.9)),float(np.quantile(err,.99))]
            item["onia"] = [pack(D.fit_onia(m[j],2.9,3.3,3.097,.035)),
                            pack(D.fit_onia(m[u],9,9.9,9.46,.085))]
            item["diff"] = []
            for sign in (1,-1):
                eta = np.where(dt["mu1_charge"]==sign,dt["mu1_eta"],dt["mu2_eta"])
                for lo, hi in zip(C.ETA_DIFF_EDGES,C.ETA_DIFF_EDGES[1:]):
                    item["diff"].append(pack(D.fit_z(m[z&(eta>=lo)&(eta<hi)])))
        if part=="test" and name in ("final","pilot","gain0","gain1"):
            hist[name] = [D.z_hist_by_unit(m[c],inv[c],len(uniq)) for c in cats]
        if name=="final":
            # Within-bin differential response of table 4 to a common scale
            # variation at its input, at fixed raw errors, directions and charges.
            last = model["tables"][-1]
            slopes = []
            for i,p in ((1,p1),(2,p2)):
                f = D.muon_features(dt,i)
                before = D.apply_tables({"tables":model["tables"][:3]}, f)
                f["pt"] = before
                ix = np.zeros(len(m),dtype=int)
                for var in last["features"]:
                    edges = var["edges"]
                    ix = ix*(len(edges)-1)+np.searchsorted(edges[1:-1],f[var["name"]],side="right")
                slopes.append(np.array(last["a"])[ix]*p/before)
            mean_slope = (slopes[0]+slopes[1])/2
            item["response"] = [float(np.mean(mean_slope[c & (abs(ref-91.08)<3)])) for c in cats]
    if part == "test":
        rng = np.random.default_rng(C.BOOT_SEED)
        failed = {k:0 for k in hist}
        series = {k:[] for k in hist}
        for trial in range(100):
            w = rng.poisson(1.,len(uniq)).astype(float)
            for name, matrices in hist.items():
                fits = [D.fit_z(None, counts=w@h) for h in matrices]
                failed[name] += sum(not f.valid for f in fits)
                series[name].append([float(f.values["sigma"]) for f in fits])
            if trial%10 == 9:
                print("resamples",trial+1,flush=True)
        report["bootstrap"] = series
        report["invalid_boot_fits"] = failed
        for name, samples in series.items():
            diff = (np.array(series["pilot"])-samples)@weights
            print(name,"err",np.std(np.array(samples)@weights,ddof=1),
                  "delta",s["pilot"]-s[name],"paired_err", np.std(diff,ddof=1),
                  "invalid bootstrap fits",failed[name],flush=True)
out.write_text(json.dumps(report,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")

