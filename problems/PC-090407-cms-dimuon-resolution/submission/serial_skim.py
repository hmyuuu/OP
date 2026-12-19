"""Single-process adapter for the reference selection on complete pinned files.
python -I serial_skim.py TASK_ROOT DATA_DIR OUTPUT_NPZ
"""
import os
import sys
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","RAYON_NUM_THREADS",
            "MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
from pathlib import Path
import hashlib
import zlib
import numpy as np
import uproot

task, data, dest = map(Path, sys.argv[1:])
sys.path.insert(0, str(task.resolve()))
import dimuon as D
import skim
import split_check

manifest = D.load_json(task/"data_manifest.json")
def checked(rec):
    p = data/rec["name"]
    sha, adler = hashlib.sha256(), 1
    with p.open("rb") as stream:
        while chunk := stream.read(1<<20):
            sha.update(chunk)
            adler = zlib.adler32(chunk, adler)
    if sha.hexdigest()!=rec["sha256"] or adler!=int(rec["adler32"],16):
        raise ValueError("wrong input digest: "+rec["name"])
    return p

open_root = uproot.open
def serial_open(path):
    return open_root(path, handler=uproot.source.file.MemmapSource,
                     num_workers=1, use_threads=False)
skim.uproot.open = serial_open
gold = checked(manifest["validated_runs"])
parts = [skim.process((checked(f), gold)) for f in manifest["files"]]
d = {k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
del parts
order = np.lexsort((d["event"],d["lumi"],d["run"]))
d = {k:v[order] for k,v in d.items()}
digest = D.skim_digest(d)
if digest!=manifest["skim"]["content_digest_sha256"] or split_check.check(D.load_json(task/"split.json"),d):
    raise ValueError("wrong skim digest or split")
np.savez(dest,**d)
print(len(d["run"]),digest)
