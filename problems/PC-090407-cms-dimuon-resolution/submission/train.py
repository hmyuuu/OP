"""PC-90407. Usage: python -I train.py TASK_ROOT SKIM_NPZ OUTPUT_DIRECTORY"""
import os
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","RAYON_NUM_THREADS",
            "MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import sys
import json
import resource
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.ndimage import gaussian_filter1d

ETA = [0, .5, .8, 1, 1.2, 1.4, 1.6, 1.8, 2, 2.1, 2.2, 2.3, 2.4]
PT = [0, 24, 30, 36, 44, 55, 75, 110, 170, 10000]
ERR = [0, .00135, .00155, .0018, .0021, .0026, .0035, .005, .010, 1]
BASE = [.04, .05, .065, .075, .08, .07, .06, .075, .09, .115, .14, .175]
GLOBAL = .0002
FIELDS = "pt eta phi charge nTrackerLayers nStations dxy dxyErr dxybs dz dzErr tunepRelPt ptErr".split()


def take_training(path, runs):
    with np.load(path, allow_pickle=False) as data:
        use = np.isin(data["run"], runs)
        if set(data["run"][use].tolist()) != set(runs):
            raise ValueError("missing training run")
        return {key: data[key][use] for i in (1, 2) for field in FIELDS
                for key in [f"mu{i}_{field}"]}


def both(d):
    a, b = (D.muon_features(d, i) for i in (1, 2))
    return {k: np.concatenate((a[k], b[k])) for k in a}


def signed(edges):
    return [-x for x in edges[:0:-1]] + edges


def index(edges, x):
    return np.searchsorted(edges[1:-1], x, side="right")


def axis(name, edges):
    return {"name": name, "edges": list(edges)}


def design(e, t, amp, widths):
    # Independent Gaussian penalties on eta, auxiliary and interaction effects.
    terms = [(e, 12), (t, 9), (10*e + t, 119)]
    rows = np.arange(len(e))
    return sparse.hstack([
        sparse.csr_matrix((amp*width, (rows, i)), shape=(len(e), n))
        for (i, n), width in zip(terms, widths)
    ], format="csr")


def geometry(d, roch):
    mass, p1, p2 = D.corrected_mass(d, roch)
    keep = (mass > 76) & (mass < 106)
    mass = mass[keep]
    n = len(mass)
    f = both(D.subset(d, keep))
    pt = np.r_[p1[keep], p2[keep]]
    eta = np.abs(f["eta"])
    e = index(ETA, eta)
    ip = index(PT, pt)
    ie = index(ERR, f["dxyErr"])
    bs = f["dxybs"]
    pv = f["dxy"]
    bs = bs * (np.abs(bs) < .016) * (ip < 8)
    pv = pv * (np.abs(pv) < .01)
    wb, wv = (.10, .022, .018), (.032, .022, .012)
    X = sparse.hstack([design(e, ip, bs, wb), design(e, ie, pv, wv)], format="csr")
    k = f["charge"]/pt
    start = k + bs*np.asarray(BASE)[e]
    high = np.maximum(eta[:n], eta[n:])
    width = np.select([high < .9, high < 1.6], [2., 2.4], default=2.9)
    beta = np.zeros(X.shape[1])
    # Robust, regularized Gauss-Newton steps with massless log-mass derivatives.
    for _ in range(7):
        kc = start + X @ beta
        if np.any(kc*k <= 0):
            raise ValueError("curvature sign")
        r = kc/k
        y = 91.08*np.log(mass/90.95) - 45.54*np.log(r[:n]*r[n:])
        w = np.exp(-.5*(y/width)**2)
        J = X.multiply((45.54/kc)[:, None]).tocsr()
        A = J[:n] + J[n:]
        H = (A.T @ A.multiply(w[:, None])).toarray()
        H.flat[::len(beta)+1] += 7
        beta += 1.35*np.linalg.solve(H, A.T @ (w*y) - 7*beta)
    out = list(roch["tables"])
    for field, aux, edges, cut, widths, coeff in [
        ("dxybs", "pt", PT, .016, wb, beta[:140]),
        ("dxy", "dxyErr", ERR, .01, wv, beta[140:])
    ]:
        ge, gt, on = [v.ravel() for v in np.meshgrid(
            np.r_[11:-1:-1, 0:12], np.arange(9), np.arange(3), indexing="ij")]
        values = design(ge, gt, np.ones(len(ge)), widths) @ coeff
        if field == "dxybs":
            values = (values + np.array(BASE)[ge]) * (gt < 8)
        values = np.where(on == 1, values, 0.).round(12)
        out.append({"features": [axis("eta", signed(ETA)), axis(aux, edges),
                                 axis(field, [-1., -cut, cut, 1.])],
                    "a": [1.]*len(ge), "b": [0.]*len(ge),
                    "linear": {field: values.tolist()}})
    return {"format": D.TABLE_FORMAT, "tables": out}


def slope_limit(z, knots):
    # Project each adjacent intercept onto its allowed interval, in sequence.
    z = z.copy()
    for _ in range(120):
        for i, r in enumerate(knots[:-1]/knots[1:]):
            left = z[..., i]
            right = z[..., i+1]
            a = (left-r*right)/(1-r)
            shift = (a-np.clip(a, -.099, .099)) * ((1-r)/(1+r))
            left -= shift
            right += shift
        z[..., 0] = z[..., -1] = 0.
    return z


def spectrum(track, inputs, gain):
    p = D.apply_tables(track, inputs)
    edges = np.arange(0, 151, .5)
    mid = (edges[1:]+edges[:-1])/2
    count = np.histogram(p, edges)[0].astype(float)
    smooth = gaussian_filter1d(count, 3.3)
    grad = gaussian_filter1d(count, 3.3, order=1) / .5
    score = 1 + mid*grad/np.maximum(smooth, 1.)
    knots = np.r_[25., 29., 32., 35., np.arange(37., 57., 1.), 59., 62., 66., 71., 77., 85., 95., 110.]
    taper = np.interp(knots, [25.,33.,75.,110.], [0.,1.,1.,0.])
    eta_edges = [0., .9, 1.6, 2.1, 2.4]
    errs = [0.] + [i/1000 for i in range(7, 41, 2)] + [1.]
    scale = (np.asarray(errs[1:]) + errs[:-1]) / 2
    scale[0], scale[-1] = .006, .041
    raw = -gain*np.minimum(scale, .030)[:, None]**2 * (taper*np.interp(knots, mid, score))
    base = slope_limit(raw, knots)
    ie = index(eta_edges, np.abs(inputs["eta"]))
    ir = index(errs, inputs["relPtErr"])
    i = np.clip(np.searchsorted(knots, p, side="right")-1, 0, len(knots)-2)
    frac = np.clip((p-knots[i])/(knots[i+1]-knots[i]), 0, 1)
    change = base[ir, i]*(1-frac) + base[ir, i+1]*frac
    means = np.bincount(ie, change)/np.bincount(ie, np.interp(p, knots, taper))
    z = slope_limit(base[None,:,:] - means[:,None,None]*taper, knots)
    # Interpolate the *relative* curvature response, giving affine signed curvature.
    x = np.r_[0., knots, 10000.]
    ratio = 1 + GLOBAL + np.pad(z, ((0,0), (0,0), (1,1)))
    b = np.diff(ratio)/np.diff(x)
    a = ratio[:,:,:-1] - x[:-1]*b

    def expand(array, signs):
        sym = np.concatenate([array[::-1], array])
        return np.stack([q*sym for q in signs]).round(14).ravel().tolist()

    last = {"features": [axis("charge", [-2.,0.,2.]), axis("eta", signed(eta_edges)),
                         axis("relPtErr", errs), axis("pt", x.tolist())],
            "a": expand(a, (1, 1)), "b": expand(b, (-1, 1))}
    return {"format": D.TABLE_FORMAT, "tables": track["tables"]+[last]}


def save(path, obj):
    path.write_text(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n")


def main(task, skim, dest, controls=False):
    global D
    sys.path.insert(0, str(task.resolve()))
    import dimuon as D
    start = time.perf_counter()
    split = D.load_json(task/"split.json")
    runs = split["train"]["runs"]
    sel = split["validation"]["runs"]
    if len(set(runs)) != 35 or len(set(sel)) != 11 or max(runs) >= min(sel) or max(sel) != 280018:
        raise ValueError("expected the pinned chronological split")
    d = take_training(skim, runs)
    if len(d["mu1_pt"]) != 906116:
        raise ValueError("unexpected training size")
    track = geometry(d, D.load_json(task/"reference"/"rochester_2016bUL.json"))
    features = both(d)
    model = spectrum(track, features, 3.)
    D.validate_table_doc(model)
    dest.mkdir(parents=True, exist_ok=True)
    save(dest/"corrections.json", model)
    save(dest/"training_manifest.json", {"train_runs": runs, "selection_runs": sel})
    print("training seconds", round(time.perf_counter()-start, 2),
          "maxrss (platform units)", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if controls:
        for gain in (0, 1):
            save(dest/f"control{gain}.json", spectrum(track, features, gain))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:4]), controls="--controls" in sys.argv[4:])

