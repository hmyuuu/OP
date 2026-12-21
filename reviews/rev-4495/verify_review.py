#!/usr/bin/env python3
"""Read-only independent PC-6130 audit. No network, imports of submitted code or pickle.
Without arguments run deterministic algebra and mutation tests (Python 3.10+).
--pinned-dir DIR expects the extracted repository at PIN, NumPy 1.26.4, SciPy
1.17.1 and pyproj 3.8.0. Single process. Processes one rupture grid at a time.
Exit 1 means a documented scientific check failed. Unexpected mismatches raise.
"""
import argparse
from base64 import b64encode
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import re
import sys

PIN = "072e1839bb9df56c3c6ddcbf8eff7df677a4125d"
TAGS = "primary cell10 rmax50 day1 wellrec mu0 mu08 decomp mech mech2 oop1 oop100".split()

def require(ok, why):
    if not ok:
        raise ValueError(why)

def close(x, y, tol=5e-11):
    return math.isclose(x, y, rel_tol=0, abs_tol=tol)

def read(path):
    return json.loads(path.read_text(encoding="utf-8"))

def records(path):
    with path.open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)

def distance(a, b):
    va, vb = math.radians(float(a['lat'])), math.radians(float(b['lat']))
    dl = math.radians(float(a['lon']) - float(b['lon']))
    h = math.sin((va-vb)/2)**2 + math.cos(va)*math.cos(vb)*math.sin(dl/2)**2
    return 12742*math.asin(math.sqrt(min(1, h)))

def components(rows, extra=()):
    parent = list(range(len(rows)))
    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i
    def join(i, j):
        i, j = root(i), root(j)
        parent[max(i,j)] = min(i,j)
    times = [datetime.fromisoformat(r["time"]) for r in rows]
    for i, j in combinations(range(len(rows)), 2):
        if abs((times[i]-times[j]).total_seconds()) < 730.5*86400 and distance(rows[i], rows[j]) < 200:
            join(i, j)
    for i, j in extra:
        join(i, j)
    labels = {}
    return [labels.setdefault(root(i), len(labels)) for i in range(len(rows))]

def assign(rows):
    group = components(rows)
    require(group == [int(r['cv_group']) for r in rows], "CV group membership")
    g = max(group)+1
    # Explicit PCG64 and shuffle of group labels in first-appearance order.
    labels = np.arange(g) % 10
    np.random.Generator(np.random.PCG64(0)).shuffle(labels)
    return labels[group]

def parse_fsp(path, project):
    # Coordinates use positive down. Each segment is handled separately.
    header, *parts = re.split(r'(?=^% +SEGMENT #)', path.read_text(errors='replace'), flags=re.M)
    def val(section, key):
        return float(re.search(r'\b'+key+r'\s*=\s*([-+.0-9]+)',section)[1])
    require(len(parts or [header]) == val(header, 'Nsg'), "segment count")
    sections = []
    for section in parts or [header]:
        a = np.array([[float(v) for v in line.split()[:7]] for line in section.splitlines()
                      if line.strip() and not line.startswith('%')])
        p = math.radians(val(section,'STRIKE' if parts else 'STRK'))
        q = math.radians(val(section,'DIP'))
        L, W = [val(section+'\n'+header, k) for k in ('Dx','Dz')]
        require(round(val(section,'LEN')/L)*round(val(section,'WID')/W) == len(a), 'patch count')
        strike = np.array([math.sin(p), math.cos(p), 0.])
        dip = np.array([math.cos(p)*math.cos(q), -math.sin(p)*math.cos(q), math.sin(q)])
        basis = np.array([strike, dip, np.cross(strike,dip)])
        x,y = project(a[:,1],a[:,0])
        center = np.stack([x/1000,y/1000,a[:,4]],axis=1)
        sections.append((center,basis,np.array([L/2,W/2,0.]),L*W*a[:,5]))
    return sections, [val(header,k) for k in ('Mw','STRK','DIP','RAKE')]

def grid(sections, width, with_kernel=False):
    """Distance to a box of zero thickness in its local orthogonal frame.
    KD-tree upper/lower bounds skip cells definitely inside/outside the radius.
    With kernel requested evaluate all terms on retained cells in small chunks.
    """
    from scipy.spatial import cKDTree
    from scipy.spatial.distance import cdist
    centers = np.vstack([s[0] for s in sections])
    ext = np.vstack([np.tile(half @ abs(basis), (len(c),1))
                     for c,basis,half,_ in sections])
    start = (centers-ext).min(axis=0)-100
    stop = (centers+ext).max(axis=0)+100
    start[2],stop[2] = 0,50
    axes = [np.arange(a+width/2,b,width) for a,b in zip(start,stop)]
    shape = tuple(map(len,axes))
    points = np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
    def exact(x, use_slip=False):
        out = np.full(len(x), np.inf)
        pot = np.zeros(len(x))
        for c,b,h,weight in sections:
            u = x @ b.T
            v = c @ b.T
            # separation of each component after clipping to the local box
            for i in range(0,len(x),768):
                block = slice(i,i+768)
                if use_slip:
                    q = cdist(x[block],c,'sqeuclidean')+25
                    pot[block] += (1/(q*np.sqrt(q))) @ weight
                z2 = cdist(u[block,2:],v[:,2:],'sqeuclidean')
                for j in (0,1):
                    rem = np.maximum(0, abs(u[block,j,None]-v[None,:,j])-h[j])
                    z2 += rem*rem
                out[block] = np.minimum(out[block],z2.min(axis=1))
        return np.sqrt(out),pot
    upper = cKDTree(centers).query(points)[0]
    bound = max(np.linalg.norm(s[2]) for s in sections)
    uncertain = (upper>100) & (upper<=100+bound+1e-8)
    upper[uncertain] = exact(points[uncertain])[0]
    ids = np.flatnonzero(upper<=100)
    index = np.full(len(points),-1,dtype=int)
    index[ids] = np.arange(len(ids))
    xyz = points[ids]
    if with_kernel:
        r,K = exact(xyz,True)
        require(r.max() <= 100+1e-8, "grid keep test")
    else:
        r=K=None
    return start,index.reshape(shape),xyz,r,K

def catalog(path):
    return [(r['id'],float(r['longitude']),float(r['latitude']),float(r['depth']),float(r['mag']),
             datetime.fromisoformat(r['time'].rstrip('Z'))) for r in records(path)
            if r['type']=='earthquake' and r['depth'] and r['mag']]

def locate(events, project, origin, index, width):
    if not events:
        return np.zeros(0,dtype=int)
    x,y = project([e[1] for e in events],[e[2] for e in events])
    xyz = np.stack([np.asarray(x)/1000,np.asarray(y)/1000,[max(0,e[3]) for e in events]],axis=1)
    ijk = np.floor((xyz-origin)/width).astype(int)
    ok = ((ijk >= 0) & (ijk < index.shape)).all(axis=1)
    ret = np.full(len(events),-1,dtype=int)
    ret[ok] = index[tuple(ijk[ok].T)]
    return ret

def cutoff(mags):
    if len(mags)<5:
        return math.nan
    hist = Counter(math.floor(m*10+1e-6) for m in mags)
    return max(2.5,(min(k for k,n in hist.items() if n==max(hist.values()))+2)/10)

def accepted(meta, after, where):
    mags = [a[4] for a,i in zip(after,where) if i>=0]
    mc = cutoff(mags)
    chosen = [(e,i) for e,i in zip(after,where) if i>=0 and e[4]>=mc-1e-9]
    t = datetime.fromisoformat(meta["time"])
    return mc,chosen,len(mags),sum((a[5]-t).total_seconds()>=86400 for a,i in chosen)

def flag_overlap(rows, ids, folds, verbose=False):
    uses = defaultdict(list)
    for i,r in enumerate(rows):
        for k in ids[r["id"]]:
            uses[k].append(i)
    bad = {k:v for k,v in uses.items() if len({folds[i] for i in v})>1}
    if verbose:
        edges = Counter(pair for v in uses.values() for pair in combinations(v,2))
        groups = components(rows, edges)
        print("Assignments",sum(map(len,uses.values())),"distinct",len(uses),
              "multiplicities",dict(sorted(Counter(map(len,uses.values())).items())),
              "shared across folds",len(bad),"groups after shared-ID merge",1+max(groups))
        for (i,j),n in sorted(edges.items()):
            if folds[i]!=folds[j]:
                key = min(k for k,v in bad.items() if i in v and j in v)
                print(f"  {rows[i]['id']} (group {rows[i]['cv_group']}, fold {folds[i]}) / "
                      f"{rows[j]['id']} (group {rows[j]['cv_group']}, fold {folds[j]}) "
                      f"{distance(rows[i],rows[j]):.3f} km, {n} shared, example {key}")
        return groups,bad
    require(not bad, "shared test/train aftershock IDs")

def derive(root, tables, fit_baselines=False):
    import pyproj
    folder = root/'data'
    raw = folder/'comcat_ffm_events'
    events = read(raw/'events.geojson')['features']
    selected = read(raw/'selected_meta.json')
    require(len(events)==273 and all(e['properties']['mag']>=6 for e in events), 'mainshocks')
    urls = {}
    for e in events:
        if e['geometry']['coordinates'][2]>50:
            continue
        k=e['id']
        pp=read(raw/'details'/(k+'.json'))['properties']['products']['finite-fault']
        products=max(pp,key=lambda a:a.get('preferredWeight',0))['contents']
        fsps = sorted(n for n in products if n.endswith('.fsp'))
        if fsps:
            urls[k]=products['complete_inversion.fsp' if 'complete_inversion.fsp' in products else fsps[0]]
    require(len(urls)==223 and list(urls)==[e['id'] for e in selected], "product selection")
    inputs = {e['id']:e for e in events}
    logs={}
    for w in (5,10):
        lines = (root/'results'/f'build_{w}km_log.txt').read_text().splitlines()
        logs[w] = {l.split()[1]:l.split() for l in lines}
    ids = {}
    data = {}
    neg,neg_bg,at50,clipped,missing,early = Counter(),Counter(),0,0,0,0
    active = {t:{r['id']:r for r in tables[t]} for t in ('primary','cell10','rmax50','day1','wellrec')}
    npre=Counter()
    for meta in selected:
        k=meta['id']
        lon,lat,dep=inputs[k]['geometry']['coordinates']
        require([lon,lat,dep]==[meta['lon'],meta['lat'],meta['depth']],k+' coordinates')
        epoch=inputs[k]['properties']['time']/1000
        require(datetime.fromtimestamp(int(epoch),timezone.utc).replace(tzinfo=None)==datetime.fromisoformat(meta['time'])
                and inputs[k]['properties']['mag']==meta['mag'],k+' mainshock metadata')
        path=folder/'usgs_ffm_fsp'/(k+'.fsp')
        require(urls[k]['url']==meta['ffm_url'] and
                b64encode(sha256(path.read_bytes()).digest()).decode()==urls[k]['sha256'], k+' product')
        project=pyproj.Proj(proj='aeqd',lat_0=lat,lon_0=lon,ellps='WGS84')
        segments,mechanism=parse_fsp(path,project)
        after,bg = [catalog(folder/'comcat_catalog'/f'{k}_{q}.csv') for q in ('after','bg')]
        start=datetime.fromisoformat(meta['time'])
        require(all(1<=(e[5]-start).total_seconds()<=365*86400 and e[4]>=2.5 for e in after),k+' follow-up')
        require(all(60<=(start-e[5]).total_seconds()<=7305*86400 and e[4]>=2.5
                    and e[5].year>=1973 for e in bg),k+' background period')
        excluded = k=='hv70116556' or any(e[4]>meta['mag']+1e-9 for e in after)
        for width,tag in ((10,'cell10'),(5,'primary')):
            orig,idx,xyz,r,K = grid(segments,width,width==5 and k in active[tag])
            ci=locate(after,project,orig,idx,width)
            mc,chosen,na,nday=accepted(meta,after,ci)
            log=logs[width][k]
            require(int(log[5])==len(xyz) and (close(float(log[7]),mc) or math.isnan(mc) and log[7]=='nan')
                    and int(log[9])==len(chosen),f"build {width} {k} {len(xyz)} {mc} {len(chosen)} {log}")
            npre[width]+=len(chosen)>=10
            require((k in active[tag])==(len(chosen)>=10 and not excluded),k+' inclusion')
            if k not in active[tag]:
                continue
            row=active[tag][k]
            bgok=[a for a in bg if a[4]>=mc-1e-9 and a[3]<=50]
            want=[len(xyz),len(chosen),nday,na,len(bgok),mc,*mechanism]
            keys='ncell n_after n_after_d1 n_after_allmag n_bg Mc mw_ffm strike dip rake'.split()
            require(all(close(float(row[p]),v) for p,v in zip(keys,want)),k+" metadata")
            if width==10:
                continue
            if k=='us20002926':
                recut=cutoff([e[4] for e,i in zip(after,ci) if i>=0 and e[0]!='us20002bf6'])
                alt_bg=sum(e[3]<=50 and e[4]>=recut-1e-9 for e in bg)
                print("Mc counterfactual",k,"omit us20002bf6",mc,"->",recut,"BG",len(bgok),"->",alt_bg)
                require((mc,recut,len(bgok),alt_bg)==(4.2,4.5,64,37),"Mc feedback example")
            ids[k]=[a[0] for a,i in chosen]
            require(len(set(ids[k]))==len(ids[k]),k+" same-catalog duplicates")
            neg[k]=sum(a[3]<0 for a,i in chosen)
            neg_bg[k]=sum(a[3]<0 for a in bgok)
            at50+=sum(a[3]==50 and a[4]>=mc-1e-9 for a in after)
            clipped+=sum(int(np.sum(c[:,2]-h[1]*b[1,2]<.001)) for c,b,h,_ in segments)
            missing+=not bgok
            tt=datetime.fromisoformat(meta['time'])
            early+=sum((a[5]-tt).total_seconds()<=1 for a,i in chosen)
            y=np.bincount([i for a,i in chosen],minlength=len(xyz))
            layer=(xyz[:,2]/width).astype(np.int8)
            r=r.astype(np.float32)
            for option,n in [('day1',nday),('wellrec',len(chosen) if mc<=3.5 else 0),
                             ('rmax50',int(y[r<=50].sum()))]:
                require((k in active[option])==(n>=10),k+" "+option)
                if n>=10:
                    require(float(active[option][k]['N_used'])==n and
                            float(active[option][k]['ncell_used'])==((r<=50).sum() if option=='rmax50' else len(y)),k+' sensitivity')
            data[k]=(y.astype(np.int32),layer,r,K.astype(np.float32))
            if fit_baselines:
                data[k]+= (smooth_bg(xyz,project,bgok),)
    print("FSP hashes match all 223 preferred products. Checked 5 and 10 km grids and Mc cuts.",
          "N>=10",dict(npre),"before exclusions.")
    print("Selected depths <0 km",sum(neg.values()),"in",sum(n>0 for n in neg.values()),"sequences.",
          "Negative-depth BG rows",sum(neg_bg.values()),"box rows at 50 km above Mc",at50)
    print("Patch tops clipped",clipped,"sequences without background",missing,"selected <=1 s after truncated epoch",early)
    return ids,data

def smooth_bg(xyz,project,selected):
    from scipy.spatial.distance import cdist
    if not selected:
        return np.zeros(len(xyz))
    x,y=project([a[1] for a in selected],[a[2] for a in selected])
    src=np.column_stack((x,y))/1000
    horizontal,back=np.unique(xyz[:,:2],axis=0,return_inverse=True)
    smooth=np.zeros(len(horizontal))
    for i in range(0,len(src),256):
        q=cdist(horizontal,src[i:i+256],'sqeuclidean')
        smooth+=np.exp(-q/200).sum(axis=1)/(200*math.pi)
    norm=smooth[back.ravel()].astype(np.float32).astype(float)
    return np.log10(.01+norm/norm.mean())

def auc(y,scores):
    # Wilcoxon U, counting ties at half weight
    from scipy.stats import rankdata
    good=y>0
    a=int(good.sum())
    b=len(y)-a
    return (rankdata(scores)[good].sum()-a*(a+1)/2)/(a*b)

def features(rows, data, primary):
    ys,layers,rr,kk,bg=zip(*(data[r['id']] for r in rows))
    raw={'r':[np.log10(r+1) for r in rr],'K':[np.log10(k+1e-9) for k in kk],'bg':bg}
    counts=np.zeros(5,int)
    slices=defaultdict(list)
    for i,y in enumerate(ys):
        band=np.searchsorted([5,15,30,60],rr[i],side='right')
        counts+=np.bincount(band,weights=y,minlength=5).astype(int)
        for b in range(5):
            z=band==b
            if min((y[z]>0).sum(),(y[z]==0).sum())>=3:
                for v,sign in [('r',-1),('K',1)]:
                    slices[v,b].append(auc(y[z],sign*raw[v][i][z]))
    for v,sign in [('r',-1),('K',1)]:
        pooled=auc(np.concatenate(ys),sign*np.concatenate(raw[v]))
        print("Raw pooled AUC",v,round(pooled,9))
        require(close(pooled,primary['AUC_pooled_all_cells']['raw_'+v],1e-7),"pooled "+v)
        for b,item in enumerate(primary['within_bin_raw_AUC_seq_mean'][v]):
            require(len(slices[v,b])==item['n_seq'] and close(np.mean(slices[v,b]),item['est'],1e-7),v+' band AUC')
    require(counts.tolist()==[d['n_events'] for d in primary['within_bin_dIG_pooled_nats_per_eq']['B vs R']], "bin totals")
    print("Band counts",counts.tolist(),"and 10 distance/kernel AUC means checked")
    return raw,ys,layers,rr,slices

def baselines(rows, data, primary, folds):
    """Independent refit of D/R/B. Streaming sequence blocks keep RAM below 2 GB."""
    from scipy.interpolate import BSpline
    from scipy.optimize import minimize
    from scipy.special import logsumexp
    raw,ys,layers,rr,slices=features(rows,data,primary)
    spec={}
    for term,n in zip(('r','K','bg'),(7,5,5)):
        x=np.concatenate(raw[term])
        a,b=np.percentile(x,[.1,99.9])
        knots=np.percentile(x[(x>a)&(x<b)],np.linspace(0,100,n-2)[1:-1])
        spec[term]=a,b,BSpline([a]*4+list(knots)+[b]*4,np.eye(n),3)
    def matrix(i,model,sel):
        parts=[np.eye(10)[layers[i][sel]]]
        if model!='D':
            for key in (['r'] if model=='R' else ['r','K','bg']):
                a,b,fn=spec[key]
                parts.append(fn(np.clip(raw[key][i][sel].astype(float),a,b-(b-a)*1e-9)))
            parts.append(raw['r'][i][sel,None].astype(float)*(float(rows[i]['mw_ffm'])-7))
        return np.column_stack(parts)
    rng=np.random.Generator(np.random.PCG64(1))
    samples=[(rng.random(len(y))<.25)|(y>0) for y in ys]
    N=np.array([y.sum() for y in ys])
    for model in ['D','R','B']:
        X=[matrix(i,model,m) for i,m in enumerate(samples)]
        obs=[y[m] for y,m in zip(ys,samples)]
        coeff=np.stack([x.T @ y for x,y in zip(X,obs)])
        weights=[np.where(y==0,4.,1.) for y in obs]
        pred=np.zeros(len(rows))
        scores=np.zeros(len(rows))
        eta_out=[None]*len(rows)
        for j in range(10):
            ix=np.flatnonzero(folds!=j)
            c=coeff[ix].sum(axis=0)
            def target(beta):
                val=beta@(beta*.5-c)
                grad=beta-c
                for i in ix:
                    w=weights[i]*np.exp(X[i]@beta)
                    mass=w.sum()
                    val+=N[i]*math.log(mass)
                    grad+=X[i].T@(w*(N[i]/mass))
                return val,grad
            sol=minimize(target,np.zeros(len(c)),method='L-BFGS-B',jac=True,options={'maxiter':1000,'gtol':1e-6})
            require(sol.success, 'refit failed')
            for i in np.flatnonzero(folds==j):
                eta=matrix(i,model,slice(None))@sol.x
                scores[i]=auc(ys[i],eta)
                pred[i]=ys[i]@eta/N[i]-logsumexp(eta)+math.log(len(eta))
                eta_out[i]=eta.astype(np.float32)
        d=abs(pred-np.array([float(r['IG_'+model]) for r in rows]))
        da=abs(scores-np.array([float(r['AUC_'+model]) for r in rows]))
        print(f"Refit {model} mean IG {pred.mean():.9f}, max |IG-CSV| {d.max():.3g}, max |AUC-CSV| {da.max():.3g}")
        require(d.max()<1e-5 and da.max()<1e-5, "baseline refit drift")
        del X
        if model!='D':
            rates=np.concatenate([np.log(n)+e-logsumexp(e.astype(float)) for n,e in zip(N,eta_out)])
            require(close(auc(np.concatenate(ys),rates),primary['AUC_pooled_all_cells']['model_'+model],1e-5),'pooled '+model)
            bins=[]
            for y,r,e in zip(ys,rr,eta_out):
                loc=np.searchsorted([5,15,30,60],r,side='right')
                bins.append([y[loc==b]@e[loc==b].astype(float)-y[loc==b].sum()*logsumexp(e[loc==b].astype(float))
                             if y[loc==b].sum() else 0. for b in range(5)])
            if model=='R':
                reference=np.array(bins)
            else:
                ratios=primary['within_bin_dIG_pooled_nats_per_eq']['B vs R']
                for val,r in zip((np.array(bins)-reference).sum(axis=0),ratios):
                    require(close(val/r['n_events'],r['est'],.0001),'within-bin B vs R')
                from scipy.optimize import minimize_scalar
                def score(t):
                    return sum(n*logsumexp(t*e.astype(float))-t*(y @ e.astype(float)) for n,y,e in zip(N,ys,eta_out))
                slope=minimize_scalar(score,bounds=(.2,3.),method='bounded').x
                require(close(slope,primary['calibration']['B']['calibration_slope'],1e-4),'calibration')
                print("Refit B calibration slope",round(slope,8),"and five conditional B vs R gains checked")
    return slices

def holm(p):
    return [min(1,max((len(p)-i)*v for i,v in enumerate(sorted(p)) if v<=x)) for x in p]

def bh(p):
    return [min(1,min(len(p)*v/i for i,v in enumerate(sorted(p),1) if v>=x)) for x in p]

def check_summary(x,summary,rng,w=None,zero=0):
    # Multiplicities instead of a 2000 by n table of observations.
    n=len(x)
    ix=rng.integers(n,size=(2000,n))
    mult=np.bincount((ix+n*np.arange(2000)[:,None]).ravel(),minlength=n*2000).reshape(2000,n)
    if w is None:
        w=np.ones(n)
    z=mult@(x*w)/(mult @ w)
    lo,hi=np.percentile(z,[2.5,97.5])
    require(n==summary["n_seq"] and close(np.average(x,weights=w),summary['est']),"mean")
    require(all(close(a,b,1e-9) for a,b in zip([lo,hi],summary['ci95'])),"bootstrap interval")
    for k,num in [('gt',sum(z<=zero)),('lt',sum(z>=zero))]:
        require(close((1+num)/2001,summary['p_one_sided_'+k+'0']),"bootstrap tail "+k)

def group_mask(rows,name):
    if name.startswith('mech='):
        return np.array([r['mech']==name[5:] for r in rows])
    for pos,neg,col,limit in [('Mw>=7.5','Mw<7.5','mw_ffm',7.5),('N>=100','N<100','N_used',100),
                              ('hypo_depth>=20km','hypo_depth<20km','depth',20)]:
        if name in (pos,neg):
            return np.array([(float(r[col])>=limit)==(name==pos) for r in rows])
    require(name in ('well_recorded(Mc<=3.5)','global(Mc>3.5)'),"unknown subgroup")
    return np.array([(float(r['Mc'])<=3.5)==name.startswith('well_') for r in rows])

def summaries(root,tag,rows,s,slices=None):
    n=len(rows)
    col=lambda name: np.array([float(r[name]) for r in rows])
    N=col("N_used")
    cells=col("ncell_used")
    require(len(set(r['id'] for r in rows))==n==s['n_sequences'] and N.sum()==s['n_events']
            and cells.sum()==s['n_cells'] and N.min()>=10,tag+" totals")
    require(Counter(r['mech'] for r in rows)==s['mech_counts'] and
            sum(col("Mc")<=3.5)==s['n_well_recorded'],tag+' strata')
    require(max(col('cv_group'))+1==s['config']['n_cv_groups'] and len(set(assign(rows)))==10,'folds')
    models=[key[3:] for key in rows[0] if key.startswith('IG_')]
    ig={m:col('IG_'+m) for m in models}
    contrasts=s['contrasts_dIG_nats_per_eq']
    require({k.replace('_vs_',' vs ') for k in [v[4:] for v in rows[0] if v.startswith('dIG_')]}==set(contrasts),tag+' contrasts')
    log=(root/'results'/f'fit_{tag}_log.txt').read_text()
    fits=re.findall(r'\] (\S+) perm=(\S+) converged 10/10\s+meanLL/N (\S+)',log)
    require(len(fits)==len(models)+(12 if tag=='primary' else 0),'logged convergence')
    for m,perm,val in fits:
        delta=0
        if perm!='None':
            delta=s['negative_control_perm_dIG_seq_mean'][m]['values'][int(perm)]
            m='B'
        require(close(float(val),np.mean(ig[m]-np.log(cells))+delta,.000050001),tag+" log "+m)
    gain={}
    for oop in (False,True):
        rng=np.random.Generator(np.random.PCG64(777 if oop else 12345))
        base=[m for m in models if ('OOP' in m)==oop]
        if not base:
            continue
        for m in base:
            check_summary(ig[m],s['IG_vs_uniform_nats_per_eq_seq_mean'][m],rng)
            if oop:
                check_summary(col('AUC_'+m),s['AUC_within_sequence_mean'][m],rng)
        if not oop:
            for m in base:
                check_summary(col('AUC_'+m),s['AUC_within_sequence_mean'][m],rng)
        for k,v in contrasts.items():
            if ('OOP' in k)!=oop:
                continue
            a,b=k.split(' vs ')
            d=ig[a]-ig[b]
            require(np.allclose(d,col('dIG_'+a+'_vs_'+b),rtol=0,atol=1e-12),'score difference')
            gain[k]=d
            check_summary(d,v['seq_mean'],rng)
            check_summary(d,v['per_event_pooled'],rng,N)
        for k,v in s['within_bin_dIG_pooled_nats_per_eq'].items():
            if ('OOP' in k)==oop:
                require(sum(b['n_events'] for b in v)==sum(N),'bin total')
                for b in v:
                    if b['n_seq']:
                        rng.integers(b['n_seq'],size=(2000,b['n_seq']))
        if not oop:
            # No per-sequence bin vectors are published. Advance the PRNG
            # by the recorded sample sizes, checking r and K from rebuilt fields.
            for key in ['cfs','ms','vm','r','K']:
                for j,b in enumerate(s['within_bin_raw_AUC_seq_mean'][key]):
                    if slices and key in ('r','K'):
                        check_summary(np.asarray(slices[key,j]),b,rng,zero=.5)
                    elif b['n_seq']:
                        rng.integers(b['n_seq'],size=(2000,b['n_seq']))
        sub=s.get('subgroups_dIG_B+'+('OOP' if oop else 'S')+'_vs_B_seq_mean',[])
        for rec in sub:
            d=gain["B+"+rec['metric']+" vs B"]
            check_summary(d[group_mask(rows,rec['group'])],rec,rng)
        for rec,adj in zip(sub,bh([r['p_one_sided_gt0'] for r in sub])):
            require(close(adj,rec['q_bh']),"BH")
    for oop in (False,True):
        if oop and 'B+OOP vs B' not in contrasts:
            continue
        family=[contrasts[k]['seq_mean'] for k in ('B+CFS vs B','B+MS vs B','B+VM vs B','B+OOP vs B')
                if k in contrasts and ('OOP' not in k or oop)]
        for v,adj in zip(family,holm([x['p_one_sided_gt0'] for x in family])):
            require(close(adj,v['p_holm_incl_oop' if oop else 'p_holm']),'Holm')
    print(f"PASS {tag} sequences={n} events={int(N.sum())} cells={int(cells.sum())} models={len(models)} "
          f"paired contrasts={len(contrasts)} subgroups={sum(len(v) for k,v in s.items() if k.startswith('subgroups_'))}")
    for k,v in contrasts.items():
        m=v['seq_mean']
        print(f"  {k:18} {m['est']:+.8f} [{m['ci95'][0]:+.8f}, {m['ci95'][1]:+.8f}] "
              f"p+={m['p_one_sided_gt0']:.6f}"+(f" Holm={m['p_holm']:.6f}" if 'p_holm' in m else ''))
    return gain

def robustness(rows,gain,gr,bad):
    # Resample entire components. Each sampled component contributes its sum
    # and size, preserving the sequence-mean estimand. Does not change the fit.
    keys=['R+MS vs R','B+MS vs B','B+VM vs B','B+CFS vs B','B+OOP vs B']
    idx=np.random.default_rng(4495).integers(max(gr)+1,size=(10000,max(gr)+1))
    size=np.bincount(gr)[idx].sum(axis=1)
    omitted=sorted(set(i for xs in bad.values() for i in xs))
    print("Descriptive component bootstrap on fixed scores only. Remove scores of rows",omitted,"separately.")
    for k in keys:
        d=gain[k]
        boot=np.bincount(gr,weights=d)[idx].sum(axis=1)/size
        a,b=np.percentile(boot,[2.5,97.5])
        print(f"  {k:14} cluster interval [{a:+.7f}, {b:+.7f}], "
              f"omit affected mean {np.delete(d,omitted).mean():+.7f}")
    print("Thrust and depth>=20 intersection",sum(r['mech']=='thrust' and float(r['depth'])>=20 for r in rows))

def load_tables(p):
    tables={t:list(records(p/'results'/f'per_sequence_{t}.csv')) for t in TAGS}
    reports={t:read(p/'results'/f'summary_{t}.json') for t in TAGS}
    return tables,reports

def reject(title, test, reason):
    try:
        test()
    except ValueError as exc:
        require(str(exc)==reason,"wrong mutation failure: "+str(exc))
        print("REJECTED",title,"->",exc)
        return
    raise AssertionError("escaped mutation: "+title)

def ll(y,eta):
    high=max(eta)
    lz=high+math.log(sum(math.exp(v-high) for v in eta))
    return math.fsum(n*(v-lz) for n,v in zip(y,eta))

def scalar_test(shear,vm,cfs):
    # Principal stress increments (-3,1,5) MPa. Normal and slip along
    # the two diagonals of the 1-3 plane give 1 MPa normal and 4 MPa shear.
    require(close(shear,4),'principal half range')
    require(close(vm,math.sqrt(48)),'von Mises')
    require(close(cfs,4.4),'normal stress sign')

def toy():
    y=[2,0,1]
    e=list(map(math.log,[2,1,3]))
    value=ll(y,e)
    require(close(value,math.log(1/18)) and close(ll(y,[v+17 for v in e]),value),'normalization')
    require(close(cutoff([2.5,2.5,2.6,2.6,3.1]),2.7),'Mc histogram tie')
    require(all(close(a,b) for a,b in zip(holm([.02,.001,.8]),[.04,.003,.8])),'Holm unit')
    require(all(close(a,b) for a,b in zip(bh([.02,.001,.8]),[.03,.003,.8])),'BH unit')
    require(close(holm([.03,.03,.04])[2],.09),'ties')
    scalar_test(4,math.sqrt(48),4.4)
    rows=[{'id':'a'},{'id':'b'}]
    ids={'a':['same'],'b':['same']}
    flag_overlap(rows,ids,[3,3])
    print("PASS algebra, threshold, Holm/BH, shared-ID positive controls")
    reject("reverse Coulomb normal sign",lambda:scalar_test(4,math.sqrt(48),3.6),"normal stress sign")
    reject("omit shear factor 1/2",lambda:scalar_test(8,math.sqrt(48),4.4),"principal half range")
    reject("drop empty cell",lambda:require(close(ll([2,1],[e[0],e[2]]),value),"normalization"),"normalization")
    reject("split a shared ID",lambda:flag_overlap(rows,ids,[3,7]),"shared test/train aftershock IDs")
    print("Arithmetic on reported witnesses. Full membership tests require --pinned-dir.")
    for a,b,overlap,total in [((-16.265,-73.641),(-17.543,-72.077),59,60),
                              ((-4.438,101.367),(-2.625,100.841),160,163)]:
        h=distance(dict(lat=a[0],lon=a[1]),dict(lat=b[0],lon=b[1]))
        require(h>200,"epicentre threshold")
        print(f"  {h:.3f} km > 200 km, shared fraction of smaller sequence {overlap/total:.3%}")
    require(31751+2*1845+3*231==36134 and 31751+1845+231==33827,'ID multiplicities')
    print(f"  592/600 = {592/600:.12f} < 0.987")

def diagnostics(p,primary):
    folder=p/'results'
    ok=read(folder/'okada_check.json')
    require(ok['n_points']==8000 and ok['cutde_sign']==-1 and 0<=ok['rel_err_median']
            <=ok['rel_err_p99']<=ok['rel_err_max']<7.4e-7,"DC3D")
    require(ok['sign_check']['cfs_beyond_tip_MPa']>0>ok['sign_check']['cfs_next_to_centre_MPa'],'lobes')
    oop=read(folder/'oop_check.json')
    beta=math.atan(2.5)/2
    for eps in (.01,.1):
        # Mohr-circle support function at tension-positive mu'=0.4.
        want=eps*5*(math.hypot(1,.4)-.4)
        require(close(oop['proportional_change_eps'+str(eps)]['got'],want,1e-14),"proportional response")
    for k,x in oop.items():
        if k.startswith('angle'):
            require(close(x,0 if 'strike-slip' in k else math.degrees(beta)-30),'optimal angle')
    gap=max(abs(a-b) for k,v in oop.items() if k.startswith('brute') for a,b in v)
    require(gap<=.0016 and oop['rotation_invariance_abs_diff']<=3e-16,'OOP')
    approx=read(folder/'stress_approx_check.json')
    p95=max(x for d in approx.values() for k,x in d.items() if k.startswith('max_shear') and k.endswith('p95'))
    agreement=min(x for d in approx.values() for k,x in d.items() if k.startswith('cfs_sign_agreement'))
    require(p95<=.089 and close(agreement,592/600),'approximation')
    n=(folder/'oop_build_5km_log.txt').read_text().count("master-fault CFS 0.00e+00")
    require(n==204,'OOP CFS log')
    print("OOP grid discrepancy",gap,"max MS p95",p95,"lowest CFS sign agreement",agreement)
    print("FAIL strict sign agreement >= 0.987",agreement>=.987)
    for k,v in primary["calibration"].items():
        require(sum(v['decile_observed'])==primary['n_events'] and close(sum(v['decile_expected']),primary['n_events'],1e-5)
                and sum(v['bin_ncells'])==primary['n_cells'],'calibration mass')
    wb=primary['within_bin_dIG_pooled_nats_per_eq']['B+MS vs B']
    ra=primary['within_bin_raw_AUC_seq_mean']['ms']
    require(wb[1]['est']>0 and ra[4]['est']<.5,"claim exceptions")
    print("FAIL 'positive only beyond 30 km' MS at 5-15 km",wb[1]['est'],wb[1]['ci95'])
    print("MS AUC 60-100 km",ra[4]['est'],ra[4]['ci95'])
    for k,v in primary['negative_control_perm_dIG_seq_mean'].items():
        require(close(np.mean(v['values']),v['mean']),'permutation mean')
        print("Three permutation checks",k,v['values'])
    for v in primary['subgroups_dIG_B+S_vs_B_seq_mean']:
        if v['metric']=='MS':
            print("MS",v['group'],v['n_seq'],round(v['est'],8),np.round(v['ci95'],8).tolist(),"q",round(v['q_bh'],8))
    return int(agreement<.987)+int(wb[1]['est']>0)

def pinned_controls(p,rows,s):
    import copy
    def mutate_row(key):
        altered=[dict(r) for r in rows]
        altered[0][key]=str(float(altered[0][key])+.0001)
        summaries(p,'primary',altered,s)
    reject("change one model score",lambda:mutate_row("IG_B+MS"),'mean')
    reject("change just one dIG",lambda:mutate_row("dIG_B+MS_vs_B"),'score difference')
    for key,reason in [('ci95','bootstrap interval'),('p_holm','Holm'),('est','mean')]:
        alt=copy.deepcopy(s)
        item=alt['contrasts_dIG_nats_per_eq']['B+MS vs B']
        if key=='ci95':
            item['seq_mean'][key][0]*=-1
        elif key=='est':
            item['seq_mean'][key]=item['per_event_pooled']['est']
        else:
            item['seq_mean'][key]=.04
        reject('alter '+key,lambda:summaries(p,'primary',rows,alt),reason)
    altered=[dict(r) for r in rows]
    altered[0]['cv_group']='1'
    reject('switch group',lambda:assign(altered),'CV group membership')

def main():
    global np
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path)
    parser.add_argument('--skip-refit',action='store_true',help='skip D/R/B optimization and raw AUC verification')
    args=parser.parse_args()
    print("PC-6130 independent audit for",PIN)
    toy()
    p=args.pinned_dir
    if p is None:
        print("Standalone controls complete. Supply --pinned-dir to test the empirical claims.")
        return 0
    import numpy as np
    import pyproj,scipy
    print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__,"pyproj",pyproj.__version__)
    tables,reports=load_tables(p)
    rows,s=tables['primary'],reports['primary']
    pinned_controls(p,rows,s)
    ids,data=derive(p,tables,not args.skip_refit)
    folds=assign(rows)
    gr,bad=flag_overlap(rows,ids,folds,True)
    if bad:
        print("FAIL train/test outcome isolation",len(bad),"distinct IDs cross folds")
    witnesses=sum(map(len,ids.values()))
    require(witnesses==36134 and len(bad)==219 and max(gr)+1==166,'unexpected replay population')
    slices=None if args.skip_refit else baselines(rows,data,s,folds)
    failures=diagnostics(p,s)+int(bool(bad))
    for t in TAGS:
        d=summaries(p,t,tables[t],reports[t],slices if t=='primary' else None)
        if t=='primary':
            robustness(rows,d,gr,bad)
    print("All recomputable table intervals checked. No full stress refit.")
    print("Rejected three specific submission assertions" if failures==3 else f"{failures} failures")
    return int(bool(failures))

if __name__=='__main__':
    sys.exit(main())
