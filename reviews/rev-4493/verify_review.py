#!/usr/bin/env python3
"""Independent review of physics-commons #4493. No network or file writes.
python3 verify_review.py                     # standard library arithmetic and controls
python3 verify_review.py --pinned-dir DIR    # original materials root, numpy and scipy
With the 23 external inputs populated, also refit via CAMB. No submitted module is used.
Exit status 1 on mismatch or surviving mutation. --mutate NAME exposes a failing case.
"""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
import math
import os
from pathlib import Path

for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[env] = "1"

BINS = "BGS LRG1 LRG2 LRG3+ELG1 ELG2 QSO Lya".split()
# Small scalar audit targets, no archived code, datasets, mocks or chains.
# full null chi², full alternative chi², deleted difference, noise-free S1, eBOSS full
OBS = {"C1": (15.162278311, 7.135258776, 3.892646554, 1.507184381, 4.264598471),
       "C2": (1664.66618730, 1646.67937830, 14.193729454, .834671171, 13.997581343)}
# Number of simulations, LRG2, maximum, DV
COUNTS = {"C1_HA": (1000,155,410,147), "C1_H0": (1000,2,16,2),
          "C2_HA": (1000,57,218,45), "C2_H0": (1000,0,1,0),
          "C1_HArest": (500,24,80,23), "C2_HArest": (500,20,83,15)}
ADJ = [468,468,18,85,232,468,8,14]  # numerators over 1001
POW = {"+0":12, "-1":53, "-2":134, "-3":215, "+2":0}
MANIFEST = "5a2a0200c7e228c42144053719f9d311d4caa6df57012e2ff79cbf0f9703230c"

class Mismatch(Exception):
    pass

def require(ok, label):
    if not ok:
        raise Mismatch(label)

def near(value, target, label, tol=1e-8):
    require(math.isfinite(value) and abs(value-target) <= tol,
            f"{label} calculated {value:.12g}, target {target:.12g}, tolerance {tol:g}")

def holm(p):
    # The adjusted value is the largest step-down bound through this rank.
    return [min(1., max(t*sum(q >= t for q in p) for t in p if t <= v)) for v in p]

@lru_cache(None)
def cp(k, n):
    """Invert binomial tails directly, independently of beta quantiles."""
    def lower(m):
        if m == 0:
            return 0.
        c = [math.lgamma(n+1)-math.lgamma(i+1)-math.lgamma(n-i+1)
             for i in range(m, n+1)]
        a, b = 0., 1.
        for _ in range(49):
            x = (a+b)/2
            lx, ly = math.log(x), math.log1p(-x)
            tail = math.fsum(math.exp(l+i*lx+(n-i)*ly) for i,l in enumerate(c,m))
            if tail < .025:
                a = x
            else:
                b = x
        return (a+b)/2
    return lower(k), 1-lower(n-k)

def dv(z,m,h):
    return (z*m*m*h)**(1/3)

def reported_checks(mut=None, verbose=True):
    for c, (a,b,d,g,e) in OBS.items():
        drop = a-b-d
        if mut == 'reverse-deletion':
            drop *= -1
        near(drop, 4.13 if c=="C1" else 3.79, c+" deletion", .005)
        near(e-d, .37 if c=="C1" else -.20, c+" swap", .005)
        if verbose:
            print(f"{c} full {a-b:.8f} S1 {drop:.8f} excess {drop-g:.8f} "
                  f"baseline fraction {g/drop:.4%} swap S1 {e-d:.8f}")
    m,h = 17.35069094,19.45534918
    v = dv(.706,m,h)
    # Logarithmic error propagation, with the negative cross term retained.
    cov = 0. if mut=="drop-correlation" else -.0237445646
    sd = v/3*math.sqrt(4*.0323752442/m**2+.111469198/h**2+4*cov/(m*h))
    near(v,16.051,"DR2 DV",.0005)
    near(sd,.113,"DR2 sigma",.0005)
    pulls = [(v-y)/math.hypot(sd,s if mut!='omit-prediction-error' else 0.)
             for y,s in [(16.33342219,.04786783),(16.23621615,.07246590)]]
    for x,y in zip(pulls,[-2.31,-1.39]):
        near(x,y,"pull",.005)
    if verbose:
        print(f"DR2 derived DV {v:.7f} +/- {sd:.7f}, pulls {pulls[0]:.5f} {pulls[1]:.5f}")
    p = []
    for key,(n,k,l,_) in COUNTS.items():
        if mut=="single-as-maximum":
            l=k
        if not key.endswith("rest"):
            p.extend([(j/n if mut=="raw-Holm" else (j+1)/(n+1)) for j in (k,l)])
        if verbose:
            print(key, 'LRG2, any-bin', ' '.join(
                f"{j}/{n} [{cp(j,n)[0]:.6f},{cp(j,n)[1]:.6f}]" for j in (k,l)))
    for x,y in zip(holm(p),ADJ):
        near(x,y/1001,"Holm family")
    near(cp(0,1000)[1],1-.025**.001,"zero-count bound")
    near(cp(134,300)[0],.390,"power interval",.0005)
    near(cp(134,300)[1],.505,"power interval",.0005)
    # Compare actual finite shifts with the centered slope.
    for c,(minus,zero,plus) in zip(OBS,[(9.98924226,7.77723823,5.87192091),
                                       (19.55433433,17.82467597,16.17269514)]):
        slope=(plus-minus)/2
        change=plus-zero
        near(slope, -2.06 if c=='C1' else -1.69, "centered change",.005)
        near(change, -1.90531732 if c=='C1' else -1.65198083, "actual +1 change",2e-7)
        if verbose:
            print(f"{c} +1 shift {change:.6f}, centered slope {slope:.6f}")
    if verbose:
        print("Adjusted", " ".join(f"{v:.7f}" for v in holm(p)))
        print("Reject indices (one-based)", [i for i,v in enumerate(holm(p),1) if v<.05])
        print("CP for 134/300",cp(134,300))
        print("PASS reported-number checks")

MUTATIONS = ["reverse-deletion","drop-correlation","omit-prediction-error",
             "single-as-maximum","raw-Holm"]
def must_fail(name, f):
    try:
        f()
    except Mismatch as err:
        print("REJECTED", name, "-",err)
    else:
        raise Mismatch(f"mutation survived: {name}")

def read(path):
    return json.loads(path.read_text(encoding='utf8'))

def check_test(test,k,n,obs):
    require(test["n"]==n and test["k"]==k, f"counts {k}/{n} vs {test['k']}/{test['n']}")
    near(test['p'],k/n,'frequency')
    near(test['p_plus1'],(k+1)/(n+1),'MC plus one')
    near(test['obs'],obs,"observed threshold")
    for a,b in zip(test['ci95'],cp(k,n),strict=True):
        near(a,b,'Clopper-Pearson',2e-10)

def check_fit(rec,tag):
    full=rec["full"]
    d=full['chi2_lcdm']-full['chi2_w0wa']
    near(full['dchi2'],d,tag+' full')
    require(d>=-1e-7,tag+' nesting')
    w,v=full['x_w0wa'][:2]
    require(set(rec['loo'])==set(BINS), tag+' bin set')
    for section,base,center in [('loo',d,(w,v)),
                                  ('comp',rec['dvfap_full']['dchi2'],rec['dvfap_full']['x_w0wa'][:2])]:
        for b,z in rec[section].items():
            s=base-z['dchi2']
            near(z['S1'],s,tag+' '+b+' deletion')
            if section=='loo':
                near(z['share'],s/base,tag+' share')
                require(z['ndof']==(1 if b=='BGS' else 2),tag+' block dimension')
            a=(center[0]-z['w0'])/full['sig_w0']
            t=(center[1]-z['wa'])/full['sig_wa']
            rho=full['rho']
            near(z['S2'],(a*a+t*t-2*rho*a*t)/(1-rho*rho),tag+' S2',1e-6)
            require(z["w0"]+z["wa"]<0 and z['dchi2']>=-1e-7,tag+' bounds '+b)

def mock_audit(res,real,mt):
    from scipy import stats
    primary=[]
    for name,(n,k,l,kdv) in COUNTS.items():
        c,fid=name.split('_')
        key='DR2_'+name
        r=real['DR2'][c]
        data=read(res/'mocks'/(key+'.json'))
        tests=mt[key]
        rows=data['mocks']
        require((data['combo'],data['fiducial'],data['release'],data['n'],data['seed'])==
                (c,fid,'DR2',n,20261220),key+' settings')
        require([row.get('i') for row in rows]==list(range(n)) and tests['n_err']==0
                and tests['n_ok']==n and all('error' not in row for row in rows),key+' IDs/errors')
        expected=([-1.,0.]+r['full']['x_lcdm'] if fid=='H0' else r['asimov'][fid]['p_fid'])
        require(np.allclose(data['p_fid'],expected,rtol=0,atol=1e-8),key+' fiducial')
        check_fit(r,c)
        for i,row in enumerate(rows):
            check_fit(row,f'{key} #{i}')
        d=np.array([row['full']['dchi2'] for row in rows])
        s=np.array([[row['full']['dchi2']-row['loo'][b]['dchi2'] for b in BINS] for row in rows])
        t=np.array([[row['loo'][b]['S2'] for b in BINS] for row in rows])
        o=r['loo']['LRG2']
        def test(label,x,y):
            tt=tests[label]
            count=int(np.count_nonzero(x>=y))
            check_test(tt,count,len(x),y)
            near(tt['mock_median'],np.median(x),'median')
            near(tt['mock_q95'],np.percentile(x,95),'q95')
            return count
        test('dchi2_full',d,r['full']['dchi2'])
        mask=d>1
        require(tests['n_share_defined']==mask.sum(),'share cut')
        for stat,a in [('S1',s),('S2',t),('share',s[mask]/d[mask,None])]:
            hits=test('p_bin_'+stat,a[:,2],o[stat]),test('p_LEE_'+stat,a.max(axis=1),o[stat])
            if stat=='S1':
                require(hits==(k,l),key+' count targets')
                if fid!='HArest':
                    primary.extend((v+1)/(n+1) for v in hits)
        for component in ('LRG1:DV','LRG2:DV','LRG1:FAP','LRG2:FAP'):
            v=np.array([m['dvfap_full']['dchi2']-m['comp'][component]['dchi2'] for m in rows])
            kc=test('p_comp_'+component,v,r['comp'][component]['S1'])
            if component=='LRG2:DV':
                require(kc==kdv,'DV tail')
        for mdl in ('lcdm','w0wa'):
            fld='chi2pred_'+mdl
            v=np.array([m['loo']['LRG2'][fld] for m in rows])
            test('p_pred_LRG2_'+mdl+'_mock',v,o[fld])
        cal=tests['predictive_calibration_true_model']['bins']
        for j,b in enumerate(BINS):
            for field,value in [('frac_dominant_bin',np.mean(s.argmax(axis=1)==j)),
                                ('mock_mean_S1',s[:,j].mean()),('mock_sd_S1',s[:,j].std()),
                                ('placebo_p_bin_S1',np.mean(s[:,j]>=r['loo'][b]['S1']))]:
                near(tests[field][b],value,key+' '+field)
            fld='chi2pred_'+('lcdm' if fid=='H0' else 'w0wa')
            q=np.array([m['loo'][b][fld] for m in rows])
            pv=np.sort(np.exp(-q/2) if j else [math.erfc(math.sqrt(x/2)) for x in q])
            u=np.arange(n)/n
            ks=max(np.max(pv-u),np.max(u+1/n-pv))
            near(cal[b]['ks_stat'],ks,'KS')
            near(cal[b]['ks_p'],stats.kstwo.sf(ks,n),'KS tail')
            near(cal[b]['frac_below_0p05'],np.mean(pv<.05),'KS size')
        q95=np.percentile(s[:,2],95)
        strong=d>=r['full']['dchi2']
        print(f"{key} all {n} IDs, LRG2/max/DV {k}/{l}/{kdv}, mean/sd {s[:,2].mean():.6f}/"
              f"{s[:,2].std():.6f}, q95 {q95:.6f}, share n={mask.sum()}, "
              f"QSO KS p={cal['QSO']['ks_p']:.5f}, LRG1/2 top {np.mean(s.argmax(1)==1):.3f}/"
              f"{np.mean(s.argmax(1)==2):.3f}, wa at -3 {sum(m['full']['x_w0wa'][1]<-2.99999 for m in rows)}, "
              f"max tail among equally strong fits {sum(strong & (s.max(1)>=o['S1']))}/{strong.sum()}")
        if name=='C1_HA':
            pw=read(res/'power_C1.json')
            near(pw['null_q95_S1'],q95,'offset threshold')
            require(np.count_nonzero(s[:300,2]>=q95)==12,'paired zero offset count')
            for shift,count in POW.items():
                check_test(pw['shifts'][shift]['power'],count,300,q95)
            bad=dict(rows[0]['loo']['LRG2'],S1=rows[0]['loo']['LRG2']['S1']+.01)
            altered=dict(rows[0],loo=dict(rows[0]['loo'],LRG2=bad))
            must_fail('alter saved mock S1',lambda:check_fit(altered,'mock 0'))
            must_fail('alter exceedance count',lambda:check_test(tests['p_bin_S1'],k+1,n,o['S1']))
    for z,a,expected in zip(mt['holm_primary'],holm(primary),ADJ,strict=True):
        near(a,expected/1001,"independent Holm")
        near(z['p_holm'],a,'stored Holm')
        require(z['reject_0p05']==(a<.05),'Holm decision')
    require(mt['holm_primary_complete'],'incomplete family')
    print("PASS independent recount from 5000 archived fits and every bin deletion")


def matrix_check(a,b,label,tol=2e-8):
    near(float(np.max(np.abs(np.asarray(a)-b))),0.,label,tol)

def archive_audit(res,real):
    from scipy.stats import chi2
    combined=read(res/'results.json')
    for key,stem in [('mock_tests','mock_tests'),('controls','controls'),('reproducibility','repro'),
                     ('posthoc_fixed_background_BAO_only','fixedbg'),
                     ('posthoc_power_LRG2_DV_offset_C1','power_C1')]:
        require(combined[key]==read(res/(stem+'.json')),key+' combined report')
    val=read(res/'camb_validation.json')
    require(val==combined['validation']['camb_background'] and val['n_points']==56,'CAMB sample')
    maxima=[val[k]['maxabs'] for k in ('dtheta_rel','drd_rel','dDM_rel_max','dH_rel_max')]
    print('CAMB validation maxima',maxima,'theta max in sigma',maxima[0]/val['theta_star_sigma_rel'])
    require(all(x<b for x,b in zip(maxima,[1.27e-5,1.07e-5,2.e-6,3.45e-7])),'CAMB sample maxima')
    ratios=[]
    for rel,dat in real.items():
        for c,r in dat.items():
            full=r['full']
            d=full['chi2_lcdm']-full['chi2_w0wa']
            near(d,full['dchi2'],'full difference')
            report=combined['influence_realdata'][rel+'_'+c]
            near(d,report['dchi2_full'],'reported difference',5.01e-5)
            for scan in r.get('perturb',[]):
                p={u['shift_sigma']:u['dchi2'] for u in scan['scan']}
                slope=(p[1]-p[-1])/2
                near(slope,report['perturb_LRG2'][scan['component']]['ddchi2_per_sigma'],
                     'centered slope',5.01e-5)
                near(p[0],r['dvfap_full']['dchi2'],'zero shift',1e-6)
                if rel=='DR2' and c in OBS and scan['component']=='DV':
                    print(c,'stored +1 change',p[1]-p[0],'centered',slope)
            for b,y in r['loo'].items():
                near(y['S1'],d-y['dchi2'],'bin deletion')
                near(y['share'],y['S1']/d,'share')
                for field in ('S1','S2','share'):
                    near(y[field],report[field][b],field+' combined',5.01e-5)
                for fid in ('HA','HArest'):
                    near(r['asimov'][fid]['S1'][b],report['S1_asimov_'+fid][b],
                         fid+' combined',5.01e-5)
            for b,y in r['comp'].items():
                near(y['S1'],r['dvfap_full']['dchi2']-y['dchi2'],'component deletion')
            for mdl in ('lcdm','w0wa'):
                pv=[chi2.sf(t['chi2pred_'+mdl],t['ndof']) for t in r['loo'].values()]
                matrix_check(pv,[t['ppred_'+mdl] for t in r['loo'].values()],'predictive p')
                matrix_check(holm(pv),[t['ppred_'+mdl+'_holm'] for t in r['loo'].values()],'predictive Holm')
            x=r['loo']['LRG2']['S1']
            g=r['asimov']['HA']['S1']
            if rel=='DR2':
                ratios.append(x/g['LRG2'])
                if c in OBS:
                    matrix_check([full['chi2_lcdm'],full['chi2_w0wa'],d-x,g['LRG2']],OBS[c][:4],'targets')
                    require(max(g,key=g.get)=='LRG1','rank')
                    dd=[r['comp']['LRG2:'+t]['S1']-r['asimov']['HA']['S1_comp']['LRG2:'+t]
                        for t in ['DV','FAP']]
                    print(c,'DV and FAP separate excesses',dd)
                    require(dd[0]>abs(dd[1]),'channel attribution')
            print(f"{rel} {c} full={d:.7f}, LRG2={x:.7f}, noise-free={g['LRG2']:.7f}, "
                  f"ratio={x/g['LRG2']:.5f}, basis change={r['dvfap_full']['dchi2']-d:.5f}")
    print("DR2 range of ratios",min(ratios),max(ratios))
    rep=read(res/'repro.json')
    for v,combos in rep['influence_variants'].items():
        for c,r in combos.items():
            for b,y in r.items():
                if v!='both_SDSS':
                    near(y['dchi2_full']-y['S1'],real['DR2'][c]['loo'][b]['dchi2'],v+' rest',1e-6)
                if v=='eBOSS070_for_LRG2' and c in OBS:
                    near(y['dchi2_full'],OBS[c][-1],'swap')
    controls=read(res/'controls.json')
    for c,models in controls['residuals'].items():
        for mdl,samples in models.items():
            for name,y in samples.items():
                for i,t in enumerate(['DV','FAP']):
                    near(y['pull_'+t],(y['obs'][i]-y['pred'][i])/math.hypot(
                        y['sig_obs'][i],y['sig_pred'][i]),'predictive pull')
            print(c,mdl,'DV pulls DR2/DR1/increment/eBOSS',
                  ['%.5f'%samples[n]['pull_DV'] for n in
                   ['DESI_DR2','DESI_DR1','DESI_DR2_increment','eBOSS_DR16']])
        p=controls['injection'][c]['+2sigma_DV']
        print(c,'+2 injection S1 and predictive p',p['S1'],math.exp(-p['chi2pred_w0wa']/2))
    mc=read(res/'mcmc.json')
    for c in ('C0','C1','C2'):
        means=[]
        for tag in ('full','noLRG2'):
            k='DR2_'+c+'_'+tag
            x=np.load(res/'chains'/(k+'.npy'),allow_pickle=False).astype(float)
            m=mc[k]
            require(x.shape[0]==38400 and np.all(x[:,0]+x[:,1]<0),k+' samples')
            mean=np.array([m[t]['mean'] for t in ('w0','wa')])
            means.append(mean)
            matrix_check((x[:,:2].mean(0)-mean)/x[:,:2].std(0),0,k+' thinned mean in SD',.035)
            matrix_check([m[t]['sd']/s for s,t in zip(x[:,:2].std(0),('w0','wa'))],1,k+' SD',.03)
            near(m['n_over_tau'],(m['nstep']-m['burn'])/max(m['tau']),'tau')
            print(k,'thinned means',x[:,:2].mean(0),'n/tau %.5f max Rhat %.7f'%(
                m['n_over_tau'],max(m['rhat'])))
        diff=means[0]-means[1]
        shift=mc['shift_'+c]
        matrix_check(diff,[shift['dw0'],shift['dwa']],'full minus deletion')
        near(shift['mahalanobis2'],diff @ np.linalg.solve(mc['DR2_'+c+'_full']['cov_w0wa'],diff),'metric')
        print('full minus deleted',diff,'D^2',shift['mahalanobis2'])
    fixed=read(res/'fixedbg.json')
    f=fixed['real']
    q=f['E_loo']['LRG2']/sum(f['E_loo'].values())
    near(q,f['E_share']['LRG2'],'e-value normalization')
    for fid,k,l in [('HA',41,194),('H0',0,0)]:
        for kind,count in [('bin',k),('LEE',l)]:
            check_test(fixed[fid]['p_'+kind+'_Eshare'],count,1000,q)
    print('Fixed-background E share',q,'S1 ratio',f['share']['LRG2'])
    print('PASS archive consistency')

def external_inputs(root):
    data=root/'data'
    sources=sorted(data.glob('*/SOURCE.txt'))
    require(len(sources)==7 and sha256(b''.join(p.read_bytes() for p in sources)).hexdigest()==MANIFEST,
            "manifest digest")
    files=[]
    for p in sources:
        for row in p.read_text().splitlines()[1:]:
            if row.strip():
                digest,name=row.split()
                files.append((p.parent/name,digest))
    require(len(files)==23,'file count')
    present=0
    for f,d in files:
        if f.is_file():
            require(sha256(f.read_bytes()).hexdigest()==d, f.name+' digest')
            present+=1
    require(present in (0,23),'incomplete file set')
    print(f'PASS 7 manifests, {present} populated input checksums')
    return bool(present)

def as_vf(x,z):
    return np.array([dv(z,x[0],x[1]),x[0]/x[1]])

def jac_vf(x,z):
    # Complex-step derivatives of the nonlinear map.
    return np.column_stack([as_vf(x+1e-20j*d,z).imag*1e20 for d in np.eye(2)])

def block_data(data,res):
    def load(pair):
        raw,cov=pair
        z,v=np.loadtxt(raw,usecols=(0,1),unpack=True)
        types=np.loadtxt(raw,usecols=2,dtype=str)
        V=np.loadtxt(cov)
        require(np.all(V[z[:,None]!=z[None,:]]==0),'off-block covariance')
        np.linalg.cholesky(V)
        return z,v,V,[s.split('_')[0] for s in types]
    def desi(n):
        d=data/f'desi_dr{n}_bao'
        return load((next(d.glob('*mean.txt')),next(d.glob('*cov.txt'))))
    dr1,dr2=desi(1),desi(2)
    z,y,V,obs=dr2
    require(obs==['DV']+5*['DM','DH']+['DH','DM'],'DR2 ordering')
    require(list(np.unique(z))==[.295,.51,.706,.934,1.321,1.484,2.33],'redshifts')
    path=data/'sdss_bao'
    ze,e,E,eo=load((path/'sdss_DR16_LRG_BAO_DMDH.dat',path/'sdss_DR16_LRG_BAO_DMDH_covtot.txt'))
    require(eo==['DM','DH'] and np.all(ze==.698),'eBOSS definition')
    sl=slice(3,5)
    require(dr1[3][sl]==['DM','DH'] and np.all(dr1[0][sl]==.706),'DR1 block')
    a,A=dr1[1][sl],dr1[2][sl,sl]
    b,B=y[sl],V[sl,sl]
    # Equivalent form of nested increment, using the covariance of the difference.
    np.linalg.cholesky(A-B)
    W=B @ np.linalg.inv(A-B)
    inc=b+W@(b-a)
    N=B+W @ B
    R=read(res/'repro.json')
    matrix_check(N,R['DR2_increment_LRG2']['cov'],'increment covariance')
    matrix_check(inc,R['DR2_increment_LRG2']['DMDH'],'increment mean')
    print("Nested eig",np.linalg.eigvalsh(A-B),"increment",inc)
    def vs(x,C,z):
        J=jac_vf(x,z)
        return as_vf(x,z),J @ C@J.T
    def pairtest(x,C,u,D,X,result):
        delta=u-x
        S=C+D-X-X.T
        np.linalg.cholesky(S)
        q=delta @ np.linalg.solve(S,delta)
        near(q,result['chi2'],'difference chi2')
        near(math.exp(-q/2),result['p'],'difference tail')
        matrix_check(delta/np.sqrt(S.diagonal()),result['pulls'],'difference pulls')
    def root(C):
        # Positive square root via Cayley-Hamilton.
        t=math.sqrt(np.linalg.det(C))
        return (C+t*np.eye(2))/math.sqrt(np.trace(C)+2*t)
    for key,X in [('nested_Cov12=C_DR2',B),('independent',np.zeros((2,2))),
                  ('DESI_C=sqrt(N1/N2)',math.sqrt(771875/1613562)*root(A)@root(B))]:
        r=R['DR1_vs_DR2_LRG2']['tests'][key]
        pairtest(a,A,b,B,X,r['DMDH'])
        pairtest(*vs(a,A,.706),*vs(b,B,.706),jac_vf(a,.706)@X @ jac_vf(b,.706).T,r['DVFAP'])
    pairtest(*vs(a,A,.706),*vs(inc,N,.706),np.zeros((2,2)),R['DR1_vs_DR2increment_LRG2_DVFAP'])
    r=R['eBOSS_vs_DR2_LRG2_DMDH']
    ratio=np.array(r['z_rescale_ratio'])
    x=e*ratio
    C=E*np.outer(ratio,ratio)
    for corr in [0.,.57]:
        X=corr*root(C)@root(B)
        pairtest(x,C,b,B,X,r['tests'][f'C={corr}'])
        t=R['eBOSS_vs_DR2_LRG2_DVFAP']['tests'][f'C={corr}']
        pairtest(*vs(x,C,.706),*vs(b,B,.706),jac_vf(x,.706)@X @ jac_vf(b,.706).T,t)
        print('eBOSS vs DR2',corr,'DV pull, joint p',t['pulls'][0],t['p'])
    for q,S,zz in [(a,A,.706),(b,B,.706),(inc,N,.706),(e,E,.698)]:
        t,U=vs(q,S,zz)
        print(f'z={zz} DV/FAP',t,'sd',np.sqrt(U.diagonal()))
    return dr2,[(a,A,.706),(inc,N,.706),(e,E,.698)],dr1


# Independent physical calculation. Work in (w0, wa, omega_b, omega_bc, h).
# Integrate in u=log(1+z) using a Legendre antiderivative for all low-z distances.
# Use a fresh CAMB grid for early quantities and the exact CAMB radiation densities.
def cmb_background(par):
    import camb
    w,v,b,t,h=par
    p=camb.set_params(H0=h*100,ombh2=b,omch2=t-b,nnu=3.044,mnu=.06,
                      w=w,wa=v,dark_energy_model="ppf",TCMB=2.7255)
    return camb.get_background(p)

C100=2997.92458
MEAN=[.0104103,.02223,.14208]
REF=[-1.,0.,.02223,.14208,.675]

def radiation(bg,u):
    d=bg.get_background_densities(np.exp(-u))
    return (d['neutrino']+d['photon']+d['nu'])*(C100**2/3)

def early_grid():
    from scipy.interpolate import RectBivariateSpline
    bb,tt=np.linspace(.0207,.024,7),np.linspace(.133,.151,9)
    out=np.zeros((3,len(bb),len(tt)))
    for j,b in enumerate(bb):
        for k,t in enumerate(tt):
            d=cmb_background([-1.,0.,b,t,.675]).get_derived_params()
            out[:,j,k]=d['zstar'],d['rstar'],d['rdrag']
    return [RectBivariateSpline(bb,tt,x,kx=4,ky=4).ev for x in out]

def sn_basis(data,c='C2'):
    """Project the SN likelihood on smooth distance functions, eliminating M by QR.
    The discarded orthogonal residual contributes the same constant to both models."""
    from scipy.linalg import solve_triangular
    def matrix(file):
        with open(file) as stream:
            size=int(stream.readline())
            return np.loadtxt(stream).reshape(size,size)
    if c=='C2':
        path=data/'sn_desy5'
        z,zh,y,sigma=np.loadtxt(path/'DES-SN5YR_HD.csv',delimiter=',',skiprows=1,
                                usecols=(3,4,5,6),unpack=True)
        cov=matrix(path/'covsys_000.txt')
        cov.flat[::len(y)+1]+=sigma**2
    elif c=='C3':
        path=data/'sn_pantheonplus'
        z,zh,y=np.loadtxt(path/'Pantheon+SH0ES.dat',skiprows=1,usecols=(2,6,8),unpack=True)
        mask=z>.01
        z,zh,y=z[mask],zh[mask],y[mask]
        cov=matrix(path/'Pantheon+SH0ES_STAT+SYS.cov')[np.ix_(mask,mask)]
    elif c=='C4':
        path=data/'sn_union3'
        z,zh,y=np.loadtxt(path/'lcparam_full.txt',usecols=(1,2,4),unpack=True)
        matrix_check(z,zh,'Union3 redshift convention')
        cov=matrix(path/'mag_covmat.txt')
    else:
        path=data/'sn_desdovekie'
        z,zh,y=np.loadtxt(path/'DES-Dovekie_HD.csv',delimiter=',',skiprows=1,
                          usecols=(2,3,4),unpack=True)
        precision=np.zeros((len(y),len(y)))
        with np.load(path/'covtot_inv_000.npz',allow_pickle=False) as d:
            precision[np.triu_indices(len(y))]=d['cov']
        chol=np.linalg.cholesky(precision+np.triu(precision,1).T)
    require(len(y)=={'C2':1829,'C3':1590,'C4':22,'C5':1820}[c],c+' SN size')
    if c!='C5':
        L=np.linalg.cholesky(cov)
    def whiten(x):
        return chol.T @ x if c=='C5' else solve_triangular(L,x,lower=True)
    # Interpolate log(DM/z) at Chebyshev points. Profile out the constant mode.
    u=np.log1p(z)
    scale=u.max()/2
    nodes=np.polynomial.chebyshev.chebpts1(16)
    at=(1+nodes)*scale
    design=np.polynomial.chebyshev.chebvander(u/scale-1,15)
    T=np.polynomial.chebyshev.chebvander(nodes,15)
    Q,R=np.linalg.qr(whiten(design))
    P=R[1:]@np.linalg.inv(T)
    target=y-25-5*np.log10((1+zh)*z)
    target=whiten(target)
    const=target-Q@(Q.T @ target)
    print(c,'SN length',len(y),'orthogonal chi2 constant',const @ const)
    return np.expm1(at),P,Q[:,1:],Q[:,1:].T @ target,const @ const

class Distances:
    def __init__(self,bao,grid,sn):
        z,self.y,self.V,self.obs=bao
        self.z=z
        self.grid=grid
        self.sn=sn
        # Interpolation of the integrand in a basis of Legendre polynomials.
        from numpy.polynomial import legendre as lg
        n=24
        low,_=lg.leggauss(n)
        top=np.log1p(z.max())
        low_u=top*(low+1)/2
        samples=np.r_[z,sn[0]] if sn is not None else z
        coeff=lg.legint(np.linalg.inv(lg.legvander(low,n-1)),lbnd=-1)
        self.int_matrix=(lg.legvander(2*np.log1p(samples)/top-1,n)@coeff*top/2).T
        self.n=n
        # High-z integral to z=1090. Correct the short final segment below.
        q,weights=lg.leggauss(72)
        self.ref_u=np.log(1091.)
        self.hw=weights*self.ref_u/2
        self.u=np.r_[low_u,np.log1p(z),(q+1)*self.ref_u/2,self.ref_u,0.]
        bg=cmb_background(REF)
        self.rad=radiation(bg,self.u)
        self.a=np.exp(-self.u)
        self.tcoef=self.u+self.a-1
        self.rstar_rad=self.rad[-2]
        cc=1.e-9*np.array([[.006621,.12444,-1.1929],[.12444,21.344,-94.001],
                           [-1.1929,-94.001,1488.4]])
        self.L=np.linalg.cholesky(self.V)
        self.Lc=np.linalg.cholesky(cc)
        self.W=np.linalg.inv(self.L)
        self.Wc=np.linalg.inv(self.Lc)

    def native(self,p):
        w,v,b,t,h=p.T
        zs,rs,rd=[fn(b,t) for fn in self.grid]
        # F(u)=c/H(z) * (1+z). Use H² a⁴ in units of 100².
        de=(h*h-t-self.rad[-1])[:,None]*np.exp((3*w[:,None]-1)*self.u+3*v[:,None]*self.tcoef)
        h2a4=self.rad+t[:,None]*self.a+de
        F=C100*self.a/np.sqrt(h2a4)
        dm=F[:,:self.n]@self.int_matrix
        nb=len(self.z)
        dh=F[:,self.n:self.n+nb]/(1+self.z)
        dm_star=F[:,self.n+nb:-2]@self.hw
        du=np.log1p(zs)-self.ref_u
        # Endpoint derivative, radiation approximated as relativistic over |du| < .01.
        slope=-1+.5*t/1091./h2a4[:,-2]
        dm_star+=du*F[:,-2]*(1+du*slope/2)
        vec=np.where(np.array(self.obs)=='DH',dh,dm[:,:nb])/rd[:,None]
        for i,obs in enumerate(self.obs):
            if obs=='DV':
                vec[:,i]=dv(self.z[i],dm[:,i],dh[:,i])/rd
        pieces=[vec,np.column_stack([rs/dm_star,b,t])]
        if self.sn is not None:
            pieces.append((5*np.log10(dm[:,nb:]/self.sn[0]))@self.sn[1].T)
        return np.hstack(pieces)

    def observed(self):
        return np.r_[self.y,MEAN,[] if self.sn is None else self.sn[3]]

    def white(self,vec):
        return np.hstack([vec[:,:13]@self.W.T,vec[:,13:16]@self.Wc.T,vec[:,16:]])

    def draw(self,p,n):
        m=self.native(np.array([p]))
        # Match the intended random numbers, including their order before whitening.
        noise=np.stack([np.random.default_rng([20261220,i]).standard_normal(
            16+(1829 if self.sn is not None else 0)) for i in range(n)])
        noise[:,0:13]=noise[:,:13]@self.L.T
        noise[:,13:16]=noise[:,13:16]@self.Lc.T
        if self.sn is not None:
            noise=np.hstack([noise[:,:16],noise[:,16:]@self.sn[2]])
        return m+noise

    def transformed(self,y):
        # Exact central transform and delta-method covariance at this realization.
        def trans(x):
            r=x.copy()
            for j in range(1,13,2):
                m,h=(j,j+1) if self.obs[j]=='DM' else (j+1,j)
                r[:,j]=dv(self.z[j],x[:,m],x[:,h])
                r[:,j+1]=x[:,m]/x[:,h]
            return r
        J=np.eye(13)
        for j in range(1,13,2):
            ii=[j,j+1] if self.obs[j]=='DM' else [j+1,j]
            J[j:j+2,ii]=jac_vf(y[ii],self.z[j])
        cov=J @ self.V @ J.T
        return trans,cov

def profile(model,y,start,drop=(),rot=False,asimov=False):
    """Reference fit using different quadrature, coordinates and M elimination."""
    from scipy.optimize import least_squares
    trans,cov=model.transformed(y) if rot else (lambda x:x,model.V)
    nb=len(model.z)
    keep=np.delete(np.arange(nb),drop)
    W=np.linalg.inv(np.linalg.cholesky(cov[np.ix_(keep,keep)]))
    target=trans(y[None,:])[0]
    def fit(lcdm,x0):
        def residual(x):
            p=np.r_[[-1.,0.],x] if lcdm else x
            v=target-trans(model.native(p[None,:]))[0]
            return np.r_[W @ v[keep],model.Wc @ v[nb:nb+3],v[nb+3:]]
        ix=2 if lcdm else 0
        lo=[-3.,-3.,.0207,.133,.4][ix:]
        hi=[1.,2.,.024,.151,1.][ix:]
        r=least_squares(residual,np.array(x0[ix:]),x_scale='jac',method='dogbox',
                        bounds=(lo,hi),ftol=1e-11,xtol=1e-10,gtol=1e-9)
        require(r.success and (lcdm or r.x[0]+r.x[1]<0),'independent fit convergence')
        return r
    null=fit(True,REF)
    if asimov:
        return 2*null.cost
    alt=fit(False,start)
    return 2*(null.cost-alt.cost),alt.x,null,alt

def direct_test(model,p):
    bg=cmb_background(p)
    d=bg.get_derived_params()
    z=model.z
    m=bg.comoving_radial_distance(z)/d['rdrag']
    h=299792.458/bg.hubble_parameter(z)/d['rdrag']
    x=np.where(np.array(model.obs)=='DM',m,h)
    x[0]=dv(z[0],m[0],h[0])
    v=model.native(np.array([p]))[0]
    err=np.max(np.abs(v[:13]/x-1))
    eth=abs(v[13]*100/d['thetastar']-1)
    print('direct CAMB max relative BAO, theta errors',err,eth)
    require(err<5e-5 and eth<5e-5,'CAMB comparison')
    return bg

def physical_checks(model,c,r,res,variants):
    y=model.observed()
    start=[-.7,-1.,.0222,.142,.66]
    d,p,n,a=profile(model,y,start)
    print(c,'new fit',p,'Delta',d)
    direct_test(model,p)
    bg=direct_test(model,[-1.,0.,*n.x])
    near(d,r['full']['dchi2'],'full Delta',.015)
    if model.sn is not None:
        for t,k in [(n,'chi2_lcdm'),(a,'chi2_w0wa')]:
            near(t.cost*2+model.sn[4],r['full'][k],k,.04)
    if c=='C1':
        z=np.array([.698,.706])
        dm=bg.comoving_radial_distance(z)
        hh=bg.hubble_parameter(z)
        matrix_check([dm[1]/dm[0],hh[0]/hh[1]],
                     read(res/'repro.json')['eBOSS_vs_DR2_LRG2_DMDH']['z_rescale_ratio'],'redshift',1e-6)
    predicted=model.native(p[None,:])[0]
    g=profile(model,predicted,p,asimov=True)
    drops=[[0]]+[[i,i+1] for i in range(1,13,2)]
    for j,b in enumerate(BINS):
        minus=profile(model,y,p,drops[j])
        ds=d-minus[0]
        gs=g-profile(model,predicted,p,drops[j],asimov=True)
        print(f"{c} {b} observed S1 {ds:.6f} noise-free {gs:.6f}")
        near(ds,r['loo'][b]['S1'],b+' observed',.012)
        near(gs,r['asimov']['HA']['S1'][b],b+' Asimov',.012)
        if b=='LRG2':
            rest=minus[0]
            fid_rest=minus[1]
            for t,kind in zip(minus[2:],['lcdm','w0wa']):
                q=t.x
                def vf(x):
                    xp=np.r_[[-1.,0.],x] if kind=='lcdm' else x
                    return as_vf(model.native(xp[None,:])[0,3:5],.706)
                jac=np.column_stack([(vf(q+eps)-vf(q-eps))/(2.e-7)
                                     for eps in np.eye(len(q))*1.e-7])
                vp=jac @ np.linalg.inv(t.jac.T @ t.jac)@jac.T
                ref=read(res/'controls.json')['residuals'][c][kind]['DESI_DR2']
                matrix_check(vf(q),ref['pred'],'prediction',.001)
                matrix_check(np.sqrt(vp.diagonal()),ref['sig_pred'],'prediction SD',.001)
                print(c,kind,'predicted DV and SD',vf(q)[0],np.sqrt(vp[0,0]))
    for label,x in [('obs',y),('HA',predicted)]:
        total=profile(model,x,p,rot=True)[0]
        pair=total-profile(model,x,p,[3,4],rot=True)[0]
        terms=[]
        for i,key in [(3,'LRG2:DV'),(4,'LRG2:FAP'),(1,'LRG1:DV'),(2,'LRG1:FAP')]:
            if label=='HA' and i<3:
                continue
            change=total-profile(model,x,p,[i],rot=True)[0]
            ref=(r['comp'][key]['S1'] if label=='obs' else r['asimov']['HA']['S1_comp'][key])
            near(change,ref,key,.012)
            print(c,label,key,'S1 %.7f'%change)
            if i in [3,4]:
                terms.append(change)
        # Allocate each channel its average marginal gain over the two insertion orders.
        v=(pair+terms[0]-terms[1])/2
        allocation=np.array([v,pair-v])
        print(c,label,'rotated pair and two-order mean contributions',pair,allocation)
        if label=='obs':
            observed_allocation=allocation
        else:
            excess=observed_allocation-allocation
            print(c,'rotated excess split DV/FAP',excess,'DV fraction',excess[0]/excess.sum())
            require(excess[0]>abs(excess[1]),'order-averaged attribution')
    for (x,C,zz),tag in zip(variants,['DR1_LRG2_in_DR2','DR2increment_LRG2_in_DR2','eBOSS070_for_LRG2']):
        z,v,V=model.z.copy(),model.y.copy(),model.V.copy()
        z[3:5],v[3:5],V[3:5,3:5]=zz,x,C
        swap=Distances((z,v,V,model.obs),model.grid,model.sn)
        dd,pp,*_=profile(swap,swap.observed(),p)
        y0=swap.native(pp[None,:])[0]
        gg=profile(swap,y0,pp,asimov=True)-profile(swap,y0,pp,[3,4],asimov=True)
        val=read(res/'repro.json')['influence_variants'][tag][c]['LRG2']
        near(dd-rest,val['S1'],'swap S1',.012)
        near(gg,val['S1_asimov_HA'],'swap baseline',.012)
        print(c,tag,'observed / noise-free',dd-rest,gg)
    return {'HA':p,'HArest':fid_rest,'H0':np.r_[[-1.,0.],n.x]}


def solve_group(model,y,p0,free,drop):
    """Small batched Gauss-Newton solver. Re-solve on the wa=-3 face if needed."""
    p=np.broadcast_to(p0,(len(y),5)).copy()
    out=np.zeros(len(p))
    cols=np.array(free)
    n=len(cols)
    keep=np.delete(np.arange(y.shape[1]),drop)
    target=model.white(y)[:,keep]
    def eval_p(x):
        return model.white(model.native(x))[:,keep]
    scales=np.array([2.e-6,3.e-6,2.e-8,5.e-8,2.e-7])[cols]
    diff=np.eye(5)[cols]*scales[:,None]
    inds=np.arange(len(y))
    lo=np.array([-3.,-3.,.0207,.133,.4])
    hi=np.array([1.,2.,.024,.151,1.])
    for it in range(30):
        if not len(inds):
            break
        u=p[inds]
        pred=eval_p(u)
        r=target[inds]-pred
        base=(r*r).sum(1)
        jac=np.stack([(eval_p(u+eps)-pred)/h for eps,h in zip(diff,scales)],axis=2)
        jt=jac.swapaxes(1,2)
        f=jt @ jac
        rhs=jt @ r[:,:,None]
        step=np.linalg.solve(f,rhs)[:,:,0]
        if n==5:
            edge=u[:,1]+step[:,1]<-3
            if np.any(edge):
                s=step[edge]
                s[:,1]=-3-u[edge,1]
                ids=[0,2,3,4]
                rhs2=rhs[edge][:,ids,:]-f[edge][:,ids,1:2]*s[:,1,None,None]
                s[:,ids]=np.linalg.solve(f[edge][:,ids][:,:,ids],rhs2)[:,:,0]
                step[edge]=s
        direction=np.zeros_like(u)
        direction[:,cols]=step
        # Only accept feasible, descending steps. The CMB acoustic scale is stiff.
        best=base.copy()
        pending=np.arange(len(u))
        for _ in range(15):
            x=u[pending]+direction[pending]
            valid=np.all((x>=lo)&(x<=hi),axis=1)&(x[:,0]+x[:,1]<0)
            score=np.full(len(x),np.inf)
            if np.any(valid):
                score[valid]=((target[inds[pending[valid]]]-eval_p(x[valid]))**2).sum(1)
            ok=score<=base[pending]+1.e-12
            accepted=pending[ok]
            best[accepted]=score[ok]
            p[inds[accepted]]=x[ok]
            pending=pending[~ok]
            if not len(pending):
                break
            direction[pending]*=.5
        out[inds]=best
        inds=inds[base-best>1e-9]
    return out,p

def independent_simulation(model,fids,res,c,r):
    # Generate all noise afresh. Use no saved estimates to start the fits.
    groups=[[]]+[[0]]+[[j,j+1] for j in range(1,13,2)]
    observed=profile(model,model.observed(),fids['HA'])[0]-profile(
        model,model.observed(),fids['HA'],[3,4])[0]
    for fid in ('HA','HArest','H0'):
        p0=fids[fid]
        name=c+'_'+fid
        n,k,l,_=COUNTS[name]
        raw=read(res/'mocks'/('DR2_'+name+'.json'))['mocks']
        full=model.draw(p0,n)
        expected=np.array([[m['full']['dchi2']]+[m['loo'][b]['dchi2'] for b in BINS] for m in raw])
        def one(y,start,drop):
            a,_=solve_group(model,y,np.array(REF),[2,3,4],drop)
            b,p=solve_group(model,y,start,range(5),drop)
            return a-b,p
        def evaluate(y):
            result=[]
            for part in np.array_split(y,math.ceil(len(y)/125)):
                d,p=one(part,p0,[])
                arr=[d]
                for drop in groups[1:]:
                    arr.append(one(part,p,drop)[0])
                result.append(np.stack(arr,axis=1))
            return np.vstack(result)
        calc=evaluate(full)
        dif=abs(calc-expected)
        s=calc[:,:1]-calc[:,1:]
        change=abs(s-(expected[:,:1]-expected[:,1:]))
        hits=[int(np.sum(val>=observed)) for val in [s[:,2],s.max(1)]]
        for idx in np.flatnonzero((s[:,2]>=observed)!=(
                expected[:,0]-expected[:,3]>=r['loo']['LRG2']['S1'])):
            print(f"{name} changed bin classification at i={idx}, old/new margins "
                  f"{expected[idx,0]-expected[idx,3]-r['loo']['LRG2']['S1']:+.9f} / "
                  f"{s[idx,2]-observed:+.9f}")
        print(f"{name} new fits n={n}, threshold={observed:.7f}, bin/max={hits}, "
              f"archived={[k,l]}, |Delta error| max={dif.max():.7g} "
              f"|S1 error| median/p99/max={np.quantile(change,[.5,.99,1])}")
        require(np.max(change)<.06 and np.quantile(change,.99)<.005,name+' refit differences')
        require(max(abs(hits[0]-k),abs(hits[1]-l))<=2,name+' simulated tails')
        if c=='C1' and fid in ('HA','H0'):
            if fid=='HA':
                threshold=np.quantile(s[:,2],.95)
            for offset in ([0,-1,-2,-3,2] if fid=='HA' else [-2]):
                # The same one-sided screen, also tried on the competing LCDM baseline.
                x=full[:300].copy()
                m,h=x[:,3],x[:,4]
                C=model.V[3:5,3:5]
                frac=np.sqrt(4*C[0,0]/m**2+C[1,1]/h**2+4*C[0,1]/m/h)/3
                x[:,3:5]*=1+offset*frac[:,None]
                alt=one(x,p0,[])[0]-calc[:300,3]
                count=int((alt>=threshold).sum())
                print(f"{name} shift {offset:+} above independent HA q95={threshold:.6f}: "
                      f"{count}/300, median={np.median(alt):.6f}")
                if fid=='HA':
                    require(abs(count-POW[f'{offset:+}'])<=1,'paired shift')
    print('PASS independent simulated fits',c)


def fixed_check(base):
    """Separate BAO-only background check. Radiation densities are held at CAMB values."""
    from scipy.optimize import least_squares
    u=base.u[:37]
    a=base.a[:37]
    z=base.z
    def vector(x):
        w,v,om,hr=x
        h=.6766 if hr==0 else .68
        rd=147.05 if hr==0 else hr/h
        t=h*h*om-.00064489937542
        de=h*h-base.rad[-1]-t
        f=C100*a/np.sqrt(base.rad[:37]+a*t+de*np.exp((3*w-1)*u+3*v*(u+a-1)))
        m=f[:24]@base.int_matrix/rd
        dh=f[24:]/(1+z)/rd
        out=np.where(np.array(base.obs)=='DH',dh,m)
        out[0]=dv(z[0],m[0],dh[0])
        return out
    def resid(x):
        return base.W@(vector(x)-base.y)
    def run(drop,mode):
        keep=np.delete(np.arange(13),drop)
        def optim(x):
            return resid(x)[keep]
        if mode=='fixed':
            f=lambda w: np.r_[w,.3111,0.]
            null=f([-1.,0.])
            sol=least_squares(lambda w:optim(f(w)),[-.8,-.5])
            best=f(sol.x)
        else:
            null=np.r_[[-1.,0.],least_squares(lambda p:optim(np.r_[[-1.,0.],p]),[.3,100.]).x]
            best=least_squares(optim,[-.6,-1.2,.33,98.],
                               bounds=([-3,-3,.05,60],[1,2,.9,140]),x_scale='jac').x
        return np.sum(optim(null)**2)-np.sum(optim(best)**2),null,best
    d,_,_=run([],'free')
    drop=d-run([3,4],'free')[0]
    print('DR2 BAO alone independent Delta and LRG2 drop',d,drop)
    near(d,4.663682,'BAO Delta',.005)
    near(drop,2.801010,'BAO deletion',.005)
    d,null,best=run([],'fixed')
    E=[]
    for block in [[0]]+[[j,j+1] for j in range(1,13,2)]:
        dk,_,p=run(block,'fixed')
        E.append(math.exp(.5*np.sum((resid(null)**2-resid(p)**2)[block])))
        if block==[3,4]:
            near(d-dk,8.824649,'fixed drop',.005)
    q=E[2]/sum(E)
    print('independent fixed fit',best[:2],'Delta, E_LRG2, share',d,E[2],q)
    near(d,16.893609,'fixed Delta',.005)
    near(q,.786909,'fixed E fraction',.0005)
    require(abs(q-8.824649/d)>.2,'statistics must be distinguishable')

def sensitivity_checks(data,real,dr1,dr2,grid):
    for c in ('C1','C2','C3','C4','C5'):
        sn=None if c=='C1' else sn_basis(data,c)
        for rel,bao in [('DR1',dr1),('DR2',dr2)]:
            if rel=='DR2' and c in OBS:
                continue
            model=Distances(bao,grid,sn)
            y=model.observed()
            d,p,*_=profile(model,y,[-.7,-1.,.0222,.142,.66])
            s=d-profile(model,y,p,[3,4])[0]
            a=model.native(p[None,:])[0]
            g=profile(model,a,p,asimov=True)-profile(model,a,p,[3,4],asimov=True)
            r=real[rel][c]
            print(rel,c,'independent full, LRG2, noise-free',d,s,g)
            matrix_check([d,s,g],[r['full']['dchi2'],r['loo']['LRG2']['S1'],
                                   r['asimov']['HA']['S1']['LRG2']],rel+' '+c,.015)

def checks(root):
    global np
    import numpy as np
    import scipy
    print("NumPy",np.__version__,"SciPy",scipy.__version__)
    res=root/'results'
    real=read(res/'realdata.json')
    archive_audit(res,real)
    mock_audit(res,real,read(res/'mock_tests.json'))
    if not external_inputs(root):
        print('SKIP physical refits (only manifests present)')
        return
    import camb
    print("CAMB",camb.__version__,"independent quadrature, fresh grid, new optimizers")
    dr,variants,dr1=block_data(root/'data',res)
    grid=early_grid()
    sensitivity_checks(root/'data',real,dr1,dr,grid)
    for c in ['C1','C2']:
        r=real['DR2'][c]
        model=Distances(dr,grid,sn_basis(root/'data') if c=='C2' else None)
        if c=='C1':
            fixed_check(model)
        fids=physical_checks(model,c,r,res,variants)
        independent_simulation(model,fids,res,c,r)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path,help='root of the pinned materials repository')
    parser.add_argument('--mutate',choices=MUTATIONS,help='apply a single mutation, expect exit status 1')
    args=parser.parse_args()
    if args.mutate:
        reported_checks(args.mutate,False)
        return
    reported_checks()
    for name in MUTATIONS:
        must_fail(name,lambda: reported_checks(name,False))
    if args.pinned_dir:
        checks(args.pinned_dir)
    else:
        print('Standard-library mode only. Supply --pinned-dir for the archive and input checks.')
    print("PASS all requested verification checks, all negative controls rejected")

if __name__=='__main__':
    try:
        main()
    except Mismatch as e:
        print("FAIL",e)
        raise SystemExit(1)

