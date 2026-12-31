exec(open('mix.py').read().split('# check Cauchy')[0])
import sys
cases=[(1.0,0.0),(1.0,1.0),(1.0,4.0),(0.0,1.0)]
for gam,sig in cases:
    if gam==0:
        nrm=3*math.sqrt(math.pi/2); f=lambda R: R**4*math.exp(-R*R/2)/nrm
    else:
        f=interp(fR_voigt(gam,sig),16/(3*math.pi)*gam)
    tab=table(f,h=0.005,X=25.0)
    for name,mk in (('Lor',lambda k: lor(k/2)),('Gau',lambda k: gau(k/2.3548))):
        lo,hi=0.1,0.6
        for _ in range(9):
            k=(lo+hi)/2; K=mk(k); s=solve(tab,K); Ks=lambda x: s*K(s*x)
            C=contrast(Ks,tab)[3]
            if C>0.10: lo=k
            else: hi=k
        print('gam=%.1f sig=%.1f %s: scalar kernel FWHM for contrast 0.10 = %.3f MHz (nu-scale %.3f)'%(gam,sig,name,(lo+hi)/2,s)); sys.stdout.flush()
