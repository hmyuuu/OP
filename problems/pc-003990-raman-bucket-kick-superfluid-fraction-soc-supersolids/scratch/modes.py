"""Linear-response kick dynamics in the unit cell (exact mode sum of the linearized GP equation).
a' = L_- b , b' = -L_+ a - kappa*hq/2 , P(t)/(N kappa) = 1 + hq.a/kappa.
Prints the lowest mode frequencies, their f-sum weights w_n, and window-averaged plateaus."""
import numpy as np
from gpstatic import *
Om=2*np.sqrt(.08); Gd=.2; Gs=.01; k=solve(Om,Gd,Gs)[2]
def modes(V0,phase=1):
    y,mu,_=solve(Om,Gd,Gs,V0,k,phase)
    Lp=hess(y,0,k,Om,Gd,Gs,V0,mu)/2; Lm=h0(0,k,Om,V0)+meanfield(y,Gd,Gs)-mu*I
    for m in T:                                          # sine components of the density (imaginary b)
        aa=(T[m]-T[m].T)/2@y; bb=Z@aa; Lm=Lm+2*Gd*np.outer(aa,aa)+2*Gs*np.outer(bb,bb)
    hq=2*(pdiag*k-sdiag)*y
    ev,U=np.linalg.eigh(Lm); ev=np.where(abs(ev)<1e-10,0,ev)
    S=U@np.diag(np.sqrt(np.maximum(ev,0)))@U.T          # L_- = S^2 (>=0)
    om2,W=np.linalg.eigh(S@Lp@S); c=W.T@(S@hq)          # a = S W x ; x_n''=-om_n^2 x_n - c_n kappa/2
    keep=om2>1e-10; om=np.sqrt(om2[keep]); w=c[keep]**2/(2*om2[keep]); zero=(~keep, c[~keep])
    return ev.min(),om,w,abs(zero[1]).max(),om2.min()
def avg(om,w,a,b): return 1-w.sum()+np.sum(w*(np.sin(om*b)-np.sin(om*a))/(om*(b-a)))
if __name__=='__main__':
    for V0 in [0,.003,.01,.02]:
        lm,om,w,z,o2=modes(V0); i=np.argsort(om)[:3]
        print('V0=-%.3f fL(V0)=1-sum w=%.6f  om=%s w=%s  window[20,400]=%.5f [20,4000]=%.5f [20,12000]=%.5f [20,40000]=%.5f  (L- min %.1e, zero-mode overlap %.1e, om2min %.1e)'%(V0,1-w.sum(),np.round(om[i],5),np.round(w[i],5),avg(om,w,20,400),avg(om,w,20,4000),avg(om,w,20,12000),avg(om,w,20,40000),lm,z,o2))
