import numpy as np
from scipy.optimize import minimize
P=9
ps=np.arange(-P,P+1,2); J=len(ps)
def corr_sq(a,b):  # sum_m (sum_j a_j b_{j+m})^2
    c=np.correlate(a,b,'full'); return np.dot(c,c)
def energy(y,q,k,Om,Gd,Gs):
    u=y[:J]; d=y[J:]
    kin=0.5*np.sum((q+ps*k-1)**2*u**2+(q+ps*k+1)**2*d**2)
    ram=Om*np.dot(u,d)
    nn=u+0j; # densities fourier
    cu=np.correlate(u,u,'full'); cd=np.correlate(d,d,'full')
    n=cu+cd; s=cu-cd
    return kin+ram+0.5*Gd*np.dot(n,n)+0.5*Gs*np.dot(s,s)
def grad(f,x,h=1e-6):
    g=np.zeros_like(x)
    for i in range(len(x)):
        e=np.zeros_like(x); e[i]=h; g[i]=(f(x+e)-f(x-e))/(2*h)
    return g
def gs(q,k,Om,Gd,Gs,y0=None):
    f=lambda y: energy(y/np.linalg.norm(y),q,k,Om,Gd,Gs)
    if y0 is None:
        y0=np.zeros(2*J); y0[list(ps).index(1)]=0.7; y0[J+list(ps).index(-1)]=0.7
        y0[J+list(ps).index(1)]=-0.05; y0[list(ps).index(-1)]=-0.05
    r=minimize(f,y0,method='BFGS',options={'gtol':1e-13,'maxiter':20000})
    return r.x/np.linalg.norm(r.x), r.fun
def fsL(Om,Gd,Gs,h=2e-3):
    # optimise k at q=0, then second difference in q at locked k
    from scipy.optimize import minimize_scalar
    kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-10}).x
    y0,e0=gs(0,kk,Om,Gd,Gs)
    ep=gs(h,kk,Om,Gd,Gs,y0)[1]; em=gs(-h,kk,Om,Gd,Gs,y0)[1]
    return (ep+em-2*e0)/h**2, kk
def theory(Om,Gd,Gs):
    """Eq. (5) of proof.md (corrected): f_pi, f_L, R, m*mu_c."""
    w2=Om**2/4; D=2*(1+Gd)**2*(1+Gs)
    a=(Gd**2+2*Gd+Gs+2)/D; b=Gd*(1+Gd+Gs)/D; g=Gd*(1-Gd*Gs)/D
    Gam=g+a*Gs; bpi=b+2*g*Gs+a*Gs**2
    R=Gam*w2; m=Gs-bpi*w2
    return 1-a*w2, 1-a*w2-R*R/m, R, m
if __name__=="__main__":
 for Om,Gd,Gs in [(0.1,0.6,0.004),(0.1,0.6,0.002),(0.06,0.5,0.0008),(0.06,0.5,0.0004)]:
  fL,kk=fsL(Om,Gd,Gs)
  tp,tL,_,_=theory(Om,Gd,Gs)
  print(Om,Gd,Gs,'num fL=%.6f'%fL,'theory fpi=%.6f fL=%.6f'%(tp,tL),'1-fnum=%.3e 1-fpi=%.3e 1-fL=%.3e'%(1-fL,1-tp,1-tL))
