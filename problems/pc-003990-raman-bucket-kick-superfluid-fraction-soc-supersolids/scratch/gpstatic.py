"""Static GP solver for the Raman stripe phase (truncated Fourier basis, Newton).
Units hbar=m=k_R=1.  Psi = e^{iqx} sum_p (u_p,d_p) e^{ipkx}, p odd, |p|<=P, real amplitudes.
Optional pin  -|V0| cos(2k(x-x_s)), x_s = 0.  phase=+1 puts a density MAXIMUM at x=0 (the
correct pin, attractive at the maximum); phase=-1 puts a density MINIMUM there (the old bug)."""
import numpy as np
P=9; ps=np.arange(-P,P+1,2); J=len(ps); I=np.eye(2*J)
# shift matrices T_m on harmonics: (T_m)_{ij}=1 if p_j-p_i = 2m
T={m:np.kron(np.eye(2),np.eye(J,k=m)) for m in range(-(J-1),J)}
Z=np.kron(np.diag([1.,-1.]),np.eye(J)); X=np.kron(np.array([[0,1.],[1,0]]),np.eye(J))
SN={m:(T[m]+T[m].T)/2 for m in T}; SS={m:Z@SN[m] for m in T}
pdiag=np.concatenate([ps,ps]).astype(float); sdiag=np.diag(Z)
def h0(q,k,Om,V0): 
    return np.diag(.5*(q+pdiag*k-sdiag)**2)+.5*Om*X-abs(V0)*SN[1]
def meanfield(y,Gd,Gs):
    M=0
    for m in SN: M=M+Gd*(y@SN[m]@y)*SN[m]+Gs*(y@SS[m]@y)*SS[m]
    return M
def energy(y,q,k,Om,Gd,Gs,V0=0.):
    return y@h0(q,k,Om,V0)@y+.5*y@meanfield(y,Gd,Gs)@y
def hess(y,q,k,Om,Gd,Gs,V0,mu):
    H=2*h0(q,k,Om,V0)+2*meanfield(y,Gd,Gs)-2*mu*I
    for m in SN:
        a=SN[m]@y; b=SS[m]@y; H=H+4*Gd*np.outer(a,a)+4*Gs*np.outer(b,b)
    return H
def dk(y,q,k): return np.sum(pdiag*(q+pdiag*k-sdiag)*y*y)
def start(phase):
    y=np.zeros(2*J); i=lambda s,p:(0 if s>0 else J)+list(ps).index(p)
    c=.05
    # n_{2k} = 2 (u1 u-1 + d1 d-1); Raman needs u,d of opposite sign -> flip by half a period
    y[i(1,1)]=.7; y[i(-1,-1)]=-.7*phase; y[i(1,-1)]=c; y[i(-1,1)]=-.05
    return y/np.linalg.norm(y)
def solve(Om,Gd,Gs,V0=0.,k=None,phase=1):
    """Newton on (y,mu[,k]); k free if None."""
    y=start(phase); kk=1. if k is None else k; mu=y@(h0(0,kk,Om,V0)+meanfield(y,Gd,Gs))@y
    # homotopy in Om
    for lam in np.linspace(.1,1,10):
      for it in range(60):
        O=lam*Om; V=lam*V0
        g=2*(h0(0,kk,O,V)+meanfield(y,Gd,Gs)-mu*I)@y
        H=hess(y,0,kk,O,Gd,Gs,V,mu); n=2*J
        ext=1 if k is None else 0
        A=np.zeros((n+1+ext,)*2); A[:n,:n]=H; A[:n,n]=A[n,:n]=-2*y
        r=np.concatenate([g,[1-y@y]])
        if ext:
            c=2*pdiag*(pdiag*kk-sdiag)*y; A[:n,n+1]=A[n+1,:n]=c; A[n+1,n+1]=np.sum(pdiag**2*y*y); r=np.append(r,dk(y,0,kk))
        d=np.linalg.solve(A,-r); y=y+d[:n]; mu+=d[n]; 
        if ext: kk+=d[n+1]
        if np.abs(d).max()<1e-14: break
    return y,mu,kk
def response(y,mu,k,Om,Gd,Gs,V0=0.):
    H=hess(y,0,k,Om,Gd,Gs,V0,mu); hq=2*(pdiag*k-sdiag)*y; n=2*J
    def sch(cons):
        c=np.array(cons).T; m=c.shape[1]; A=np.block([[H,-c],[-c.T,np.zeros((m,m))]])
        return A
    A=sch([2*y]); z=np.linalg.solve(A,np.append(-hq,0)); fL=1+hq@z[:n]
    Qm=np.linalg.qr((2*y)[:,None],mode='complete')[0][:,1:]; mineig=np.linalg.eigvalsh(Qm.T@H@Qm).min()
    cp=2*k*pdiag*y; A2=sch([2*y,cp])
    z=np.linalg.solve(A2,np.append(-hq,[0,0])); fpi=1+hq@z[:n]; R=z[n+1]    # multiplier V = R q
    z2=np.linalg.solve(A2,np.concatenate([np.zeros(n),[0,-1.]])); muc=z2[n+1]
    sz=2*sdiag*y@z2[:n]
    dsdel=np.linalg.solve(A,np.append(-sdiag*y,0)) # response to (delta/2) sz: grad = delta*sz y
    chi=-2*(2*sdiag*y@dsdel[:n])   # s = -chi*delta/2
    return dict(fL=fL,fpi=fpi,R=R,muc=muc,chi=chi,mineig=mineig,s_pi=sz)
def coef(Gd,Gs):
    D=2*(1+Gd)**2*(1+Gs)
    return dict(a=(Gd**2+2*Gd+Gs+2)/D,b=Gd*(1+Gd+Gs)/D,gam=Gd*(1-Gd*Gs)/D,
      Gam=(Gd+2*Gd*Gs+2*Gs+Gs**2)/D,
      bpi=(Gd+Gd**2+Gs**3+2*Gs**2+3*Gd*Gs+2*Gd*Gs**2-Gd**2*Gs**2)/D)
def leggett_bound(y,n=4096):
    """Leggett density bound 1/(<n><1/n>) of the GP state."""
    t=np.arange(n)*np.pi/n; f=[sum(y[s*J+j]*np.exp(1j*ps[j]*t) for j in range(J)) for s in (0,1)]
    d=abs(f[0])**2+abs(f[1])**2; return 1/(d.mean()*(1/d).mean())
def leading(Gd,Gs,w2):
    """Eq. (5) of proof.md (corrected): f_pi, f_L, R, m mu_c."""
    c=coef(Gd,Gs); R=c['Gam']*w2; m=Gs-c['bpi']*w2; fp=1-c['a']*w2
    return fp,fp-R*R/m,R,m
if __name__=='__main__':
    print('  w2     Gd   Gs     | GP: fpi     fL       R        m*muc    chi     k1       Leggett | Eq.5: fpi  fL      R        m*muc  | R/(gam w2) R/(Gam w2)')
    for Gd,Gs,w2s in [(.6,.16,[1e-4,1e-3,.01,.05,.1,.2,.25,.3]),(.2,.01,[1e-4,.02,.04,.06,.08]),(.6,.004,[.0025]),(.5,.0004,[.0009])]:
        for w2 in w2s:
            Om=2*w2**.5; y,mu,k=solve(Om,Gd,Gs); r=response(y,mu,k,Om,Gd,Gs); c=coef(Gd,Gs); e=leading(Gd,Gs,w2)
            print('%.4f  %.2f %.4f | %.6f %.6f %.6f %.6f %.4f %.6f %.4f | %.4f %.4f %.6f %.5f | %.4f %.4f'%(w2,Gd,Gs,r['fpi'],r['fL'],r['R'],r['muc'],r['chi'],k,leggett_bound(y),*e,r['R']/c['gam']/w2,r['R']/c['Gam']/w2))
            R,m,x=r['R'],r['muc'],r['chi']
            assert abs(r['fL']-(1+(1-2*R)/m-x))<1e-9 and abs(r['fpi']-(1+(1-R)**2/m-x))<1e-9   # Eq. (2')
    print('\narXiv:2604.01751 Fig. 3 point (hbar Om_R=2E_R, Gdd=1.2E_R, Gss=0.32E_R); published 0.82, 0.42, 24.2')
    src=open(__file__).read()
    for PP in (1,3,5,7,9,11):
        ns={'__name__':'x'}; exec(src.replace('P=9;','P=%d;'%PP,1),ns); y,mu,k=ns['solve'](1.,.6,.16); r=ns['response'](y,mu,k,1.,.6,.16)
        print('|p|<=%2d: rho_s/rho0=f_L=%.5f  rho_fr/rho0=R/(m muc)=%.5f  gamma=1/R=%.3f  nu=f_pi=%.5f  rho_laser/rho0=%.4f'%(PP,r['fL'],r['R']/r['muc'],1/r['R'],r['fpi'],1-r['fL']-r['R']/r['muc']))
