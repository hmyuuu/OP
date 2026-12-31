import sympy as sp
Gd,Gs,Om=sp.symbols('G_d G_s Omega',positive=True)
t=sp.symbols('t')  # bookkeeping
def coeffs(dq,ds,dk):
    # returns e(q,s,k) along a line q=dq*t, s=ds*t, k=1+dk*t, Qmin/Om^2 series to t^2
    q=dq*t; s=ds*t; k=1+dk*t
    A=sp.series(sp.sqrt((1+s)/2),t,0,3).removeO(); B=sp.series(sp.sqrt((1-s)/2),t,0,3).removeO()
    ka=2*k*(1-q); kz=2*k*(q+2*k-1); kb=2*k*(q+1); kw=2*k*(2*k-1-q)
    # y=(al,z,be,w); n1=A(al+z)+B(be+w), s1=A(al+z)-B(be+w)
    u=sp.Matrix([A,A,B,B]); v=sp.Matrix([A,A,-B,-B])
    H=2*sp.diag(ka,kz,kb,kw)+2*Gd*u*u.T+2*Gs*v*v.T
    b=sp.Matrix([B,0,A,0])  # times Om
    H0=H.subs(t,0); H0i=sp.simplify(H0.inv())
    H1=H.diff(t).subs(t,0); H2=H.diff(t,2).subs(t,0)/2
    b0=b.subs(t,0); b1=b.diff(t).subs(t,0); b2=b.diff(t,2).subs(t,0)/2
    # f(t)= -1/2 b^T H^{-1} b ; expand
    Hi1=-H0i*H1*H0i
    Hi2=-H0i*H2*H0i+H0i*H1*H0i*H1*H0i
    c0=b0.T*H0i*b0
    c1=2*b1.T*H0i*b0+b0.T*Hi1*b0
    c2=b1.T*H0i*b1+2*b2.T*H0i*b0+2*b1.T*Hi1*b0+b0.T*Hi2*b0
    return [sp.factor(sp.simplify(-x[0]/2)) for x in (c0,c1,c2)]
c0,_,qq=coeffs(1,0,0); print('Q0',c0); print('Qqq/2',qq)
_,_,ss=coeffs(0,1,0); print('Qss/2',ss)
_,_,pp=coeffs(1,1,0); Qqs=sp.factor(sp.simplify(pp-qq-ss)); print('Qqs',Qqs)
_,Dk,_=coeffs(0,0,1); print('D=dQ/dk',Dk)
Qqq=2*qq; Qss=2*ss
Gam=sp.factor(sp.simplify(Qqs-Dk)); print('Gamma2',Gam)
print('chi check', sp.simplify(-Qss - Gd*(1+Gd+Gs)/(8*(1+Gd)**2*(1+Gs))))
