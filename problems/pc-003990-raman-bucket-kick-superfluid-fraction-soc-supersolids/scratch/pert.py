"""Symbolic (sympy) derivation of the Theorem 3 coefficients, by two independent routes to Gamma and b_pi."""
import sympy as sp
Gd,Gs=sp.symbols('G_d G_s',positive=True); t=sp.symbols('t')
def ser(dq,ds,dk,doppler):
    """t^1 and t^2 coefficients of min_y Q/Om^2 along q=dq t, s=ds t, k=1+dk t. doppler=True: s means pi and the
    constraint <P_rot>/N-q=pi is kept in full; this shifts D by -4 Gs pi diag(-1,1,1,-1) (proof.md Sec. 5.2)."""
    q=dq*t; s=ds*t; k=1+dk*t
    A=sp.series(sp.sqrt((1+s)/2),t,0,3).removeO(); B=sp.series(sp.sqrt((1-s)/2),t,0,3).removeO()
    u=sp.Matrix([A,A,B,B]); v=sp.Matrix([A,A,-B,-B]); b=sp.Matrix([B,0,A,0])
    H=2*sp.diag(2*k*(1-q),2*k*(q+2*k-1),2*k*(q+1),2*k*(2*k-1-q))+2*Gd*u*u.T+2*Gs*v*v.T
    if doppler: H=H-4*Gs*s*sp.diag(-1,1,1,-1)
    Hi=sp.simplify(H.subs(t,0).inv()); H1=H.diff(t).subs(t,0); H2=H.diff(t,2).subs(t,0)/2
    b0,b1,b2=b.subs(t,0),b.diff(t).subs(t,0),b.diff(t,2).subs(t,0)/2
    I1=-Hi*H1*Hi; I2=-Hi*H2*Hi+Hi*H1*Hi*H1*Hi
    c1=2*b1.T*Hi*b0+b0.T*I1*b0; c2=b1.T*Hi*b1+2*b2.T*Hi*b0+2*b1.T*I1*b0+b0.T*I2*b0
    return [sp.factor(sp.simplify(-x[0]/2)) for x in (c1,c2)]
D=ser(0,0,1,False)[0]; qq=ser(1,0,0,False)[1]; a=sp.factor(-8*qq)
ss=ser(0,1,0,False)[1]; gam=sp.factor(4*(ser(1,1,0,False)[1]-qq-ss-D)); b=sp.factor(-8*ss)
pp=ser(0,1,0,True)[1]; Gam=sp.factor(4*(ser(1,1,0,True)[1]-qq-pp-D)); bpi=sp.factor(-4*(2*pp+2*Gs*D))
for n,x in [('a',a),('b',b),('gamma (= e_qs/w^2)',gam),('Gamma (= R/w^2)',Gam),('b_pi',bpi)]: print(n,'=',x)
print('Gamma-(gamma+a Gs) =',sp.simplify(Gam-gam-a*Gs)); print('b_pi-(b+2 gamma Gs+a Gs^2) =',sp.simplify(bpi-b-2*gam*Gs-a*Gs**2))
v={Gd:sp.Rational(3,5),Gs:sp.Rational(4,25)}; print('Gamma/gamma at (3/5,4/25) =',(Gam/gam).subs(v),'=',float((Gam/gam).subs(v)))
