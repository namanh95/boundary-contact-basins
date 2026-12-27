"""Independent arithmetic and quadrature checks. Standard Python 3 only.
No integration of the singular ODE. All decimal diagnostics concern profiles.
"""
from fractions import Fraction as Q
from math import exp, log, sqrt, sin, cos, pi, fsum
def check(b):
    if not b:
        raise ArithmeticError('check failed')
eps=Q(1,10**666)
check(Q(2,15)*Q(2,3)==Q(4,45))
check(Q(2,15)*Q(4,9)+Q(16,15)*Q(2,3)==Q(104,135))
check(Q(8,15)*Q(4,7)==Q(32,105))
check((Q(1,4)-Q(2,7)+Q(1,10))/2==Q(9,280))
check(3**1320<10**660)
check(Q(99,100)*(Q(1,10**660)-Q(101,100)*eps)>Q(1,3*10**660))
check(Q(36,100)*Q(1,3*10**660)>2*eps)
check(Q(3,10)+Q(4,100)<Q(99,100)*Q(38,100))
check(Q(3,10)**3<Q(4,100)/Q(5,4))
s=Q(1,100)
u=4*s+24*s**3
check((u/(s*(1-u*u)))**2<18)
print("Exact coefficient, sign and root interval checks passed.")
def simpson(f,a,b,n=4000):
    h=(b-a)/n
    return h/3*fsum((1 if i in (0,n) else 4 if i%2 else 2)*f(a+i*h)
                     for i in range(n+1))
def reverse(t):
    # At fixed x, integrate sqrt(min(x,z)) over 0<z<min(1,sqrt(t/x^3)).
    # Use the exact primitive for 0<x<t^(1/3), then log x quadrature.
    s=t**(1/3)
    def inner(v):
        x=exp(v)
        z=min(1,sqrt(t/x**3))
        return x*((2/3)*min(x,z)**1.5+max(0,z-x)*sqrt(x))
    return (2/3*s**1.5-2/15*s**2.5+
            simpson(inner,log(t)/3,log(t)/5)+simpson(inner,log(t)/5,log(.5)))
print("Reverse integration: t, exact formula, quadrature, relative error")
for n in [6,12,24,48,96]:
    t=2.**(-n)
    pred=sqrt(t)*(2/15*log(1/t)+16/15)-8/15*2**1.25*t**.75
    val=reverse(t)
    print(t,pred,val,abs(val/pred-1))
    check(abs(val/pred-1)<2e-10)
# Phase averages of B only. The additive K*J is independent of phase.
C=1/(3*sqrt(2))
def T(v): return 3*v+log(1+.25*sin(v))
def V(w):
    lo,hi=w/3-1,w/3+1
    for _ in range(60):
        v=(lo+hi)/2
        if T(v)<w: lo=v
        else: hi=v
    return (lo+hi)/2
def B(w): return C/sqrt(1+.25*sin(V(w)))
def phase(w,l):
    if l==1: return B(w)
    # u=z^4 regularizes the small-u endpoint.
    return simpson(lambda z: 4*z**5*B(w+4*log(z)) if z else 0,l**.25,1)/(1-l)
def primitive(w):
    # Independent calculation of P_0 minus its constant K term.
    # Substitution t=exp(3v) A(v), integrated from -infinity.
    v=V(w)
    k=4.5
    sine=(k*sin(v)-cos(v))/(k*k+1)
    cosine=(k*cos(v)+sin(v))/(k*k+1)
    return C*exp(k*v-1.5*w)*(3/k+.25*(3*sine+cosine))
print("lambda, phase, averaged exterior coefficient, primitive check")
for l in [0,.25,.75,1]:
    values=[]
    for v in [-pi/2,pi/2]:
        w=T(v)
        calc=phase(w,l)
        alt=(C/sqrt(1+.25*sin(v)) if l==1 else
             (primitive(w)-(l**1.5*primitive(w+log(l)) if l else 0))/(1-l))
        check(abs(calc-alt)<1e-10)
        check(abs(B(w)-B(w-6*pi))<1e-12)
        values.append(calc)
        print(l,v,calc,alt)
    check(abs(values[0]-values[1])>1e-6)
print("All checks passed. Numerical comparisons are not interval certificates.")

