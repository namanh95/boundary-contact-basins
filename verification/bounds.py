"""Rational checks accompanying manuscript.tex. No third-party packages."""
from fractions import Fraction as Q
from math import comb, factorial
def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")
eps=Q(1,10**666)
p0=Q(1,100)
z=4*p0+24*p0**3
check(z<1 and (z/(p0*(1-z*z)))**2<18)
check(p0+z/4<Q(21,1000))
check(Q(1,4)+Q(21,1000)<Q(3,10))
check(1-Q(3,10)-Q(101,100)*Q(47,100)>0)
check(Q(3,10)+Q(4,100)-Q(99,100)*Q(38,100)<0)
check(4*3+24*3**3==660)
check(3**1320<10**660)
mu=Q(1,10**660)
check(Q(99,100)*(mu-Q(101,100)*eps)>mu/3)
check(6*Q(4,100)==Q(24,100))
check(Q(24,100)*mu/3>2*eps)
print("Root interval, inward and derivative margins passed.")
for j in (3,5,7,9):
    for d in range(1,9):
        alpha=Q(j*(d-1)+1,j-1)
        nu=(1+alpha)/j
        check(d-1+nu==alpha)
        beta=sum((-1)**i*comb(d-1,i)/(nu+i) for i in range(d))
        B=Q(1)
        for i in range(1,d):
            B/=nu+i
        check(beta/factorial(d-1)==B/nu)
print("32 rational threshold and moment identities passed.")
correction=Q(16,3)*sum(Q((-1)**i*comb(3,i),1+3*i) for i in range(4))
check(correction==Q(108,35)<Q(16,3))
check(4*(Q(1,2)**3/3-8*Q(1,2)**6/6)==Q(1,12))
print("Critical density coefficient 1/12, upper correction",correction)
def display(x,upper):
    scale=10**18
    k=(x.numerator*scale+(x.denominator-1 if upper else 0))//x.denominator
    if upper:
        check(Q(k-1,scale)<x<=Q(k,scale))
    else:
        check(Q(k,scale)<=x<Q(k+1,scale))
    return f"{k//scale}.{k%scale:018d}"
print("p, pair, outward lower and upper bounds on I / ((p-q) p^2), limit")
for n in (4,8,12,16):
    root=Q(1,2**n)
    p=root**3
    for q,target in [(Q(0),Q(1,36)),(p-p*p,Q(1,12))]:
        ratio=q/p
        J=(1+ratio+ratio**2)/3
        check(J==(p**3-q**3)/(3*(p-q)*p**2))
        lo=J/(12*(1+eps*root/2)**2)
        hi=J/12+correction*root**4
        check(lo<=J/12<=hi<J/12+Q(16,3)*root**4)
        check(max(abs(lo-target),abs(hi-target))<=p/12+4*root**4)
        print("2^-%d"%(3*n),"thin" if q else "anchored",
              display(lo,False),display(hi,True),target)
print("All checks passed.")

