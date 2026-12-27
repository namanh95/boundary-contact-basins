"""Independent shell quadrature, d=1, j=3, alpha=1/2. Geometry only.
The zero-epsilon geometric approximation is justified in the article.
Requires numpy. No time integration or interval certification.
"""
import numpy as np
from fractions import Fraction as Q
def check(ok):
    if not ok:
        raise ArithmeticError("check failed")
# rational margins for the hyperbolic control
check(145**3 < 2200**2)
check(Q(11,10)**2 > (1+Q(16,10000))**3)
check(Q(99,100)*(Q(1,2000)-Q(101,100)*Q(1,10**6))*Q(17,100)>Q(2,10**6))
check(Q(3,10)+Q(4,100)<Q(99,100)*Q(38,100))
def integrate(n):
    nodes,weights=np.polynomial.legendre.leggauss(n)
    u=(nodes+1)/2
    w=weights/2
    K=.5*np.dot(w,(1+36*u**4)**(-.25))
    C=1/(3*np.sqrt(2))
    def density(t):
        t=t[:,None]
        upper=.5*(1-t)**(1/3)
        a=upper*u
        lo=np.zeros_like(a)
        hi=np.ones_like(a)
        for _ in range(55):
            b=(lo+hi)/2
            v=a+b*t
            sign=b+24*v*v*(8*b*(v*v+v*a+a*a)-1)
            hi=np.where(sign>0,b,hi)
            lo=np.where(sign>0,lo,b)
        residual=1-8*b*(v*v+v*a+a*a)
        interior=upper[:,0]*np.dot((b*b+residual**2)**.25,w)
        length=.5*t**(1/3)
        ext=np.dot(4*u**3*((length*u**4)**2+(t*(1-u**12))**2)**.25,w)
        return interior+length[:,0]*ext/np.sqrt(t[:,0])
    values=[]
    for p in [1.e-3,1.e-5,1.e-7]:
        for gap in [1.,.5,p]:
            z=1-gap+gap*u**6
            y=np.dot(6*u**5*np.sqrt(z)*density(p*z),w)
            r=np.sqrt(1-gap)
            asym=(K+C)*2/3*(1+r+r*r)/(1+r)
            values.append((p,gap,y,asym,abs(y/asym-1)))
    return K,np.array(values)
k0,v0=integrate(80)
k,v=integrate(160)
print("K",k,"grid difference",abs(k-k0))
print("p gap_over_p normalized_full_mass leading_prediction relative_error")
for row in v:
    print(*(format(x,'.11g') for x in row))
err=np.max(abs(v[:,2]-v0[:,2]))
print("Max absolute change in quotient, 80 to 160 nodes",err)
check(err<1.e-7)
check(np.all(v[-3:,4]<1.e-5))


