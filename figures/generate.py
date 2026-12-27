"""Regenerate all figure tables using only the Python standard library."""
from math import sqrt,sin,cos,exp,log,pi,fsum
from pathlib import Path
root=Path(__file__).resolve().parent
def table(name,cols,rows):
    with (root/name).open('w',encoding='ascii') as stream:
        print(cols,file=stream)
        for row in rows:
            print(*(format(x,'.13g') for x in row),file=stream)
def simpson(f,n):
    return fsum((1 if i in (0,n) else 2 if i%2==0 else 4)*f(i/n)
                for i in range(n+1))/(3*n)
def density(t,a,n):
    # u=t^(1/3)*v^4/2 resolves the left endpoint
    b=t**(1/3)/2
    return b*simpson(lambda v:4*v**3*((b*v**4)**2+(t*(1-v**12))**2)**(a/2),n)
rows=[]
err=0
for i in range(141):
    t=10**(-2-i/20)
    row=[t]
    for a in (.25,.5,1.):
        exact=density(t,a,2048)
        err=max(err,abs(density(t,a,1024)/exact-1))
        row.append(exact/t**a)
    rows.append(row)
table('cap.dat','p low equal high',rows)
print('maximum relative grid difference (1024 vs 2048)',err)
assert err<1.e-8
def profile(w,lam):
    def v(w):
        l,h=w/3-1,w/3+1
        for _ in range(60):
            m=(l+h)/2
            if 3*m+log(1+.25*sin(m))<w: l=m
            else: h=m
        return (l+h)/2
    C=1/(3*sqrt(2))
    def prim(w):
        u=v(w)
        k=4.5
        return C*exp(k*u-1.5*w)*(3/k+.25*((3*k+1)*sin(u)+(k-3)*cos(u))/(k*k+1))
    if lam==1:return C/sqrt(1+.25*sin(v(w)))
    return (prim(w)-(lam**1.5*prim(w+log(lam)) if lam else 0))/(1-lam)
table('period.dat','phase anchored half thin',([i/160]+[profile(-6*pi*i/160,l) for l in (0,.5,1)] for i in range(321)))
table('logarithm.dat','logp full lead',([x,2*x/15+16/15-8*2**1.25*exp(-x/4)/15,2*x/15] for x in (4+i/5 for i in range(181))))
print('phase periodicity error',max(abs(profile(w,l)-profile(w-6*pi,l)) for w in range(-16,0) for l in (0,.5,1)))

