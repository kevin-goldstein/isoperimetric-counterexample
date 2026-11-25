#!/usr/bin/env python3
"""Exact rational interval checks for the two finite examples.

Python standard library only. The algebraic coupling of example A is
enclosed using integer fifth-power comparisons for 2**(1/5). Floating
point arithmetic is not used in any assertion.
"""
from fractions import Fraction as F


class I:
    def __init__(self,lo,hi=None):
        self.lo=F(lo);self.hi=F(lo if hi is None else hi)
        assert self.lo<=self.hi
    @staticmethod
    def cast(x):return x if isinstance(x,I) else I(x)
    def __add__(self,x):
        x=I.cast(x);return I(self.lo+x.lo,self.hi+x.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,x):return self+-I.cast(x)
    def __rsub__(self,x):return I.cast(x)+-self
    def __mul__(self,x):
        x=I.cast(x);p=[a*b for a in [self.lo,self.hi] for b in [x.lo,x.hi]]
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I.cast(x);assert x.lo*x.hi>0
        return self*I(1/x.hi,1/x.lo)
    def __rtruediv__(self,x):return I.cast(x)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        out=I(1)
        for _ in range(n):out=out*self
        return out


def add(*ps):
    out=[I(0) for _ in range(max(map(len,ps)))]
    for p in ps:
        for j,c in enumerate(p):out[j]=out[j]+c
    return out


def mul(p,q):
    out=[I(0) for _ in range(len(p)+len(q)-1)]
    for j,c in enumerate(p):
        for k,d in enumerate(q):out[j+k]=out[j+k]+c*d
    return out


def scale(p,c):return [c*x for x in p]


def certify(a,q,g,kind):
    a,q,g=map(I.cast,[a,q,g]);b=1+a*a;X=1-a*a*g*g
    m=((1+g*g)*b**3+q*g*g*(2+3*a*a)-2*q*g*a**3+q*q*g*g)/2
    D=b**3+q*(1-a**3*g)
    mass=(6*m/X-m+5*q/2+3*q/2*(4-X-2*(1+2*a**3*g**3)/X))/(8*X**3)
    spin=(a*(m+q/2)-q*g*a*a*(1+a*g)**2/2)/(4*X**4)
    entropy=D/(4*X**3)
    temperature=(3*(1+g*g)*b*b-b**3+2*q*(g*g+g*a**3)-q*q*g*g)/(2*D)
    z=a*a;t=a*g
    W=((1+z)**6*(5+3*z-2*t*t)
       +q*(1+z)**3*(1-z*t)*(11+9*z-2*t*t)
       +q*q*(-z*t**3+t*t*(9*z**3+15*z*z+6*z+2)-11*t*z*(z+1)+9*z+7-z*z/t)
       +q**3*(1+2*t*t-3*z*t**3))
    volume=W/(30*X**4*D)
    R30=(6*volume)**5/(4*entropy)**6
    u=2*spin*spin/(mass*volume)
    ratio5=R30*(1-u)**2*(1+2*u/3)**3
    assert m.lo>0 and X.lo>0 and D.lo>0 and mass.lo>0 and temperature.lo>0 and volume.lo>0
    assert u.lo>0 and u.hi<1 and ratio5.hi<1
    if kind=='A':assert R30.hi<1
    else:assert R30.lo>1
    bb=[b,I(1)];bb2=mul(bb,bb);bb3=mul(bb2,bb)
    radial=add(mul([1+g*g,g*g],bb3),scale(mul([I(1),I(1)],[2+3*a*a,I(2)]),q*g*g),[-2*q*g*a**3+q*q*g*g],[-2*m,-2*m])
    dp=add(bb3,[q*(1-a**3*g),q])
    angular=add(mul(dp,dp),scale(mul(bb2,radial),-a*a))
    # The radial constant vanishes identically by the horizon equation.
    # The interval must contain zero; the remaining coefficients are positive.
    assert radial[0].lo<=0<=radial[0].hi
    assert all(c.lo>0 for c in radial[1:]+angular)
    if kind=='A':
        fb=[F(2),F(3),F(1),F(6,10**9)]
        nb=list(map(F,[4,16,28,28,17,6]))+[F(99,100)]
    else:
        fb=[F(4),F(6),F(1),F(1,10**8)]
        nb=list(map(F,[64,176,200,128,50,10]))+[F(99,100)]
    assert all(c.lo>=l for c,l in zip(radial[1:],fb))
    assert all(c.lo>l for c,l in zip(angular,nb))
    print(kind+': exact interval checks passed (T,V,regular exterior,0<u<1,intermediate violation; RII '+('violated' if kind=='A' else 'satisfied')+').')
    print('  F coefficient lower bounds:',*[str(v) for v in fb])
    print('  N coefficient lower bounds:',*[str(v) for v in nb])


def main():
    # 2**(1/5) lies between these consecutive rationals; prove with integers.
    denominator=10**35
    numerator=114869835499703500679862694677792758
    assert numerator**5 < 2*denominator**5 < (numerator+1)**5
    fifthroot=I(F(numerator,denominator),F(numerator+1,denominator))
    gA=1/(1000*(24-10*fifthroot))
    certify(F(1,10),F(1),gA,'A')
    certify(F(1),F(1,100),F(1,10000),'B')


if __name__=='__main__':main()
