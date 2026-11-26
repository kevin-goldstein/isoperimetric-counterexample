#!/usr/bin/env python3
"""Reproduce the e=0.01 slice containing Appendix B's Example B.

The entire plotted rectangle has T,M,V>0, 0<u<1, R>1 and a regular
causal exterior. These assertions are certified by rational intervals.
Only the intermediate-inequality boundary is traced numerically.
"""
from fractions import Fraction
from pathlib import Path
import csv
import json
import numpy as np
from scipy.optimize import brentq

A_MIN, A_MAX = .85, 1.15
H_MIN, H_MAX = 2e-5, 1e-3
E = .01

class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Fraction(lo)
        self.hi = Fraction(lo if hi is None else hi)
    def __add__(self, other):
        other = other if isinstance(other, Interval) else Interval(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)
    __radd__ = __add__
    def __neg__(self): return Interval(-self.hi,-self.lo)
    def __sub__(self, other):
        return self + (-(other if isinstance(other, Interval) else Interval(other)))
    def __rsub__(self, other): return Interval(other)-self
    def __mul__(self, other):
        other = other if isinstance(other, Interval) else Interval(other)
        v=[self.lo*other.lo,self.lo*other.hi,self.hi*other.lo,self.hi*other.hi]
        return Interval(min(v),max(v))
    __rmul__ = __mul__
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if n==0:return Interval(1)
        if self.lo>=0:return Interval(self.lo**n,self.hi**n)
        v=[self.lo**n,self.hi**n]
        return Interval(0 if n%2==0 else min(v),max(v))
    def __truediv__(self, other):
        other=other if isinstance(other,Interval) else Interval(other)
        assert other.lo>0
        return self*Interval(1/other.hi,1/other.lo)
    def report(self):
        return {'lower_exact':str(self.lo),'upper_exact':str(self.hi),
                'lower_decimal':float(self.lo),'upper_decimal':float(self.hi)}

def convolution(p,q):
    out=[Interval(0) for _ in range(len(p)+len(q)-1)]
    for i,x in enumerate(p):
        for j,y in enumerate(q):out[i+j]=out[i+j]+x*y
    return out

def exact_quantities(a,h,q):
    """Dimensionless expressions, usable with arrays or rational intervals."""
    z=a*a;B=1+z;t=a*h;X=1-t*t;D=B**3+q*(1-z*t)
    m=((1+h*h)*B**3+q*h*h*(2+3*z)-2*q*h*a**3+q*q*h*h)/2
    M=(6*m/X-m+Fraction(5,2)*q+Fraction(3,2)*q*(4-X-2*(1+2*a**3*h**3)/X))/(8*X**3)
    J=(a*(m+q/2)-q*h*a*a*(1+a*h)**2/2)/(4*X**4)
    W=(B**6*(5+3*z-2*t*t)
       +q*B**3*(1-z*t)*(11+9*z-2*t*t)
       +q*q*(-z*t**3+t*t*(9*z**3+15*z*z+6*z+2)-11*t*z*(z+1)+9*z+7-z*z/t)
       +q**3*(1+2*t*t-3*z*t**3))
    v=W/(30*X**4*D)
    u=2*J*J/(M*v)
    R30=W**5/(3125*X**2*D**11)
    gap=R30*(1-u)**2*(1+Fraction(2,3)*u)**3-1
    return {'Xi':X,'D_at_horizon':D,'m':m,'M_over_pi2':M,
            'J_over_pi2':J,'V_over_pi3':v,'u':u,'R30':R30,'gap':gap}

def numeric_quantities(a,h,q=E):
    # Explicit floating constants avoid object arrays from Fraction operations.
    z=a*a;B=1+z;t=a*h;X=1-t*t;D=B**3+q*(1-z*t)
    m=((1+h*h)*B**3+q*h*h*(2+3*z)-2*q*h*a**3+q*q*h*h)/2
    M=(6*m/X-m+2.5*q+1.5*q*(4-X-2*(1+2*a**3*h**3)/X))/(8*X**3)
    J=(a*(m+q/2)-q*h*a*a*(1+a*h)**2/2)/(4*X**4)
    W=(B**6*(5+3*z-2*t*t)
       +q*B**3*(1-z*t)*(11+9*z-2*t*t)
       +q*q*(-z*t**3+t*t*(9*z**3+15*z*z+6*z+2)-11*t*z*(z+1)+9*z+7-z*z/t)
       +q**3*(1+2*t*t-3*z*t**3))
    v=W/(30*X**4*D);u=2*J*J/(M*v)
    R30=W**5/(3125*X**2*D**11)
    gap=R30*(1-u)**2*(1+2*u/3)**3-1
    return {'V_over_pi3':v,'u':u,'R30':R30,'gap':gap,
            'R6':R30**.2,'R':R30**(1/30)}

def certify_rectangle(out_dir):
    """Cover the full rectangle with closed rational strips in alpha."""
    q=Interval('0.01');h=Interval('0.00002','0.001')
    nstrips=600
    lower=Fraction(17,20);upper=Fraction(23,20)
    aggregate={}
    for i in range(nstrips):
        a=Interval(lower+(upper-lower)*i/nstrips,lower+(upper-lower)*(i+1)/nstrips)
        z=a*a;B=1+z
        d=[B**3+q*(1-a**3*h),3*B**2+q,3*B,Interval(1)]
        f=[Interval(0),B**2*(2-z)+h*h*(3*B**2+2*q-q*q)+2*q*h*a**3,
           3*B+h*h*(3*B**2+3*B+2*q),1+h*h*(3*B+1),h*h]
        b2=[B**2,2*B,Interval(1)]
        n=[x-z*y for x,y in zip(convolution(d,d),convolution(b2,f))]
        dct=exact_quantities(a,h,q)
        checks={key:dct[key] for key in ['Xi','D_at_horizon','m','M_over_pi2','J_over_pi2','V_over_pi3','u','R30']}
        checks.update({f'F_y{j}':f[j] for j in range(1,5)})
        checks.update({f'N_y{j}':n[j] for j in range(7)})
        assert all(v.lo>0 for v in checks.values()),i
        assert dct['u'].hi<1,(i,'u',dct['u'].report())
        assert dct['R30'].lo>1,(i,'R30',dct['R30'].report())
        for key,v in checks.items():
            if key not in aggregate:aggregate[key]=v
            else:aggregate[key]=Interval(min(aggregate[key].lo,v.lo),max(aggregate[key].hi,v.hi))
    result={'q':'1/100','r_plus':1,'alpha_interval':['17/20','23/20'],
            'h_interval':['1/50000','1/1000'],
            'method':'exact rational interval arithmetic on 600 contiguous closed alpha strips',
            'number_of_strips':nstrips,'bounds':{k:v.report() for k,v in aggregate.items()},
            'consequence':'whole rectangle: positive T,M,V,Xi,D; F>0 for x>1; N>0 for x>=1; real Q; causal regular exterior; 0<u<1 and R>1'}
    (out_dir/'second_panel_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    return result

def build_second_panel(out_dir=None):
    out_dir=Path(__file__).resolve().parent if out_dir is None else Path(out_dir)
    out_dir.mkdir(parents=True,exist_ok=True)
    proof=certify_rectangle(out_dir)
    aa=np.linspace(A_MIN,A_MAX,601);hh=np.geomspace(H_MIN,H_MAX,901)
    boundary=[]
    for a in aa:
        values=numeric_quantities(a,hh)['gap']
        ids=np.flatnonzero(values[:-1]*values[1:]<0)
        assert len(ids)==1,(a,ids)
        i=ids[0]
        root=brentq(lambda h:numeric_quantities(a,h)['gap'],hh[i],hh[i+1],xtol=1e-18,rtol=2e-14)
        boundary.append(root)
        assert numeric_quantities(a,np.sqrt(H_MIN*root))['gap']<0
        assert numeric_quantities(a,np.sqrt(root*H_MAX))['gap']>0
    boundary=np.asarray(boundary)
    with (out_dir/'second_panel_boundaries.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['alpha','h_R6_equals_f_u'])
        for a,h in zip(aa,boundary):w.writerow([f'{a:.17g}',f'{h:.17g}'])
    benchmark=numeric_quantities(1.,1e-4)
    assert benchmark['R']>1 and 0<benchmark['u']<1 and benchmark['gap']<0
    facts={'fixed_e':E,'displayed_alpha':[A_MIN,A_MAX],'displayed_h':[H_MIN,H_MAX],
           'benchmark_B':{k:float(v) for k,v in benchmark.items()},
           'benchmark_B_coordinates':{'alpha':1.,'h':1e-4,'e':E},
           'boundary_samples':len(aa),'sampled_crossings_per_column':1,
           'global_root_count_claim':False,'whole_rectangle_regular':True,
           'whole_rectangle_positive_volume':True,'whole_rectangle_R_gt_one':True,
           'whole_rectangle_u_in_unit_interval':True,
           'minimum_interval_lower_bounds':{k:v['lower_decimal'] for k,v in proof['bounds'].items()}}
    (out_dir/'second_panel_facts.json').write_text(json.dumps(facts,indent=2)+'\n')
    return {'alpha':aa,'boundary':boundary,'facts':facts,'certificate':proof}

if __name__=='__main__':
    result=build_second_panel()
    print(json.dumps(result['facts'],indent=2))
