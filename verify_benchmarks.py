#!/usr/bin/env python3
"""Reproduce the finite examples and explicitly constrained heat capacities.

Requires Python 3 and mpmath. No scans or external input are used.
The volume is evaluated from the compact formula rather than cancellation
of the Smarr numerator. Derivatives use mpmath arbitrary-precision automatic
finite differences, with independent nonlinear constrained-path checks.
"""
from pathlib import Path
import json
import mpmath as mp


def thermo(r, a, q, g):
    b = r*r+a*a
    X = 1-a*a*g*g
    D = b**3+q*(r*r-a**3*g)
    m = ((1+g*g*r*r)*b**3/(r*r)+q*g*g*(2*r*r+3*a*a)
         -2*q*g*a**3/(r*r)+q*q*g*g/(r*r))/2
    M = mp.pi**2/(8*X**3)*(6*m/X-m+5*q/2
          +3*q/2*(4-X-2*(1+2*a**3*g**3)/X))
    J = mp.pi**2/(4*X**4)*(a*(m+q/2)-q*g*a*a*(1+a*g)**2/2)
    S = mp.pi**3*D/(4*X**3*r)
    Q2 = mp.pi**4*q*(q+2*m)/(4*X**6)
    Q = mp.sqrt(Q2)
    T = (3*(1+g*g*r*r)*r*r*b*b-b**3+2*q*(g*g*r**4+g*a**3)
          -q*q*g*g)/(2*mp.pi*r*D)
    Omega = (a*((1+g*g*r*r)*b*b+q*g*g*r*r)-q*g*a*a)/D
    Phi = r*r*mp.sqrt(q*(q+2*m))/D
    # Dimensionless compact-volume formula, then restore length scaling.
    z = (a/r)**2
    t = a*g
    e = q/r**4
    d = (1+z)**3+e*(1-z*t)
    W0 = (1+z)**6*(5+3*z-2*t*t)
    W1 = (1+z)**3*(1-z*t)*(11+9*z-2*t*t)
    W2 = (-z*t**3+t*t*(9*z**3+15*z*z+6*z+2)
          -11*t*z*(z+1)+9*z+7-z*z/t)
    W3 = 1+2*t*t-3*z*t**3
    W = W0+e*W1+e*e*W2+e**3*W3
    V = mp.pi**3*r**6*W/(30*X**4*d)
    P = 15*g*g/(8*mp.pi)
    A = 4*S
    R6 = 6*V/mp.pi**3/(A/mp.pi**3)**(mp.mpf(6)/5)
    u = 2*mp.pi*J*J/(M*V)
    fu = (1-u)**(-mp.mpf(2)/5)*(1+2*u/3)**(-mp.mpf(3)/5) if 0<=u<1 else None
    return dict(m=m,M=M,J=J,S=S,Q=Q,Q2=Q2,T=T,Omega=Omega,Phi=Phi,
                V=V,P=P,A=A,R6=R6,R=R6**(mp.mpf(1)/6),u=u,f=fu,Xi=X)


def polyadd(*ps):
    out=[mp.mpf(0)]*max(map(len,ps))
    for p in ps:
        for i,c in enumerate(p): out[i]+=c
    return out


def polymul(p,q):
    out=[mp.mpf(0)]*(len(p)+len(q)-1)
    for i,c in enumerate(p):
        for j,d in enumerate(q):out[i+j]+=c*d
    return out


def polyscale(p,c):return [c*x for x in p]


def exterior_coefficients(r,a,q,g):
    """Coefficients of F(r^2+y), N(r^2+y), in ascending powers."""
    d=thermo(r,a,q,g)
    x=[r*r,mp.mpf(1)]
    b=[r*r+a*a,mp.mpf(1)]
    b2=polymul(b,b);b3=polymul(b2,b)
    F=polyadd(polymul([1+g*g*r*r,g*g],b3),
              polyscale(polymul(x,[2*r*r+3*a*a,2]),q*g*g),
              [-2*q*g*a**3+q*q*g*g],polyscale(x,-2*d['m']))
    D=polyadd(b3,[q*(r*r-a**3*g),q])
    N=polyadd(polymul(D,D),polyscale(polymul(b2,F),-a*a))
    return F,N


def gradient(key,p):
    return mp.matrix([mp.diff(lambda w:thermo(*(list(p[:j])+[w]+list(p[j+1:])))[key],p[j])
                      for j in range(4)])


def capacity(p,kind):
    """At fixed equal J_i, Q, and either V or P; set dr/dlambda=1."""
    d=thermo(*p)
    keys=['V','J','Q2'] if kind=='V' else ['J','Q2']
    cols=[1,2,3] if kind=='V' else [1,2]
    grads={k:gradient(k,p) for k in keys+['T','S']}
    matrix=mp.matrix([[grads[k][j] for j in cols] for k in keys])
    rhs=mp.matrix([-grads[k][0] for k in keys])
    solution=mp.lu_solve(matrix,rhs)
    tangent=mp.matrix([1,0,0,0])
    for j,v in zip(cols,solution):tangent[j]=v
    ds=mp.fdot(grads['S'],tangent)
    dt=mp.fdot(grads['T'],tangent)
    residuals={k:mp.fdot(grads[k],tangent) for k in keys}
    # Dimensionless Jacobian in logarithmic variables: less coordinate scaling.
    normalized=mp.matrix([[p[j]*grads[k][j]/d[k] for j in cols] for k in keys])
    C=d['T']*ds/dt
    # Independent nonlinear constraints at a centered pair of perturbed radii.
    h=mp.mpf('1e-14')
    values=[]; nonlinear_res=[]
    for sign in [-1,1]:
        rr=p[0]+sign*h
        guess=[p[j]+sign*h*tangent[j] for j in cols]
        def constraints(*ws):
            pp=list(p);pp[0]=rr
            for j,w in zip(cols,ws):pp[j]=w
            out=thermo(*pp)
            return tuple(out[k]/d[k]-1 for k in keys)
        sol=mp.findroot(constraints,guess,tol=mp.mpf('1e-75'),maxsteps=50)
        pp=list(p);pp[0]=rr
        for j,w in zip(cols,sol):pp[j]=w
        values.append(thermo(*pp))
        nonlinear_res.append(max(abs(v) for v in constraints(*sol)))
    Cpath=d['T']*(values[1]['S']-values[0]['S'])/(values[1]['T']-values[0]['T'])
    return dict(value=C,tangent=list(tangent),constraint_derivatives=residuals,
                dS_dr=ds,dT_dr=dt,scaled_condition_inf=mp.cond(normalized,lambda m:mp.mnorm(m,mp.inf)),
                nonlinear_path_value=Cpath,nonlinear_path_step=h,
                nonlinear_path_relative_difference=abs(Cpath/C-1),
                nonlinear_constraint_max=max(nonlinear_res))


def compressibility(p):
    """Adiabatic compressibility at fixed S, all equal J_i, and Q."""
    d=thermo(*p);keys=['S','J','Q2'];cols=[0,1,2]
    grads={k:gradient(k,p) for k in keys+['V','P']}
    matrix=mp.matrix([[grads[k][j] for j in cols] for k in keys])
    solution=mp.lu_solve(matrix,mp.matrix([-grads[k][3] for k in keys]))
    tangent=mp.matrix(list(solution)+[mp.mpf(1)])
    dv=mp.fdot(grads['V'],tangent);dp=mp.fdot(grads['P'],tangent)
    kap=-dv/(d['V']*dp)
    normalized=mp.matrix([[p[j]*grads[k][j]/d[k] for j in cols] for k in keys])
    h=p[3]*mp.mpf('1e-14');values=[];res=[]
    for sign in [-1,1]:
        gg=p[3]+sign*h
        guess=[p[j]+sign*h*tangent[j] for j in cols]
        def constraints(*ws):
            out=thermo(*ws,gg)
            return tuple(out[k]/d[k]-1 for k in keys)
        sol=mp.findroot(constraints,guess,tol=mp.mpf('1e-75'),maxsteps=50)
        values.append(thermo(*sol,gg));res.append(max(abs(v) for v in constraints(*sol)))
    kpath=-(values[1]['V']-values[0]['V'])/(values[1]['P']-values[0]['P'])/d['V']
    return dict(value=kap,tangent=list(tangent),dV_dg=dv,dP_dg=dp,
                constraint_derivatives={k:mp.fdot(grads[k],tangent) for k in keys},
                scaled_condition_inf=mp.cond(normalized,lambda m:mp.mnorm(m,mp.inf)),
                nonlinear_path_value=kpath,nonlinear_path_step=h,
                nonlinear_path_relative_difference=abs(kpath/kap-1),nonlinear_constraint_max=max(res))


def benchmark(p,compare=False):
    p=tuple(map(mp.mpf,p));d=thermo(*p)
    F,N=exterior_coefficients(*p)
    assert abs(F[0])<mp.mpf('1e-75')
    assert min(F[1:])>0 and min(N)>0
    smarr=(5*(d['T']*d['S']+3*d['Omega']*d['J'])+4*d['Phi']*d['Q']-4*d['M'])/(2*d['P'])
    out=dict(parameters=dict(zip(['r_plus','a','q','g'],p)),thermodynamics=d,
             V_over_pi3=d['V']/mp.pi**3,F_coefficients=F,N_coefficients=N,
             compact_vs_smarr_relative_difference=abs(smarr/d['V']-1),
             heat_capacity_V_J_Q=capacity(p,'V'),heat_capacity_P_J_Q=capacity(p,'P'),
             adiabatic_compressibility_S_J_Q=compressibility(p))
    # First law residual in all four bare directions.
    out['first_law_residuals']=[]
    for j in range(4):
        residual=gradient('M',p)[j]-d['T']*gradient('S',p)[j]-3*d['Omega']*gradient('J',p)[j]-d['Phi']*gradient('Q',p)[j]-d['V']*gradient('P',p)[j]
        out['first_law_residuals'].append(residual)
    if compare:
        def fn(r,a,g):
            k=thermo(r,a,mp.mpf(0),g)
            return k['M']/d['M']-1,k['J']/d['J']-1,k['V']/d['V']-1
        root=mp.findroot(fn,('1.025','0.0773','1.10'),tol=mp.mpf('1e-85'))
        k=thermo(root[0],root[1],mp.mpf(0),root[2])
        out['kerr']=dict(parameters=dict(zip(['r_plus','a','g'],root)),
                         thermodynamics=k,match_residuals=fn(*root),entropy_ratio=d['S']/k['S'])
    return out


def encode(x):
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [encode(v) for v in x]
    if x is None:return None
    return mp.nstr(x,70)


def main():
    mp.mp.dps=100
    e=mp.mpf(1);rho=mp.mpf(1)/2
    v0=(1+e)*(e+5)/30; C=e*e/(30*(1+e)); W=(1+e)**(mp.mpf(6)/5)/6
    c=C/(v0-rho*W)
    A=benchmark([1,mp.mpf(1)/10,1,c/1000],True)
    A['family_c']=c
    B=benchmark([1,1,mp.mpf(1)/100,mp.mpf(1)/10000])
    result={'precision_digits':mp.mp.dps,'A':A,'B':B,
            'static_heat_capacity': 'C_Q = S (5 r_plus^4+2q)/(6q-r_plus^4) at a=g=0; positive for q/r_plus^4 > 1/6'}
    output=Path(__file__).with_name('benchmark_results.json')
    output.write_text(json.dumps(encode(result),indent=2)+'\n')
    for name,data in [('A',A),('B',B)]:
        print(name)
        for k in ['M','J','Q','S','T','V','R','R6','u','f']:print(k,mp.nstr(data['thermodynamics'][k],18))
        print('V/pi3',mp.nstr(data['V_over_pi3'],18))
        for kind in ['V','P']:
            hc=data[f'heat_capacity_{kind}_J_Q']
            print('C_'+kind,mp.nstr(hc['value'],18),'path agreement',mp.nstr(hc['nonlinear_path_relative_difference'],4),'condition',mp.nstr(hc['scaled_condition_inf'],8))
        print('kappa_SJQ',mp.nstr(data['adiabatic_compressibility_S_J_Q']['value'],18),'path agreement',mp.nstr(data['adiabatic_compressibility_S_J_Q']['nonlinear_path_relative_difference'],4))
        print('F coeffs', [mp.nstr(v,12) for v in data['F_coefficients']])
        print('N coeffs', [mp.nstr(v,12) for v in data['N_coefficients']])
        if 'kerr' in data:print('Kerr', {k:mp.nstr(v,18) for k,v in data['kerr']['parameters'].items()},'S/SK',mp.nstr(data['kerr']['entropy_ratio'],18))


if __name__=='__main__':main()
