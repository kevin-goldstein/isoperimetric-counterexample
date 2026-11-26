#!/usr/bin/env python3
"""Reproduce Figure 1 in the PRL layout, with both finite examples marked.

The figure is illustrative; it does not enter the analytic existence arguments.
An exact rational interval check certifies regularity throughout the displayed
rectangle. Boundary samples are independently checked against the algebraic
conditions before plotting. Requires numpy, scipy and matplotlib.
"""
from __future__ import annotations
from fractions import Fraction
from pathlib import Path
import csv
import json
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from second_panel import build_second_panel

OUT = Path(__file__).resolve().parent
A_MIN, A_MAX = .03, .8
H_MIN, H_MAX = 1e-7, .1
E = 1.0

class Interval:
    """Closed rational interval with outward-exact elementary operations."""
    def __init__(self, lo, hi=None):
        self.lo = Fraction(lo)
        self.hi = Fraction(lo if hi is None else hi)
    def __add__(self, other):
        other = other if isinstance(other, Interval) else Interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)
    __radd__ = __add__
    def __neg__(self):
        return Interval(-self.hi, -self.lo)
    def __sub__(self, other):
        other = other if isinstance(other, Interval) else Interval(other)
        return self + (-other)
    def __rsub__(self, other):
        return Interval(other) + (-self)
    def __mul__(self, other):
        other = other if isinstance(other, Interval) else Interval(other)
        vals = [self.lo*other.lo, self.lo*other.hi,
                self.hi*other.lo, self.hi*other.hi]
        return Interval(min(vals), max(vals))
    __rmul__ = __mul__
    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return Interval(1)
        if self.lo >= 0:
            return Interval(self.lo**n, self.hi**n)
        vals = [self.lo**n, self.hi**n]
        return Interval(0 if n % 2 == 0 else min(vals), max(vals))
    def __truediv__(self, other):
        other = other if isinstance(other, Interval) else Interval(other)
        assert other.lo > 0
        return self * Interval(1/other.hi, 1/other.lo)
    def report(self):
        return {'lower_exact': str(self.lo), 'upper_exact': str(self.hi),
                'lower_decimal': float(self.lo), 'upper_decimal': float(self.hi)}

def convolution(p, q):
    out = [Interval(0) for _ in range(len(p)+len(q)-1)]
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] = out[i+j] + x*y
    return out

def certify_rectangle():
    # r_+=q=1. These rational bounds apply to the full closed rectangle,
    # not merely to the plotted mesh. y=x-1 and B=1+a^2.
    a = Interval('0.03', '0.8')
    h = Interval('0.0000001', '0.1')
    z, B = a*a, 1+a*a
    Xi = 1-z*h*h
    d = [B**3 + 1-a**3*h, 3*B**2+1, 3*B, Interval(1)]
    f = [Interval(0), B**2*(2-z)+h*h*(3*B**2+1)+2*h*a**3,
         3*B+h*h*(3*B**2+3*B+2), 1+h*h*(3*B+1), h*h]
    b2 = [B**2, 2*B, Interval(1)]
    n = [x-z*y for x, y in zip(convolution(d,d), convolution(b2,f))]
    m = ((1+h*h)*B**3+h*h*(3+3*z)-2*h*a**3)/2
    # Positive mass from the original thermodynamic formula.
    mass_bracket = (Interval(6)/Xi)-1
    mass_bracket = mass_bracket*m + Fraction(5,2) + Fraction(3,2)*(4-Xi-2*(1+2*a**3*h**3)/Xi)
    Mpi2 = mass_bracket/(8*Xi**3)
    checks = {'Xi': Xi, 'm': m, 'D_at_horizon': d[0], 'M_over_pi2': Mpi2}
    checks.update({f'F_y{i}': f[i] for i in range(1,5)})
    checks.update({f'N_y{i}': n[i] for i in range(7)})
    assert all(v.lo > 0 for v in checks.values())
    # F_y1>0 and D>0 also give T>0. H=1+1/(x+a^2)^2>0.
    result = {'q': 1, 'r_plus': 1,
              'alpha_interval': ['3/100','4/5'],
              'h_interval': ['1/10000000','1/10'],
              'method': 'exact rational interval arithmetic, whole rectangle',
              'bounds': {k:v.report() for k,v in checks.items()},
              'consequence': 'positive T, M, Xi, D; F>0 for x>1; N>0 for x>=1; real Q; causal regular exterior'}
    (OUT/'regularity_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    return result

def compact(a, h, q=E):
    z, t = a*a, a*h
    X = 1-t*t
    D = (1+z)**3 + q*(1-z*t)
    W0 = (1+z)**6*(5+3*z-2*t*t)
    W1 = (1+z)**3*(1-z*t)*(11+9*z-2*t*t)
    W2 = -z*t**3+t*t*(9*z**3+15*z*z+6*z+2)-11*t*z*(z+1)+9*z+7-z*z/t
    W3 = 1+2*t*t-3*z*t**3
    W = W0+q*W1+q*q*W2+q**3*W3
    v = W/(30*X**4*D)
    # R=1 iff this residual is zero. This is the positive fifth-root
    # version of W^5=3125 X^2 D^11, used only with X,D>0.
    rii_residual = W-5*X**(2/5)*D**(11/5)
    return v, rii_residual

def bracket_roots(fn, hh):
    vv = fn(hh)
    idx = np.flatnonzero(vv[:-1]*vv[1:] < 0)
    return [brentq(fn, hh[i], hh[i+1], xtol=1e-18,
                   rtol=2e-14) for i in idx]

def main():
    proof = certify_rectangle()
    panel_b = build_second_panel(OUT)
    aa = np.geomspace(A_MIN,A_MAX,601)
    hh = np.geomspace(H_MIN,H_MAX,901)
    A,H = np.meshgrid(aa,hh)
    v,residual = compact(A,H)
    regions = np.where(v <= 0, 0, np.where(residual < 0, 1, 2))
    v_curve=[];r_curve=[]
    for a in aa:
        rv = bracket_roots(lambda h:compact(a,h)[0],hh)
        rr = bracket_roots(lambda h:compact(a,h)[1],hh)
        assert len(rv)==len(rr)==1, (a,rv,rr)
        assert rv[0]<rr[0]
        v_curve.append(rv[0]);r_curve.append(rr[0])
    v_curve=np.asarray(v_curve);r_curve=np.asarray(r_curve)
    # Additional midpoint tests ensure that the plotted bands agree with
    # the exact-expression sign on every sampled alpha column.
    for a,hv,hr in zip(aa,v_curve,r_curve):
        assert compact(a,np.sqrt(H_MIN*hv))[0] < 0
        vm,rm=compact(a,np.sqrt(hv*hr));assert vm>0 and rm<0
        vt,rt=compact(a,np.sqrt(hr*H_MAX));assert vt>0 and rt>0
    cm=E**2/((1+E)**2*(E+5))
    cp=E**2/((1+E)**2*(E+5-5*(1+E)**.2))
    v0=(1+E)*(E+5)/30;C=E**2/(30*(1+E));W=(1+E)**1.2/6
    c=C/(v0-.5*W)
    with (OUT/'violation_boundaries.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['alpha','h_V_zero','h_R_equal_one','c_minus_alpha_cubed','c_plus_alpha_cubed','rho_half_path_h'])
        for a,hv,hr in zip(aa,v_curve,r_curve):
            writer.writerow([f'{x:.17g}' for x in [a,hv,hr,cm*a**3,cp*a**3,c*a**3]])
    plt.rcParams.update({'font.family':'serif','font.serif':['DejaVu Serif'],
                         'mathtext.fontset':'cm','font.size':9.5,
                         'axes.labelsize':11,'xtick.labelsize':9,'ytick.labelsize':9,
                         'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.7})
    fig,(ax,ax_b)=plt.subplots(1,2,figsize=(7.0,3.0))
    colors=['#e6e6e6','#c7dbe9','#ffffff']
    # Evaluate the exact algebraic sign throughout the displayed mesh.
    ax.fill_between(aa,H_MIN,v_curve,color=colors[0],lw=0,zorder=0)
    ax.fill_between(aa,v_curve,r_curve,color=colors[1],lw=0,zorder=0)
    ax.fill_between(aa,r_curve,H_MAX,color=colors[2],lw=0,zorder=0)
    ax.plot(aa,v_curve,color='#4a4a4a',lw=1.5,zorder=3)
    ax.plot(aa,r_curve,color='#174c7c',lw=1.7,zorder=3)
    for boundary in (cm,cp):
        ax.plot(aa,boundary*aa**3,color='#333333',lw=1.1,ls=(0,(5,3)),zorder=4)
    path_a=aa[aa<=.6]
    ax.plot(path_a,c*path_a**3,color='#a44c12',lw=1.7,ls=(0,(6,2,1,2)),zorder=5)
    ax.plot(.1,c*.1**3,marker='o',ms=5.5,mec='white',mew=.8,mfc='#a44c12',zorder=6)
    ax.annotate('Example A',xy=(.1,c*.1**3),xytext=(.048,8e-7),
                textcoords='data',fontsize=8.5,color='#773407',
                arrowprops={'arrowstyle':'-','color':'#773407','lw':.7},
                ha='left',va='center',zorder=7)
    ax.text(.05,.012,r'$\mathcal{R}\geq1$',fontsize=10.5,color='#174c7c')
    ax.text(.20,2.2e-3,r'$V>0,\ \mathcal{R}<1$',fontsize=9,color='#123b5d',ha='center',va='center',rotation=28)
    ax.text(.26,4e-6,r'$V<0$',fontsize=10.5,color='#555555')
    ax.text(.73,.049,r'$\mathcal{R}=1$',ha='right',color='#174c7c',fontsize=8.5)
    ax.text(.73,7e-4,r'$V=0$',ha='right',color='#444444',fontsize=8.5)
    ax.set_xscale('log');ax.set_yscale('log')
    ax.set_xlim(A_MIN,A_MAX);ax.set_ylim(H_MIN,H_MAX)
    ax.set_xlabel(r'$\alpha=a/r_+$')
    ax.set_ylabel(r'$h=g r_+$')
    ax.set_xticks([.03,.1,.3,.8]);ax.set_xticklabels(['0.03','0.1','0.3','0.8'])
    ax.set_yticks([1e-7,1e-5,1e-3,1e-1])
    ax.tick_params(which='both',direction='out',top=False,right=False)
    ax.set_title(r'(a) $e=1$',loc='left',fontsize=10.5,pad=5)
    legend=[Line2D([0],[0],color='#333333',lw=1.1,ls=(0,(5,3)),label=r'$h=c_\pm\alpha^3$'),
            Line2D([0],[0],color='#a44c12',lw=1.7,ls=(0,(6,2,1,2)),label=r'$\rho=1/2$ path')]
    ax.legend(handles=legend,loc='lower right',frameon=True,facecolor='white',edgecolor='#cccccc',framealpha=.95,fontsize=7.8)

    # Example B has a different charge and must be shown on its own slice.
    ab = panel_b['alpha']
    hb = panel_b['boundary']
    ax_b.fill_between(ab,2e-5,hb,color='#e4d9ef',lw=0,zorder=0)
    ax_b.plot(ab,hb,color='#72518d',lw=1.7,zorder=3)
    ax_b.plot(1.,1e-4,marker='o',ms=5.5,mec='white',mew=.8,mfc='#a44c12',zorder=6)
    ax_b.annotate('Example B',xy=(1.,1e-4),xytext=(1.035,1.55e-4),
                  textcoords='data',fontsize=8.5,color='#773407',
                  arrowprops={'arrowstyle':'-','color':'#773407','lw':.7},
                  ha='left',va='center',zorder=7)
    ax_b.text(1.,7.7e-4,r'$\mathcal{R}^6\geq f(u)$',fontsize=10.5,
              color='#58416b',ha='center',va='center')
    ax_b.text(1.,4.5e-5,r'$\mathcal{R}^6<f(u)$',fontsize=10.5,
              color='#58416b',ha='center',va='center')
    ax_b.set_yscale('log')
    ax_b.set_xlim(.85,1.15);ax_b.set_ylim(2e-5,1e-3)
    ax_b.set_xticks([.85,1.,1.15]);ax_b.set_xticklabels(['0.85','1.0','1.15'])
    ax_b.set_xlabel(r'$\alpha=a/r_+$')
    ax_b.set_ylabel(r'$h=g r_+$')
    ax_b.tick_params(which='both',direction='out',top=False,right=False)
    ax_b.set_title(r'(b) $e=0.01$, $\mathcal{R}>1$',loc='left',fontsize=10.5,pad=5)
    fig.tight_layout(pad=.55,w_pad=1.0)
    fig.savefig(OUT/'violation_region.pdf',bbox_inches='tight')
    fig.savefig(OUT/'violation_region.png',dpi=220,bbox_inches='tight')
    plt.close(fig)
    facts={'e':E,'displayed_alpha':[A_MIN,A_MAX],'displayed_h':[H_MIN,H_MAX],
           'c_minus':cm,'c_plus':cp,'c_rho_half':c,
           'boundary_samples':len(aa),'classification_mesh_shape':list(regions.shape),
           'sampled_crossings_per_column':{'V=0':1,'R=1':1},
           'global_root_count_claim':False,
           'whole_rectangle_regular':True,
           'minimum_interval_lower_bounds':{k:v['lower_decimal'] for k,v in proof['bounds'].items()},
           'example_A':{'alpha':.1,'e':1,'h':c*.1**3},
           'example_B':{'alpha':1.,'e':.01,'h':1e-4},
           'panel_b':panel_b['facts']}
    (OUT/'figure_facts.json').write_text(json.dumps(facts,indent=2)+'\n')
    print(json.dumps(facts,indent=2))

if __name__=='__main__':
    main()
