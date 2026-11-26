FIGURE 1: TWO PARAMETER SLICES WITH EXAMPLES A AND B

PRL layout: approximately 7.01 x 3.00 inches, for two-column-spanning
inclusion. All thermodynamic formulas, boundary samples, and rational
certificates are unchanged from the longer draft.

Run:
    python3 make_violation_region.py
Requires numpy, scipy, matplotlib. No additional manuscript code is imported.

Outputs:
    violation_region.pdf          Vector figure for inclusion in the manuscript.
    violation_region.png          220 dpi preview.
    violation_boundaries.csv      601 samples of both boundaries and cubic curves.
    regularity_certificate.json   Exact rational interval bounds over the full box.
    figure_facts.json             Parameters and checks.

Panel (a) shows the original RII region at e=1, with Example A marked.
Panel (b) shows the intermediate bound at e=0.01, with Example B marked.
Example B is not on the e=1 slice. Its panel uses alpha in [0.85,1.15]
and h in [2e-5,1e-3], throughout which V>0, R>1 and 0<u<1.
The second_panel.py module is required alongside the main generator.
It writes second_panel_boundaries.csv, second_panel_certificate.json,
and second_panel_facts.json; see second_panel_README.txt.
The horizontal axis is logarithmic in (a) and linear in (b); both
vertical axes are logarithmic. The certificate described below applies
to panel (a); panel (b) has a separate exact interval certificate.

For panel (a), the displayed rectangle is 3/100 <= alpha <= 4/5 and 1/10^7 <= h <= 1/10,
at e=q=1, r_+=1. The compact volume formula is evaluated directly; the Smarr
numerator is not used. The numerical boundary search finds one crossing of
V=0 and one crossing of R=1 at each of 601 alpha samples. This is not a claim
of a global algebraic root count or of a classification outside the window.
The sign on all intervening grid samples and band midpoints is checked.

REGULARITY THROUGHOUT THE SHOWN RECTANGLE

The exact rational interval check applies to the entire closed rectangle,
not only the mesh. Set B=1+a^2 and y=x-1. The coefficient arrays are:

D(1+y): [B^3+1-a^3*h, 3*B^2+1, 3*B, 1].
F(1+y): [0, B^2*(2-a^2)+h^2*(3*B^2+1)+2*h*a^3,
          3*B+h^2*(3*B^2+3*B+2), 1+h^2*(3*B+1), h^2].
N(1+y): convolution(D,D) - a^2*convolution([B^2,2*B,1],F).

The resulting lower bounds are strictly positive for all nonzero F
coefficients and all seven N coefficients. In particular, safe rounded-down
bounds for N_y0,...,N_y6 are (3.8,6,7,11,11,5,.99).
Also Xi>.99, m>.45, D(1)>1.95, M/pi^2>.77.
F_y1>1.36 and D(1)>0 imply T>0.
H=1+1/(x+a^2)^2>0 for x>=1. Thus the simple horizon is outermost and the
exterior has a global time function, including in the negative-volume region.
All exact fractional bounds are recorded in regularity_certificate.json.

The analytic path uses e=1, rho=1/2 and c=0.07991678137669436...
Only its portion with alpha <= .6 is drawn. The marked finite example has
alpha=.1 and h=c/1000. The analytic existence proof concerns sufficiently
small alpha; no claim is made that the whole continued path violates RII.
