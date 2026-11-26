SECOND PANEL: e=0.01, CONTAINING EXAMPLE B

Run:
    python3 second_panel.py

Requires numpy and scipy. No manuscript or benchmark module is imported.
The public function build_second_panel(out_dir) returns alpha and boundary
arrays, plus dictionaries named facts and certificate. If out_dir is omitted,
the script's own directory is used.

The displayed rectangle is
    17/20 <= alpha <= 23/20,
    1/50000 <= h <= 1/1000,
at e=q=1/100, r_+=1.

The entire rectangle has positive mass, temperature and volume, a simple
outermost horizon, a regular causal exterior, 0<u<1, and R>1. An exact
rational interval certificate covers it by 600 contiguous closed strips
in alpha, each spanning the full h interval. Positivity is proved for
all nonconstant coefficients of F(1+y), all coefficients of N(1+y), and
the remaining metric and thermodynamic factors. R>1 follows from a
strict interval lower bound on R^30; u<1 follows from an upper bound.
The certificate is independent of the numerical contour sampling.

The plotted intermediate boundary solves
    R^30 (1-u)^2 (1+2u/3)^3 - 1 = 0.
On 0<u<1 this is equivalent to R^6=f(u). At each of 601 alpha values,
the code checks a 901-point h grid and finds one crossing, then refines
the root with Brent's method. This is not a global algebraic root count.
The sampled region below the curve violates the intermediate bound;
the sampled region above it satisfies the intermediate bound. Both
regions satisfy the original RII.

Example B is marked at (alpha,h)=(1,10^-4), at fixed e=0.01.
It has R=1.008795339353098..., u=0.375215702783758...,
and R^6=1.053946103910022... < f(u).

Outputs:
    second_panel_boundaries.csv   Alpha and refined boundary h values.
    second_panel_certificate.json Exact interval bounds and coverage.
    second_panel_facts.json       Parameters, classifications, benchmark.

All area, volume, mass and angular-momentum formulas are evaluated
directly from Appendix A. The small Smarr numerator is not used.
