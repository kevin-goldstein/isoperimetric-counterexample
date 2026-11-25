FINITE BENCHMARKS FOR THE ANALYTIC AdS7 STUDY

Run:
    python3 exact_bounds.py
    python3 verify_benchmarks.py

exact_bounds.py uses only Python's standard library and exact Fraction
interval arithmetic. It proves the signs of T, V, the original and
intermediate inequality differences, and all exterior polynomial
coefficients at the two finite examples. Example A's algebraic coupling
is enclosed through an integer fifth-power test for 2^(1/5). Example B
uses rational parameters throughout.

verify_benchmarks.py requires mpmath (tested with 1.4.1) and runs at 100
decimal digits. It regenerates benchmark_results.json, solves for the
Kerr comparator of example A, checks the first law and Smarr identity,
and computes response functions with explicit constraints.

The heat capacities fix each of the three equal physical angular momenta
and the combined charge Q; C_V additionally fixes V, and C_P fixes g.
The compressibility fixes S, all J_i, and Q while g varies. Nonlinear
constraint-preserving centered paths independently check the derivatives.
The scaled Jacobian condition estimates and all residuals are recorded.

No claim of dynamical stability follows from these response functions.
In particular, the static flat limit has
    C_Q = S (5 r_+^4 + 2q)/(6q-r_+^4),
so its sign is positive for q/r_+^4 > 1/6. A universally negative sign
would be incorrect. Example A has positive C_V but negative adiabatic
compressibility in the linked-coupling ensemble.
