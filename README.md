# Finite benchmarks for the analytic AdS<sub>7</sub> study

Code accompanying

> K. Goldstein, V. Jejjala and S. Nampuri, *Compact AdS<sub>7</sub> black holes with arbitrarily small isoperimetric ratio*, [arXiv:2612.00142](https://arxiv.org/abs/2612.00142) [hep-th],

which gives a counterexample to the reverse isoperimetric inequality conjectured by Cvetič, Gibbons, Kubizňák and Pope [[1]](#references).

## The inequality

For a $D$-dimensional AdS black hole with thermodynamic volume $V$ and horizon area $A$, the conjectured reverse isoperimetric inequality [[1]](#references) states that

```math
\mathcal{R} \;=\; \left(\frac{(D-1)\,V}{\Omega_{D-2}}\right)^{\frac{1}{D-1}} \left(\frac{\Omega_{D-2}}{A}\right)^{\frac{1}{D-2}} \;\geq\; 1 ,
```

where $\Omega_{D-2}$ is the volume of the unit $(D-2)$-sphere. In $D=7$, with $\Omega_5=\pi^3$ and $A=4S$, the scripts test the equivalent condition

```math
\mathcal{R}^{30} \;=\; \left(\frac{6V}{\pi^3}\right)^{5}\left(\frac{\pi^3}{4S}\right)^{6} \;\geq\; 1 .
```

They also check the intermediate inequality of Amo, Frassino and Hennigar [[2]](#references),

```math
\mathcal{R}^{30}\,(1-u)^2\left(1+\tfrac{2}{3}u\right)^3 \;\geq\; 1, \qquad u = \frac{2\pi J^2}{MV},
```

where $J$ is the common value of the three equal angular momenta (in general $J_{\min}=\min_i|J_i|$) and $0<u<1$. This is equivalent to $\mathcal{R}^6\ge(1-u)^{-2/5}(1+\tfrac{2}{3}u)^{-3/5}$.

## The two examples

Both examples are Chow's rotating black holes [[3]](#references) in the $U(1)^2$ truncation of seven-dimensional $SO(5)$ gauged supergravity, with equal electric charges and three equal rotation parameters $a_i=a$. Both are evaluated at $r_+=1$:

| Example | $a$ | $q$ | $g$ |
|---|---|---|---|
| A | $1/10$ | $1$ | $1/\big(1000(24-10\cdot 2^{1/5})\big)\approx 7.99\times10^{-5}$ |
| B | $1$ | $1/100$ | $10^{-4}$ |

The two inequalities are $\mathcal{R}\ge1$ (RII) and $\mathcal{R}^6\ge f(u)$ (intermediate), where $f(u)=(1-u)^{-2/5}(1+\tfrac{2}{3}u)^{-3/5}$:

| Example | $\mathcal{R}$ | RII | $u$ | $\mathcal{R}^6$ | $f(u)$ | Intermediate |
|---|---|---|---|---|---|---|
| A | $0.897$ | **violated** | $0.0077$ | $0.520$ | $1.000$ | **violated** |
| B | $1.009$ | satisfied | $0.375$ | $1.054$ | $1.056$ | **violated** |

Example A violates both inequalities by a wide margin. Example B satisfies the original RII but violates the intermediate inequality, by about 0.2%.

## What the code establishes

The margins in the table are not delicate. Even the smallest, about 0.2% for example B, is far above numerical error, so once $V$, $S$, $M$ and $J$ are known, any reasonable precision gives the signs. A counterexample stands or falls on whether those inputs are correct and whether the solution is a genuine black hole. The code addresses these points.

- **The thermodynamic volume is correct.** The volume contains a $1/g$ pole allowed by the seven-dimensional self-duality condition, and this pole drives the violation. `verify_benchmarks.py` checks the extended first law and the Smarr relation at 100 digits. This tests the closed-form $V$ independently of its derivation.
- **The solutions are regular black holes.** `exact_bounds.py` proves, with exact rational arithmetic, that $M$, $T$ and $V$ are positive. It also proves that the expansions of the radial function $F$ and the angular function $\mathcal{N}$ about the horizon have strictly positive coefficients (apart from the constant term of $F$, which vanishes there). Together with $m,\Xi,H,\mathcal{D}>0$, this establishes a simple outermost horizon and $g^{tt}<0$ throughout the exterior. The time coordinate is then a global time function, so there are no closed causal curves outside the horizon.
- **The Kerr–AdS comparator exists.** A stronger conjecture [[2]](#references) states that $A(M,J_i,V)\le A_{\rm Kerr}(M,J_i,V)$ whenever a matching Kerr–AdS black hole exists. `verify_benchmarks.py` solves for the Kerr–AdS black hole with the same $M$, $J$ and $V$ as example A, with matching residuals below $10^{-90}$, and finds $S/S_{\rm Kerr}\approx 1.725>1$. The paper's existence argument is analytic and does not depend on this numerical match.
- **The statements about stability are precise.** The response functions are computed in explicitly specified ensembles, with independent checks of the derivatives along constraint-preserving paths.

The exact interval arithmetic is therefore a stronger guarantee than the inequalities alone require. It is there so that every sign the paper relies on is proved rather than estimated.

## Running the code

```bash
pip install -r requirements.txt
python3 exact_bounds.py
python3 verify_benchmarks.py
python3 figure1/make_violation_region.py
```

| Path | Purpose | Dependencies |
|---|---|---|
| `exact_bounds.py` | Exact certificates for examples A and B | standard library only |
| `verify_benchmarks.py` | High-precision thermodynamics, Kerr–AdS comparator, response functions | `mpmath` |
| `figure1/` | Figure 1 of the paper, with exact regularity certificates for both panels | `numpy`, `scipy`, `matplotlib` |

### `exact_bounds.py`

This script uses only Python's standard library and exact `Fraction` interval arithmetic; no floating-point value enters any assertion. At both examples it proves the signs of $T$ and $V$, of the differences in the original and intermediate inequalities, and of all exterior polynomial coefficients, which establishes that the exterior is regular. Example A's algebraic coupling is enclosed using an integer fifth-power test for $2^{1/5}$:

```math
n^5 < 2\cdot 10^{175} < (n+1)^5, \qquad 2^{1/5}\in\left[\frac{n}{10^{35}},\,\frac{n+1}{10^{35}}\right].
```

Example B uses rational parameters throughout.

### `verify_benchmarks.py`

This script requires `mpmath` (tested with 1.4.1) and runs at 100 decimal digits. It:

- regenerates `benchmark_results.json`
- solves for the Kerr–AdS comparator of example A
- checks the first law and the Smarr identity
- computes response functions with explicit constraints

The heat capacities fix each of the three equal angular momenta $J_i$ and the combined charge $Q$. In addition, $C_V$ fixes $V$ and $C_P$ fixes $g$. The compressibility fixes $S$, all $J_i$ and $Q$ while $g$ varies. Nonlinear, constraint-preserving centred paths check the derivatives independently. The scaled Jacobian condition estimates and all residuals are recorded.

### `figure1/`

`make_violation_region.py` produces Figure 1 of the paper, `violation_region.pdf`, together with a PNG preview. It imports `second_panel.py`, which must sit in the same directory. Both scripts write their outputs next to themselves, so the figure can be regenerated from any working directory. A full run takes a few seconds.

![Figure 1](figure1/violation_region.png)

- **Panel (a)** shows the $(\alpha,h)$ plane at $e=q=1$ and $r_+=1$, with the regions $V<0$ and $\mathcal{R}<1$ and example A marked. Here $\alpha=a/r_+$ and $h=gr_+$.
- **Panel (b)** shows the intermediate bound at $e=0.01$, with example B marked.

The boundaries are located numerically (601 samples in $\alpha$, refined with Brent's method). The regularity claims, however, do not rest on the sampling. Exact rational interval arithmetic proves that the **entire** displayed rectangle in each panel has $M,T>0$, a simple outermost horizon and a global time function in the exterior. For panel (b) it also proves $V>0$, $0<u<1$ and $\mathcal{R}>1$, using 600 contiguous strips that cover the rectangle. The bounds are recorded in `regularity_certificate.json` and `second_panel_certificate.json`.

The figure outputs are:

| File | Contents |
|---|---|
| `violation_region.pdf`, `.png` | The figure (vector) and a 220 dpi preview |
| `violation_boundaries.csv`, `second_panel_boundaries.csv` | Sampled boundary curves |
| `regularity_certificate.json`, `second_panel_certificate.json` | Exact interval bounds over each rectangle |
| `figure_facts.json`, `second_panel_facts.json` | Parameters and summary checks |

The committed outputs were checked to be reproduced byte-for-byte with numpy 2.5, scipy 1.18 and matplotlib 3.11. More detail is in `figure1/README.txt` and `figure1/second_panel_README.txt`.

## A note on stability

These response functions do not imply anything about dynamical stability. In particular, the static flat limit has

```math
C_Q = S\,\frac{5r_+^4 + 2q}{6q - r_+^4},
```

which is positive for $q/r_+^4 > 1/6$, so the sign of $C_Q$ is not universally negative. Example A has $C_V>0$ but a negative adiabatic compressibility in the linked-coupling ensemble.

## References

1. M. Cvetič, G. W. Gibbons, D. Kubizňák and C. N. Pope, *Black hole enthalpy and an entropy inequality for the thermodynamic volume*, Phys. Rev. D **84**, 024037 (2011), [arXiv:1012.2888](https://arxiv.org/abs/1012.2888).
2. M. Amo, A. M. Frassino and R. A. Hennigar, *Entropy bounds for rotating AdS black holes*, Phys. Rev. Lett. **131**, 241401 (2023), [arXiv:2307.03011](https://arxiv.org/abs/2307.03011).
3. D. D. K. Chow, *Equal charge black holes and seven dimensional gauged supergravity*, Class. Quant. Grav. **25**, 175010 (2008), [arXiv:0711.1975](https://arxiv.org/abs/0711.1975).

## Citation

If you use this code, please cite the accompanying paper:

```bibtex
@article{Goldstein:2026isoperimetric,
    author        = "Goldstein, Kevin and Jejjala, Vishnu and Nampuri, Suresh",
    title         = "{Compact AdS$_7$ black holes with arbitrarily small isoperimetric ratio}",
    eprint        = "2612.00142",
    archivePrefix = "arXiv",
    primaryClass  = "hep-th",
    year          = "2026"
}
```

Once the paper is listed on INSPIRE, its BibTeX export (with the canonical citation key) can replace this entry.

## License

MIT; see [`LICENSE`](LICENSE).
