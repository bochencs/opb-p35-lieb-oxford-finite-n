# Finite-particle Lieb–Oxford bounds by reassignment of radial mass

## Certified results

The five measures in `submission/` give the following lower bounds. The last
column truncates the checker's reported values to **12 decimal places**.
The first two numerical columns are the historical record and the strict
comparison line from the supplied benchmark, not claims about the current
literature.

| $N$ | Frozen published line | Benchmark beat line | Proved $C(N)\ge$ |
|---:|---:|---:|---:|
| 2 | 1.256327 | 1.256328 | 1.256555499833 |
| 3 | 1.282 | 1.2825 | 1.286329044458 |
| 4 | 1.310 | 1.3105 | 1.312948848073 |
| 10 | 1.368 | 1.371 | 1.373876421464 |
| 60 | 1.4119 | 1.41195 | 1.422636101908 |

The internal comparisons are more informative than the printed records
alone. For $N=3$ the checker notes a reproduction near 1.27992 rather than
the printed 1.282, and a simple orientation flip near 1.2843. At $N=4$ it
reports a reproduction near 1.30969. For $N=10,60$ it reports thoroughly
angle-optimized SGS certificates of 1.370092 and 1.416136 respectively.
Our $N=60$ trial exceeds the latter by more than 0.0065001. The checker also
mentions a nonconverged smooth estimate of at least 1.4167; it is **not**
an upper bound on SGS. These comparisons neither establish optimality nor
separate the effects of changing the density, the angles and the coupling.
The two-particle cell is an independent control, not a priority claim. None
of these lower bounds decides the 1.4442308 benchmark conjecture.

## The variational problem

For a symmetric probability measure $P$ on $(\mathbb R^3)^N$, let $\rho$
be its one-body density of **total mass $N$**. Use the normalization

$$
D(\rho)=\tfrac12\iint\frac{\rho(x)\rho(y)}{|x-y|}\,dx\,dy,\qquad
E(P)=\mathbb E_P\sum_{i<j}|X_i-X_j|^{-1},\qquad I(\rho)=\int\rho^{4/3}.
$$

Then $C(N)=\sup_P (D(\rho)-E(P))/I(\rho)$. Each admissible trial measure
gives a lower bound without needing to solve the optimal transport problem
at fixed density. In particular, numerical convergence of the search is
not a premise of the proof.

## A permutation of equal-mass intervals

Write $R:[0,N]\to[0,\infty)$ for the quantile of enclosed charge. In each
file, interpolate linearly through $(T_j/Q,R_j)$, with $R_0=0$ and both
coordinates strictly increasing. Set $Q=3\cdot 2^{38}$ and $M=1536$.
Divide $[0,1]$ into $M$ equal pieces and $[0,N]$ into $MN$ equal bins of
length $1/M$. The integers $b_{ki}$ in the $M\times N$ array of bin labels
are a permutation of $0,\ldots,MN-1$. Give each entry a sign $s_{ki}=\pm1$
and a unit vector $e_{ki}$ obtained by normalizing its stored direction.
For $k/M\le u<(k+1)/M$ set

$$
\tau_i(u)=\frac{b_{ki}+\mathbf1_{s_{ki}<0}}{M}
              +s_{ki}(u-k/M).
$$

The stored `start` is $(b_{ki}+\mathbf1_{s_{ki}<0})Q/M$ and `speed` is
$s_{ki}$. Reversing an interval changes no mass. For every integrable $f$,

$$
\int_0^1\sum_i f(\tau_i(u))\,du
 =\sum_{k,i}\int_{b_{ki}/M}^{(b_{ki}+1)/M} f(t)\,dt
 =\int_0^N f(t)\,dt.
$$

Take $u$ uniform, apply **one common** independent Haar rotation to the
points $R(\tau_i(u))e_{ki}$ and uniformly permute the labels. This defines
a symmetric law, preserves all pair distances and makes the directions
individually uniform conditional on $u$. The identity above therefore gives
the prescribed radial one-body density. Endpoints can be assigned arbitrarily
on a null set. The official checker verifies coverage independently by an
integer sweep; no approximate marginal constraints are used.

## Reassignment beyond the SGS coupling

In the Seidl–Gori-Giorgi–Savin (SGS) construction, the cumulants run
$u,2-u,2+u,4-u,\ldots$, with one particle per unit shell. We instead
optimize the *matching* of bins across configurations. At a fixed profile
let $r_b=R((b+1/2)/M)$. Choose one active index $i_k$ per row. Keeping all
other entries fixed gives the cost of assigning row $l$'s active bin to
row $k$:

$$
A_{kl}=\sum_{j\ne i_k}\left|r_{b_{l i_l}} e_{k i_k}
                      -r_{b_{kj}}e_{kj}\right|^{-1}.
$$

The midpoint energy of the new matching is a constant plus
$M^{-1}\sum_k A_{k,\sigma(k)}$. A Hungarian-type linear assignment therefore
minimizes this discrete subproblem over permutations $\sigma$; subtracting
one constant per column leaves the minimizer unchanged. The identity is
feasible. This argument concerns the **midpoint** energy only. Even a
suboptimal assignment preserves the exact marginal.

In a single-rank sweep all $i_k$ coincide. In a mixed sweep each row offers
one of two neighbouring ranks; bins can cross unit-shell boundaries, so a
configuration can have zero particles in one shell and two in another.
Sorting each row together with its directions only relabels particles.
Subdivision replaces every bin by its consecutive sub-bins in forward or
reverse order, still a permutation. In contrast, at $N=2$ we retain the
antipodal map $(u,2-u)$ and optimize only the density.

The departure from SGS can be read directly from the integer certificates.
Count rows for which the sorted list of $\lfloor b_{ki}/M\rfloor$ is not
$(0,\ldots,N-1)$. Out of 1536 rows there are **672, 824, 1504 and 1536**
such rows for $N=3,4,10,60$ respectively. Shell occupancies are unchanged
by rotations, label permutations or a reparametrization of $u$ preserving
its law; positive mass on these rows rules out an SGS representation for
the same density.

## How the trials were found

The starting quantile is the inverse regularized gamma CDF of shape $7/2$,
corresponding to $\rho(r)\propto\sqrt r\,e^{-r}$, with the last probability
cut off at $1-10^{-10}$. The search evaluates a cosine-spaced grid in
binary64 with NumPy: it sets `angles = np.linspace(0., np.pi, K + 1)` and
applies `np.rint` to `N * Q * np.sin(angles / 2)**2`. The stored integers
$T_j$, not an exact rounding formula involving $\pi$, define the knots of
the certified quantile. With $w_j^0$ the initial radial increments, use the
positive parametrization

$$
R_{j+1}-R_j=w_j^0\exp\left(\sum_{m=1}^d c_m
                   \cos(m\pi(j+1/2)/K)\right).
$$

This is a smooth Chebyshev correction to log increments, not an assumption
of smoothness about the submitted piecewise-linear profile. For $N\le10$,
$(K,d)=(6144,72)$; for $60$, $(3456,36)$. The constant mode is redundant by
scale invariance. Optimize the coefficients by bounded L-BFGS using a
common Gauss grid for $D-E$, the closed form for $I$, and analytic
derivatives through linear interpolation and cumulative summation.

For fixed midpoint radii, the tangential gradient in direction $e_i$ is

$$
(\mathrm{Id}-e_i e_i^T)\sum_{j\ne i}
\frac{r_i r_j e_j}{|r_i e_i-r_j e_j|^3}.
$$

Limited-memory quasi-Newton steps followed by normalization relax the
angles. Multistart minima are retained separately by row and used to seed
other rows. We alternate angle relaxation, radial optimization and assignment.
Signs are chosen by coordinate descent on the mixed second-order pair
terms in the within-bin radial variations. The final fourfold subdivision
allows the directions to vary on a finer grid. None of the optimizer's
quadrature, differentiation, sign heuristics or stopping rules certifies
the displayed bounds.

## Verification of the continuous integrals

Let $t_j=T_j/Q$, $\Delta t_j=t_{j+1}-t_j$ and
$\sigma_j=\Delta t_j/(R_{j+1}-R_j)$. The radial density on this interval is
$\rho(r)=\sigma_j/(4\pi r^2)$. Newton's shell theorem counts the interaction
of each shell with its interior once, giving $D=\int_0^N t/R(t)\,dt$.
Consequently

$$
D=\sum_j\sigma_j\left[(t_j-\sigma_j R_j)\log(R_{j+1}/R_j)+\Delta t_j\right],
\quad I=3(4\pi)^{-1/3}\sum_j\sigma_j^{4/3}(R_{j+1}^{1/3}-R_j^{1/3}).
$$

The first logarithmic term is zero by direct integration from the origin.
The integrable central singularity does not require a core cutoff.
The checker treats the parsed binary64 numbers as the data, uses rational
arithmetic for rational parts and bounds the transcendental evaluations
with 80-digit decimal arithmetic.

For $E$, cut every piece where any cumulant crosses a knot. Each relative
position on a resulting interval is $X(v)=X_0+Vv$. For $h=1/|X|$, the
Legendre generating function bounds $|h^{(4)}|\le24|V|^4/|X|^5$.
On a cell of length $s$ the two-point Gauss error is at most
$s^5\sup|h^{(4)}|/4320$. The checker encloses the minimum distance, widens
binary64 operations outwards, and bisects as needed. Successful verification
thus supplies an upper enclosure $E_+$ for the actual continuous coupling.
All numerators here are positive. With the corresponding $D_-$ and $I_+$,

$$
C(N)\ge\frac{D-E}{I}\ge\frac{D_- - E_+}{I_+}.
$$

The checker floors this last quantity to 15 decimal places, then reports a
binary64 lower value. The JSON `ratio_upper` concerns the **same trial**,
not an upper bound on $C(N)$. The printed component diagnostics are rounded
for display; recomputing a certificate by subtracting them would not be valid.

## References and normalization

- M. Seidl, P. Gori-Giorgi and A. Savin, Phys. Rev. A **75**, 042511 (2007):
  radial co-motion construction.
- M. Seidl, S. Vuckovic and P. Gori-Giorgi, Mol. Phys. **114**, 1076 (2016),
  arXiv:1508.01715, Eqs. (60), (63)–(64). Multiply the exchange-normalized
  ratios there by $A_3=(3/4)(3/\pi)^{1/3}$ to use the present units.
- M. Seidl, T. Benyahia, D. P. Kooi and P. Gori-Giorgi, arXiv:2202.10800,
  Tables 1.4–1.5: finite-particle comparisons in $C$ units.
- The supplied task statement and the unmodified `tests/check.py`, built-in
  records `5a39e0d829d5`: numerical comparison lines and certification rules.
