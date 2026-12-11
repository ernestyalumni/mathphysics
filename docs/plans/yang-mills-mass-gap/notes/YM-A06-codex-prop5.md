# YM-A06. Dyadic transverse growth of vortex free energy

Codex, December 11, 2026. Proposition 5 of YM-R118, Section 5, has an
abstract kernel check. `YMA06.proposition_five` starts from **one** seed
inequality, the two named structures below, and symmetry of the vortex
under transverse exchange. All four size estimates, including the estimate
at the current plane used outside the old grid, are derived in the check.
The lattice interpretation of the structures and the physical-scale seed
retain their existing status.

## Statement and hypotheses

Write $D_i$ for doubling side $i$, $p_i F(x)=2F(x)-F(D_i x)$, and
$\delta=F-F^v$. Let $t$ be any positive lattice length. For every integer
$k\ge0$, set $n=2^{k+3}t$, $w=2^{2k+5}t$ and $r=100^{-4^k}/3$.
For every $i,j\ge1$, set $a=2^it$ and $b=2^jt$. The formal conclusion is

$$
\delta(n,2n,a,b)\le
\max\{1,a/(2w)\}\max\{1,b/(2w)\}\,(51/25)\,r .
$$

The factors involve ordinary real division. The exponents permit
arbitrarily large, unequal transverse lengths and include equality with
$2w$. The old-grid ceiling $2.01r$ in the prose after the proposition
applies when **both** sides are at most $2w$. The area condition
$ab<4w^2$ alone also admits long, thin rectangles, for example
$(a,b)=(2t,4w)$, whose factor in the displayed theorem is two. In the exported declaration the input functions are real on four
natural coordinates. The assumptions are the following.

- `YMR112W.Hyp F` supplies permutation symmetry, cost nonnegativity,
  own-side monotonicity, and the gated quadratic estimate for the first
  side. Its other-axis forms follow from permutation. Its definition and
  `YMR112W.seed_all_widths` are imported from YM-R112.
- `YMR118.Hyp F Fv rho` supplies $F^v\le F$, the two nonnegative
  untwisted transverse costs, the two transverse positive-trace cost
  estimates for $F^v$, the three stated bounds between $\rho$ and
  $\delta$, and the base and plane steps for $\rho$. The ten fields and
  their proposed Wilson identifications are set out in the YM-A05r review.
  The present theorem consumes the fields as hypotheses.
- $p_1 F(t,2t,2t,2t)\le1/80$ is the complete numerical seed. It concerns
  the short side $t$ and the *full* untwisted partition function. The
  vortex exchange is an equality $F^v(n,2n,a,b)=F^v(n,2n,b,a)$ for
  positive $a,b$. The theorem asks for that equality on every plane of
  the shape $(n,2n)$, including the planes at the indicated scales.

The antecedents inherited from YM-R112 and YM-R118 use functions on all
natural side lengths, zero included. Restricting the conclusion to
positive boxes and extending the physical functions by zero off that
domain is the convention in YM-A05r. A paper proof about the Wilson
integral and a kernel theorem about these functions are distinct claims.

## Checks against the four steps of the paper proof

| Step in YM-R118, Section 5 | Kernel declaration and scope |
|---|---|
| (i) Initiate $c(w)=p_3 F^v(w,2w)$ | `YMA06.initial_cost` proves $c(w)\le p_3 F(w,2w)+\delta(2w,2w)$ from $\delta(w,2w)\ge0$ and the doubling identity. The two plane sides are suppressed here and below. An arithmetic Lean example witnesses failure of this implication when its sign is removed. |
| (ii) Propagate the small rectangular cost | `YMA06.twoDir` constructs the two-direction structure for the transverse vortex function. `YMA06.rectangle_geometric` gives $c(2^jw)\le Q(12Q/5)^j$ under $c(w)\le Q\le1/19$. |
| (iii) Sum the square errors | `YMA06.squares` carries a residual $9c(2^jw)^2/10$ at each step. `YMA06.square_tail` separately proves summability of the paper's positive normalized errors and $\sum_{j\ge0}4^{-j-1}(2s_{j+1}+c_{j+1})\le 0.9Q^2$. Here $s_j$ is the square cost at $2^jw$. The non-strict inequality includes $Q=0$. No summability or tail bound appears in the hypotheses. |
| (iv) Extend a square to arbitrary dyadic rectangles | `YMA06.long_rectangle` treats $b=2^m a$, $a=2^{i+1}w$, including $m=0$. `YMA06.from_grid` uses transverse exchange for the other ordering, handles the old widths and single long side, and converts the dyadic powers to the two maxima. |

The extra sentence after Proposition 5 concerns **convergence** of
$\delta(n,2n,a,a)/a^2$ along the square sequence. Its proof in YM-R118g,
Section 8.5, controls errors on both the untwisted and twisted
free energies. The kernel declaration above proves the stated upper
bound and the normalized square-error tail for the vortex. The separate
convergence assertion retains its paper-proof status.

## From the seed to the size conditions

`YMA06.c1_from_seed` handles the closest numerical comparison separately:
at $k=0$ each enlargement factor is at most seven and the cost is at
most $49/(40\cdot256)<1/200$. At larger $k$ a power-of-two bound suffices.
`YMA06.c23_from_seed` bounds both transverse costs at the successor
plane. `YMA06.c4_from_seed` bounds the fourth cost at the present plane,
and transverse exchange supplies the third. Each proof permutes the
relevant side to the first direction and iterates the sharp estimate
starting from `YMR112W.seed_all_widths`. In both transverse cases the
resulting cost is at most $2^{-24\cdot4^k}\le r^2$.

`YMA06.proposition_five_of_costs` shows how the four estimates enter
`YMR118.all_widths` and the new all-size result.
`YMA06.proposition_five` discharges them from the seed. Thus neither
a bound on a large transverse box nor the desired product estimate has
been inserted as an assumption.

## Evidence and review status

The sources, independent replay script, exact input hashes, Lean version,
and axiom reports are in `ledger/evidence/YM-A06/`. The final theorem and
the tail check depend on `propext`, `Classical.choice`, and `Quot.sound`.
The abstract implication is **kernel-checked**. A different-family
statement review and replay are owed. Establishing the seed at a fixed
positive physical scale along cutoff removal is a separate open problem.
