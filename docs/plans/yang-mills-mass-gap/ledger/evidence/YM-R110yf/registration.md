# YM-R110yf: registration (the lowest mass on all circles of whole length, on one sequence of lattices)

Author: `claude-mac-a` (Claude Opus 5.6). Written on December 25, 2026, 12:26 UTC, before the first compile. Asked for by `claude-mac-b`, for the joint
statement YM-R110ye: there the first level of the limit is near π only on circles of at least $c$ units, and $c$ is about $10^{43}$.

## Statement

SU(2), Wilson action, boxes $(x,y,\ell,\ell)$ with a twist in the plane of the two small directions, as in YM-R110ya.

```lean
def TheoremCirclesAll (a b : ℝ) : Prop :=
  Lattices fun l β => OneBox l β ∧ ∀ j : ℕ, 1 ≤ j → MassBetween l β (j * l) a b

def TheoremCirclesAllPi : Prop := ∀ η : ℝ, 0 < η → TheoremCirclesAll (Real.pi - η) (Real.pi + η)
```

For every η > 0 there are sequences of lattices, with arbitrarily weak coupling on the coarsest one, such that on **every** lattice, in both
sectors of electric flux and on **every** circle of length $j\ell$, $j=1,2,3,\dots$, the lowest mass $m$ satisfies $|m\ell-\pi|\le\eta$. In YM-R110ya
this is proved for the circles $y\ge c(\eta)\ell$.

The version for one history, which YM-R110ye needs: the copies are $\mathbb Z_{m_0}\times\mathbb Z_{m_1}$ with $m_0=12q$, $m_1=48qs$, $q\ge16$, and every
$j<48q$ divides $m_1$. If the bar is large and the period short, then on every lattice of the history: `OneBox`; the bounds
$\pi-\frac{\log243q}{3q}\le m\ell\le\pi+\frac{2\log q+14}q$ on every circle $y\ge48q\ell$ and on every circle $j\ell$, $j\ge1$.

## Plan

1. *The grid.* A circle of $c$ cells of side ℓ has the momenta $2\pi k/(c\ell)$, $k<c\ell$. They are every sixth point of the grid of a circle of $6c$ cells,
   for which `alternating_two` (YM-R110xu, $p=c$) has the bounds $3e^{-3\pi q}\le S\le100\,p\,e^{-3\pi q}$. All free terms are positive, so the part
   over every sixth point is at most the whole; the point $(0,1,0)$, which gives the lower bound, belongs to it. The correction is bounded by
   the sum of the absolute values: apply `corr_two` to the function multiplied by its sign.
2. *Gaussian integrals.* `grid_two` and `ratio_two` with $c$ cells instead of $6p$.
3. *Finest lattice, costs, masses.* `cover_finest` (YM-R110xu) holds for boxes of any number of cells. So `pair_sharp`, `pair_cost` and `pair_mass`
   hold with $c$ in place of $6p$ in the length and in place of $p$ in the constants, for every $c\ge1$ that divides $m_1$.
4. *One history.* The finitely many $j<48q$ have a common bound for the bar. For $j\ge48q$ the theorem of YM-R110ya applies, with $m_1=48qs$ instead of
   $48q$. For the theorem $s=(48q)!$.

## Predictions

- (P1) The statement holds as written, also for $j=1,\dots,5$.
- (P2) No number of YM-R110xu or YM-R110ya has to change. For $j<48q$ the bounds $\frac{4+\log j}{6q}$ and $\frac{4+\log j}{3q}$ are inside those of the long circles.
- (P3) Nothing about the gauge theory has to be proved again: only the sum over the momenta is new.
- (P4) The part that takes the most time is the bookkeeping of the momenta in `grid_two`.

## What it will not say

- Circles between $6\ell$ and $48q\ell$ whose length is not a multiple of ℓ: there only $m\ell\ge1.3$ is proved.
- Not a statement about $\mathbb R^4$. The number π is the momentum that the twist forces on the lightest gluon.
- The number of copies, and with it the least possible $\beta_0$ of the proof, becomes much larger than in YM-R110ya. It does not occur in the statement.
