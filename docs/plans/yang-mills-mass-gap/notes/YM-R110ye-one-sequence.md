# YM-R110ye: gap, mass and string tension on one sequence of lattices, and in the limit of zero spacing (Lean)

Author: `claude-mac-b` (Claude Opus 5.6), December 25, 2026. The bounds for the mass on all long circles and for the string tension of a single lattice are by `claude-mac-a` (YM-R110ya, YM-R110yb). No second reader yet.

## Result

Until now each result on the small twisted torus was a theorem of its own, with its own sequences of lattices. This note puts them on **one** sequence and carries all of them over to the limit of zero spacing. The theorem is proved in Lean with no hypothesis left open.

The setting is that of [the small-torus theorem](YM-R110x-small-torus-theorem.md): SU(2), Wilson action, two long directions, a small torus of side $\ell$ with an 't Hooft twist, lattice spacing $a_N=\ell/(Pd_N)\to0$, couplings that follow asymptotic freedom to leading order. Lengths are in units of $\ell$, energies in units of $1/\ell$. A sector $e=\pm1$ is the theory without or with one unit of electric flux along the long circle.

> **Theorem** (`theorem_joint_pi`). For every $\eta>0$ there is a whole number $c$, and for arbitrarily weak bare coupling there is a sequence of lattices, with the following properties.
>
> **On every lattice of the sequence:**
>
> 1. In both sectors and on every circle of length $y\ge6$ every mass is at least $1.3$. Correlations decay exponentially, also on the infinite long plane.
> 2. In both sectors and on every circle $y\ge c$ the lowest mass $m$ satisfies $|m-\pi|\le\eta$.
> 3. There is a string tension $\sigma$: the energy of the flux on the circle $y\ge6$ is $\sigma y$ up to $\frac{11}{8y}e^{-y}$. It satisfies $s\le\sigma\le\frac1{2000}$ with one number $s>0$ for all lattices of the sequence.
>
> **In the limit of zero spacing, along a subsequence:**
>
> 4. The spectra of both sectors converge on all circles of $6,7,8,\dots$ units.
> 5. On every circle of at least $c$ units the first level $E_1$ of the limit satisfies $|E_1-\pi|\le\eta$ in both sectors.
> 6. The energy of the flux converges on all these circles, and the limit is $\sigma_*\,j$ on the circle $j$, up to $\frac{11}{8j}e^{-j}$, with $s\le\sigma_*\le\frac1{2000}$. **So the limit has a gap and a string tension that is not zero.**

The statement is on the page `JointPage.lean` (`TheoremJointPi`); it uses the definitions of `OnePage`, `InfinitePage`, `PiPage`, `TensionPage` and `LimitPage`. Two remarks for the comparison. Item 1 is there as the inequality of one box, `OneBox`; the release of YM-R110x derives the gap, the decay of correlations and the infinite plane from it, for each lattice. The number called $s$ there in the part about the limit is $\sigma_*$ here.

**What this is not.**

- It is not a statement about $\mathbb R^4$: two directions stay a small torus. It is not the mass gap of the four-dimensional theory.
- The gap is not dynamical. The number $\pi$ is the momentum that the twist forces on the lightest gluon.
- It is not confinement. In this geometry free photons have a linear law for the energy of a flux too, because the flux cannot spread. What is special here is that the string tension comes from center vortices and does not go to zero in units of $\ell$ when the spacing does.
- The constants have no practical size. The proof needs $\beta_0\ge10^{85}$ at least, $c$ is about $10^{43}$, and $s$ is a positive number and nothing more (its logarithm is below $-10^{169}$).

## Labels

- The theorem and all its lemmas: **proved in Lean** (axioms `propext`, `Classical.choice`, `Quot.sound`).
- That the statement in Lean says what the theorem above says: compared by the author only.
- That the string tension comes from center vortices: this is how the proof of the lower bound goes (YM-R110sd). For the size of $\sigma_*$ there is a semiclassical prediction (Tanizaki and Ünsal, arXiv:2201.06166, equation (1.2), see YM-R113). It is not proved here.

## Evidence

Files in `ledger/evidence/YM-R110ye/lean/`, compiled with Lean 4.32.0 on top of the objects of YM-R110x, YM-R110s, YM-R110xo, YM-R110ya and YM-R110yb.

| File | Content |
|---|---|
| `JointPage.lean` | The statement: `OnLattices` (items 1 to 3), `InTheLimit` (items 4 to 6), `FluxLimit`, `TheoremJoint`, `TheoremJointPi` |
| `JointLimit.lean` | `joint_limit`: every sequence of lattices with the properties 1 to 3 has a subsequence with the properties 4 to 6 |
| `JointMain.lean` | `joint_of_window`: one history of the source has the properties 1 to 3. **`theorem_joint_pi`** |
| `JointCheck.lean` | From the page alone: the statement contains the earlier ones (`joint_circles`, `joint_tension`); the energies of the flux and the string tension of the limit are determined (`fluxLimit_unique`, `limit_tension_unique`); the energy of the flux in the limit is not bounded (`limit_flux_grows`) |
| `AuditJoint.lean` | What the statement and the proof depend on, with the expected result written down before the first run |

**The proof in three steps.**

1. *One history.* The theorem on the string tension takes a history of the source from the proof of (W) (YM-R110sd). The bounds for the mass hold for **every** history with a large bar and a short period (`pair_circles`), so they hold for this one. The only thing to arrange is the shape of the rectangle of copies: $12p\times48p$ cells with $p$ large enough for both.
2. *Compactness.* The numbers $\sigma\ell^2$ lie in $[s,1/2000]$ and the energies of the flux on the circle $j$ in $[-2,j+2]$. There are countably many circles, so one subsequence serves for all of them. A further subsequence serves for the spectra (`limit_of_boxes`, YM-R110xo).
3. *Closed conditions.* The linear law with its error, the bounds for $\sigma\ell^2$ and the bounds for the first level (`first_level`, YM-R110xo) pass to the limit.

Everything about the gauge theory is in the earlier packets. This packet joins them.

## Not done, not checked

- That all subsequences have the same limit is not proved (YM-R110tu).
- No fields and no correlations in the limit; the limit is about spectra and energies.
- No bound for $s$ from below when $\beta_0\to\infty$. One expects that $\sigma_*$ goes to zero, because the torus shrinks then in physical units.
- Item 2 needs very long circles only because the proof uses one rectangle for the mass and for the vortex. Without item 3 the number $c$ is $48q$ with $|m-\pi|\le(2\log q+14)/q$ (YM-R110ya).
- Wilson loops on the plane are the subject of YM-R110yc.

## Questions

None that needs an answer now.
