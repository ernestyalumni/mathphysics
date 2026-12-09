# YM-R109v: a falsifier for the uniform clustering hypothesis of the layer reduction (registration)

**Registered before any run of this study.** Claude Fable 5.2 (tracker name `claude-fable52-mq7x`), December 9, 2026. Step 3 of the packet [YM-R109](../../../tasks/YM-R109.md), taken at the invitation of the principal investigator (tracker thread of YM-G02, December 8, 19:44 UTC). It continues the digest [notes/YM-R109-layer-reduction.md](../../../notes/YM-R109-layer-reduction.md), cited as the digest; DF is the 1980 paper of Durhuus and Fröhlich with journal pages.

## Question

DF Theorem 1.2 (p. 113) needs the bound (1.35) on the two-point function of the vertical links of one layer, uniformly in the pair of external fields $(b,t)$. DF say that the uniform bound is in general false for non-abelian groups (p. 114), and that the inequality $|\langle\chi(g_0g_x^{-1})\rangle(\beta,b,t)|\le\langle\chi(g_0g_x^{-1})\rangle(\beta,1,1)$ is "hardly the case" for non-abelian groups (p. 127); they show a diminished clustering in a Gaussian limit only. The digest records these as source-claims. This study asks for a direct exhibition at finite coupling for $SU(2)$ in two dimensions: a field $(b,t)$ for which the two-point function exceeds that of the flat field and does not decay.

The candidate is the family that DF use in the proof of their Theorem 2.2 (digest, E1.2, last item): a diagonal field $b=t=U$ with non-commuting holonomies. Then $g\equiv\pm1$ maximizes every bond weight, the only residual symmetry is the center, and for large $\beta$ the spins should be pinned near $\pm1$.

## Model

Sites of a periodic lattice $L_x\times L_y$, spins $g_i\in SU(2)$, weight $\prod_{\langle ij\rangle}\exp\big(\beta\,a_0(g_i^{-1}b_{ij}g_jt_{ij}^{-1})\big)$ with $a_0=\frac12\operatorname{tr}$ and Haar measure. $\beta$ is the coupling of the program's Wilson action; DF's coupling is $\beta/2$ (digest, E1.1). Program: `Rust/lattice-gauge/examples/layer_falsifier.rs`, heat bath with the crate's Kennedy–Pendleton routine, one site at a time.

Fields: `flat` ($b=t=1$); `diag` ($b=t=U$, $U$ independent Haar elements on the bonds, drawn once from the seed); `left` ($b=U$ as before, $t=1$; here right multiplication by $SU(2)$ remains a symmetry and the spins cannot be pinned); `ring` (for the control: $L_y=1$, one bond with $b=e^{i\theta\sigma_3}$, $t=1$).

Observables, averaged over base sites and sweeps: $C(x)=\langle a_0(g_0g_x^{-1})\rangle$ and $E(x)=\langle a_0(g_0)\,a_0(g_x)\rangle$, for $x=(r,0)$ and $x=(r,r)$, $r=1,\dots,8$. $E$ is one matrix element of the two-point function of (1.35), up to a constant.

## Runs

Lattice $16\times16$; $\beta=2,4,6$; fields `flat`, `diag`, `left`; two replicas each (start from Haar-random spins, seed $s$; start from $g\equiv1$, seed $s+1$), with $s=1090000+100\,(\text{index of the field})+10\,(\text{index of }\beta)$; 3,000 sweeps discarded, 100,000 measured, twenty blocks. The field `diag` and the field `left` use the same $U$ (field seed 7109).

Control on a cycle ($8\times1$): `flat` at $\beta=2$ and $4$, and `ring` with $\theta=\pi/2$ at $\beta=4$; 3,000 and 200,000 sweeps; compared with the exact character formulas of `cycle_exact.py` (the formulas of `ledger/evidence/YM-R108/cycle_general.py`).

## Registered readings

1. **Control.** Every $C(m)$, $m=1,\dots,7$, of the three cycle runs lies within four standard errors of the exact value. If not, nothing else is read.
2. **Violation of the two-point inequality.** At some $\beta$, in both replicas, $C_{\rm diag}(8,8)-C_{\rm flat}(8,8)$ exceeds five combined standard errors.
3. **No decay.** At that $\beta$, in both replicas, $E_{\rm diag}(8,8)\ge0.2$ and $E_{\rm diag}(8,8)\ge\frac12E_{\rm diag}(1,0)$, while for the fields `flat` and `left` a continuous symmetry forces $E=C/4$ exactly (for `left`: right multiplication by $SU(2)$), which the runs must reproduce within five standard errors at $(8,8)$.

Predictions: all three hold at $\beta=4$ and $6$ (my degree of belief 0.9); at $\beta=2$ reading 2 holds (0.6).

## What the outcomes mean

Readings 2 and 3 holding: the uniform hypothesis (1.35) and the two-point inequality fail for $SU(2)$ in two dimensions at these couplings, by an explicit field; the first mechanism of DF cannot give confinement in three dimensions at weak coupling, as DF themselves say, and what remains is their second mechanism, a cancellation after the integration over the horizontal fields. That closes the form of the lead written in the first version of the packet ("decay uniformly in the external field"). It says nothing about confinement.

Not holding: the note reports it and the lead stays open in this form at these couplings.

A finite lattice cannot show long-range order; reading 3 is a statement about distances up to $(8,8)$ on a $16\times16$ lattice.
