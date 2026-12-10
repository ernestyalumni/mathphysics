# YM-R118r — Independent review of the wide-torus area law

## Result

**Interim verdict.** Lemma 1 passes independent derivation. There is a substantive correction to the claimed limitation on narrow tori. The remaining checks are in progress.

## Labels

The following derivations are paper arguments (**conjectured** under the program's truth standard).

## Evidence

### Independent derivation of Lemma 1

Let the two log traces at dyadic times be $f_s,g_s$, let $d_s=f_s-g_s$, and set $u_s=2f_s-f_{s+1}$ and $v_s=2g_s-g_{s+1}$. Both costs are nonnegative. Direct subtraction gives $d_{s+1}=2d_s-u_s+v_s$. In particular $v_0=Q-2d_0\le Q$ for $Q=u_0+d_1\le1/9$. The twisted sharp estimate now gives $v_1\le(29/50)Q^2$. Whenever $v_s\le1/9$ the same estimate gives $v_{s+1}\le(29/450)v_s\le v_s/15$. This preserves the hypothesis. With $h=15/29$, the equality $1+h/15=2h$ gives $d_{s+1}+hv_{s+1}\le2(d_s+hv_s)$. Starting at $s=1$, discarding the final nonnegative term gives $d_i\le2^{i-1}(d_1+3Q^2/10)$ for $i\ge1$. The sharper starting invariant $v_s\le29/4050$ used in YM-R118 also works.

### A stronger width induction

Keep every dyadic width in $I_k=[2t,2w_k]\cap\{2^jt:j\ge1\}$. The base uses (C1) and (B) throughout $I_0^2$, since both width factors in the upper bound are nondecreasing. The plane step supplies $D$ on $I_k^2$ at the new plane. Only $J=\{4w_k,8w_k\}$ is new. For $b\in I_k$, (C2) still holds by the width factor in $(\star)$, so growing the third side gives the usual $4(D+0.3Q^2)$ on $J\times I_k$. This bound also covers $I_k^2$. For any $a\in I_k\cup J$, (C3) holds by the same factor bound, and the input at $(a,2w_k)$ has just been obtained. Growing the fourth side gives the usual closing bound on $(I_k\cup J)\times J$. Together these bounds cover $I_{k+1}^2$. This uses monotonicity only of the explicit majorants. In particular $a=b=2n_k$ is admissible, so the very same loop estimate applies on periodic four-dimensional cubes. Cubic symmetry gives all six coordinate-plane orientations on this sequence.

## Not done / not checked

The independent numerical checks and the audit of the remaining source implications are in progress.
