# YM-GLUE6p. A reveal order that separates the Wilson corner masks

## Result

One fixed neighbor order in GLUE6j removes the exact eight-pin mask of GLUE6o at every noninitial node, in all coordinate permutations. It also removes every subset. For masks with up to two extra pins, at most three child positions remain possible. If the parent already has two negative singleton pins, none remain.

This is a bound on the deterministic tree used to propagate **actual** Wilson conditional variances. It gives conditional budgets for the reflected moments, including \(4/77\) on one exceptional family and \(1/88\) elsewhere with strict slack. It does not bound those moments at the target coupling.

## Labels

**Conjectured** pending independent paper review. No numerical experiment. The order changes the sufficient comparison, leaving the measure and all transfer observables unchanged.

## Evidence

I used the full-neighbor rule of GLUE6n at 7de58dc1f and the lower-bound shape of GLUE6o at 9bd65607e.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '31,77p' "$N/YM-GLUE6n-weighted-masks.md"
sed -n '19,39p' "$N/YM-GLUE6o-antipodal.md"
~~~

### 1. Forced pins in a child

All coordinates are cell indices, on the fitting grids of GLUE6ja with at least six cells in every direction. Write \(E=\{-1,0,1\}^4\setminus\{0\}\). For a node centered at \(C\), let \(P\subset E\) be the previously pinned neighbor offsets and \(N=E\setminus P\). This note uses \(P\) locally. Use all free neighbors in the martingale, with the order below restricted to \(N\). There is no pruning.

For any permutation \(t,x,u,v\) of the four positive coordinate steps put
\[
 D=\{t,-x,-u,-v,t-u,t-v,t-x-u,t-x-v\},\qquad
 r(P)=\min_D |P\setminus D|.                                    \tag{1}
\]
The time coordinate of the actual lattice stays fixed. The permutations label geometric templates. These are permutations of axes, without independent sign flips of link-anchor conventions. The proof even works if each \(D\) is enlarged by the other offsets of the form \(t-i\) or \(t-i-j\) with \(i,j\) distinct and different from \(t\). Every allowed nonzero offset with a positive coordinate has a **single** positive coordinate at \(t\), and at most two negatives. Pure negatives are restricted to singletons.

For a child step \(a\in N\), let \(P_a\) be the local pin offsets of the child. For a fixed order \(\prec\) on all 80 displacements, the following set is mandatory:
\[
 F_a=\{-a\}\cup\{b-a:\ b\in E,\ b\prec a,\ b-a\in E\}
                       \ \subseteq P_a .                         \tag{2}
\]
The parent is pinned. Any earlier adjacent position was either pinned before the row or was revealed before this child. Both cases force its pin. A later position contributes only if it was already pinned. Additional pins outside the parent box can only increase the count outside a given \(D\). This argument needs no independence and no choice based on the pin values.

### 2. A fixed order

Write \({\bf j}=(1,1,1,1)\). Visit offsets by the following list.

1. Start with \(-{\bf j}\).
2. Visit the six pure negative pairs \(-e_i-e_j\), starting with a complementary pair of supports, for example \(\{1,2\}\) and \(\{3,4\}\).
3. Visit the four pure negative triples, then the four pure negative singletons.
4. Visit all remaining offsets by increasing number of positive coordinates.

Use any fixed tie order after the displayed requirements. At every node skip the already pinned entries. The positions in the following statement are always in the original list, even when some entries have been skipped.

**Claim.** At the first position \(r(P_a)\ge1\). At the next two \(r(P_a)\ge2\). At all other positions \(r(P_a)\ge3\).

For \(-{\bf j}\) the parent gives a full positive offset. For a negative pair on \(\{i,j\}\) the parent gives the positive pair and \(-{\bf j}\) gives its complementary negative pair. Both are forbidden for every \(D\). Each pair after the first two intersects both initial supports in one coordinate. Those earlier positions give two mixed offsets whose positive coordinates are distinct. At least one is forbidden, giving the third extra pin. A negative triple has its positive triple from the parent and three distinct positive singletons from its constituent negative pairs. At least two singletons are forbidden. A negative singleton sees three pure negative pairs from earlier negative triples containing its index.

For clarity consider any remaining step \(a\) with positive, negative and zero coordinate sets \(I,J,K\) and counts \(p,n,z\). Use the parent and all earlier pure negative points whose supports avoid \(I\). Their contributions in (2) are exactly, for this selected sublist,
\[
        -{\bf1}_I +{\bf1}_A-{\bf1}_B,\qquad A\subseteq J,\quad B\subseteq K .
                                                                    \tag{3}
\]
Indeed take the earlier negative point with support \((J\setminus A)\cup B\), taking the parent for empty support. Here \({\bf1}\) denotes an indicator vector. These are distinct nonzero offsets.

* For \(p=1\) the choices \(A=\varnothing,\ B\ne\varnothing\) already give \(2^z-1\) forbidden negatives. This suffices for \(z\ge2\). For \(z=1,n=2\) add both choices with \(A=J\). For \(z=0,n=3\), the subsets \(A\) of size at least two give four forbidden offsets.
* For \(p=2\), all \(2^z\) choices with empty \(A\) are forbidden. When \(z=1,n=1\), use also \(A=J,B=K\), with three negatives. When \(z=0,n=2\), add \(A=J\) and at least one of the two singleton choices for \(A\), since their positive coordinates differ.
* For \(p=3\) both offsets in (3) have at least three negatives. An earlier positive singleton supported in \(I\) also gives a distinct offset with at least two negatives and, when \(J\) is nonempty, one positive. To ensure a third **forbidden** offset when \(J\) is nonempty, use instead an earlier mixed step with the same negative set \(J\) and just one positive in \(I\). Its difference is a pure negative pair. For \(J=\varnothing\) the positive singleton itself gives that pair.
* For \(p=4\) the earlier four positive singletons give four pure negative triples.

This proves the claim using only compulsory pins. In particular no noninitial mask is a subset of any \(D\). The earlier GLUE6o construction used a different valid order.

### 3. Excluding successive exceptional rows

Suppose the current \(P\) contains at least two different pure negative singletons. Only the first three positions require further checking. For \(a=-{\bf j}\) the two pins give two distinct positive triples in \(P_a\), on top of the full positive offset. For a negative pair, if either singleton lies outside its support, that pin gives an offset with two positives and one negative, in addition to the two mandatory forbidden pairs. Otherwise the two singletons yield distinct positive singleton offsets, at least one forbidden. Thus every child has \(r(P_a)\ge3\).

Call a row exceptional if
\[
        r(P)\le2\quad\text{and}\quad
        P\text{ contains at least two pure negative singletons}.   \tag{4}
\]
There are at most three exceptional children in any row and none in an exceptional row. Each noninitial exceptional row has at least three pins since the first three positions also force a nonsingleton. It has at most 77 free neighbors. This family includes all supersets of \(D\) with one or two extra pins. No condition on the candidate exit cell \(t-x\) is needed for the counting bound. The GLUE6o witness itself requires that exit to remain free.

### 4. Conditional survival budgets

Let \(b_P\) denote the root bound per mask as in GLUE6n (1), for example via the GLUE6ja reflected product on one common grid. Apply GLUE6n (4) with weight \(K\ge1\) on exceptional rows and one elsewhere. If \(n=|N|\) and \(j_P\) is an upper bound on the number of exceptional children, sufficient inequalities, with a common \(\lambda<1\), are
\[
 b_P [n+(K-1)j_P]\le\lambda
 \begin{cases}
 K&\text{on exceptional rows},\\
 1&\text{otherwise}.
 \end{cases}                                                     \tag{5}
\]
Use zero for \(j_P\) in §3's two-singleton case and at most the number of unpinned entries among the first three positions otherwise. One may check (2) with all known local pins to reduce the count further. This is the weighted survival estimate since a path entering an exceptional row cannot remain in that family on the next step.

For \(K=4\), noninitial exceptional rows admit \(b_P\le 4\lambda/77\) and all other noninitial rows admit \(b_P\le\lambda/88\), since a noninitial row has at most 79 free neighbors. For the narrower family consisting only of supersets of some \(D\) with at most two extra pins one may use \(4\lambda/71\) on that family by the first claim and the same \(1/88\) coefficient elsewhere. A noninitial superset must contain at least nine pins. These are alternative choices of the weight function. With either choice the initial step can use a finite bound at each mesh, changing only the prefactor.

For arbitrary extra-pin budgets a direct refinement uses
\[
 \widehat r_P(a)=\min_D
 \left|\left(F_a\cup\{b-a:b\in P,\ b-a\in E\}\right)\setminus D\right|.
\]
Then \(r(P_a)\ge\widehat r_P(a)\). For any nonincreasing positive weight \(w\) on integer defect counts, it suffices to check
\(b_P\sum_{a\in N}w(\widehat r_P(a))\le\lambda w(r(P))\).
One may replace these independent estimates by the joint maximum over radius-two completions of GLUE6n. None of these bounds requires minimizing a mask separately for each sampled configuration.

Under the variance, reflection and transfer hypotheses of GLUE6j, GLUE6ja and GLUE6n, (5) implies \(m_{\rm lat}\ge\log(1/\lambda)/(2s)\). Use the original Wilson ring, take the time return first at fixed spatial volume and separation through fitting periods, then let the separation grow. Physical use requires the resulting rate divided by lattice spacing to stay positive in the intended volume regime. The reflected moment estimates still need proof, even at the fixed benchmark.

## Not done / not checked

**GAP:** there is no estimate here of any actual nonzero \(b_P\). In particular the high pointwise values on some supersets of \(D\) do not establish a large reflected moment. The order prevents exact and near patterns from occurring repeatedly in the quantified sense. It supplies no such guarantee for the singleton of GLUE6l, whose pin set is much larger.

## Resume here

Check the mandatory earlier positions in (2), especially the two complementary pairs, and the \(p=3,n=1\) step in (3). A further question is whether a deterministic order can avoid or separate the masks with more than two extra pins while keeping the actual reflected costs small enough.
