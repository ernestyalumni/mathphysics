# YM-GLUE6u. A recurrent Wilson mask defeats the 625th-moment row tests

## Result

Use \(s=2\), \(\beta=11949/5000\), original periodic SU(2) Wilson, and the full GLUE6p order with any one fixed ordering of its four negative singleton steps. A row with **66 free neighbors** can recur every other transition, arbitrarily deep in the time-return family. For this row the actual GLUE6ja root with \(L=625\) satisfies
\[
      b_M=\left[E_\mu\prod_{k=1}^{J}
                    (q_M^{[k]})^{625}\right]^{1/(625J)}>1/54 .       \tag{1}
\]
Here \(J\) is the number of enlarged boxes and the brackets indicate the exact reflected readings. The corresponding conditional moment root also exceeds \(1/54\). This excludes the unit, neighbor-count and GLUE6p exceptional-class row budgets using those roots, even after exempting any fixed initial depth.

The result leaves the \(L=81\) test, other weights, other orders, the true product along a path and the physical spectrum open. A lower bound on an upper-bound method need not be a lower bound on the quantity it estimates.

## Labels

**Conjectured** pending independent review. Analytic bounds at fixed mesh. Uses the PI team's GLUE6op comparison at 0b9989519. No acquisition or extrapolation.

## Evidence

I checked the GLUE6p order at 5a2b2c908, GLUE6o geometry at 9ed3014dc, GLUE6op support, probability and perturbation, and the reflected root at GLUE6ja e16bce369. GLUE6n at 3d4feb5d4 supplies the row convention.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '24,68p' "$N/YM-GLUE6p-corner-budgets.md"
sed -n '19,46p' "$N/YM-GLUE6o-antipodal.md"
git show 0b9989519:"$N/YM-GLUE6op-quantitative-pin-neighborhood.md" | head -105
git show e16bce369:"$N/YM-GLUE6ja-static-chessboard-odds.md" | head -42
sed -n '43,88p' "$N/YM-GLUE6n-weighted-masks.md"
~~~

### 1. The recurrent row

Use cell units in this section. All periods in cells are multiples of ten. Call the actual time direction \(\tau\). Label the axes \(u,v,t,x\) in the order in which their negative singletons are visited in GLUE6p. Thus \(t\) need not be \(\tau\). The local Wilson kernel with equal side lengths admits every coordinate permutation. No physical time direction is changed in the return argument.

Start with the very first time-band increment at \(P_0\) so there are no old pins. Put \({\bf j}=t+x+u+v\). Consider the path
\[
          P_i\longrightarrow C_i=P_i-t
                \longrightarrow P_{i+1}=C_i-{\bf j}.               \tag{2}
\]
From \(P_i\) to \(C_i\), all earlier entries in the full list, plus the parent, are pinned. These have offsets from \(P_i\) in
\[
 S=\{0,-{\bf j}\}\ \cup\
   \{-e_a-e_b:a<b\}\ \cup\
   \{-e_a-e_b-e_c:a<b<c\}\ \cup\ \{-u,-v\},                       \tag{3}
\]
where the \(e_a\) are the four unit directions. There are \(2+6+4+2=14\) offsets. They all lie within one cell of \(C_i\) upon translation by \(t\). The outgoing step from \(C_i\) to \(P_{i+1}\) is first on the list, so it adds only \(C_i\) itself as a pin. In particular no later sibling is prematurely pinned.

Here are the old-pin and wrap checks. Each earlier pair at index \(i-k\), \(k\ge1\), contributes positions in
\[
        P_{i-k}+S',\qquad S'=S\cup\{-t\}.
\]
Relative to \(C_i\) their \(t\) coordinates are \(2k\) or \(2k+1\). For \(k=1,2,3\) these stay at circular distance at least two on any period of at least ten. Relative to \(P_i\) they are \(2k-1\) or \(2k\), hence do not hit \(P_i\). For \(k\ge4\), on the time lift their \(\tau\) coordinates relative to either center are at least \(k-1\). Take the time period sufficiently large that there is no wrap in these time comparisons. Thus \(P_i,C_i\) are available, and earlier pairs contribute nothing inside \(B(C_i)\). The offsets in \(t+S\) have \(t\) component zero or one, so \(-{\bf j}\) is free at \(C_i\). These checks prove (2) inductively. Earlier pins that already equal entries of (3) would count only once.

For example to realize \(h\) pairs put the test in time cell \(2h+4\) relative to the initial band and take time period in cells greater than \(8h+20\), through multiples of ten. The path centers go backward or stay at their time coordinate and never move more than \(2h\) steps on the lift. No earlier reveal reaches the test and the fixed-distance recursion admits the prefix. The spatial periods stay fixed. This realizes an arbitrarily long prefix by taking the time return for each fixed separation and then increasing separation. The first increment is used even if the first step in a rate estimate is exempt.

At each \(C_i\) the local mask is exactly \(M=t+S\), recording **pinned** offsets. It contains
\[
                 t,-x,-u,-v,t-u,t-v,t-x-u,t-x-v .
\]
For instance the three negative singletons come from the pairs involving \(t\). The exit \(Y=t-x\) is absent from \(M\) because \(-x\) is the last negative singleton in the order. There are \(80-14=66\) free neighbors. This is a six-extra-pin superset for the chosen orientation, outside the small exceptional class of GLUE6p. It is a different row from the previous 72-free example.

### 2. A uniform positive-probability input

Use the GLUE6op tree and six cotree constraints in this orientation. For clarity, in lattice site coordinates about \(C_i\) put \(h_0=(2,-1,0,0)\) in \(t,x,u,v\) order and \(b=h_0-t+x\). In the tree gauge the constrained links are
\[
 U_t(b-v),\ U_x(h_0-u),\ U_x(h_0-v),\
 U_v(h_0-v+t),\ U_u(h_0-v),\ U_v(h_0-u)
\]
with targets \(-,+,-,+,-,-\) in center signs. Let \(\mathcal E\) be the event of all six chord distances at most \(\delta=1/4000\). All the needed neighbors are present by §1. The other pins in \(M\) are unrestricted.

GLUE6op §§1–2 compares the true normalized source channel to the corrected experiment of GLUE6o. The six marked scalar terms cost at most \(6\beta\delta\) in the exponent. The variance comparison for the two opposite shell inputs gives, on \(\mathcal E\),
\[
 \sqrt{q_M/(1+q_M)}\ \ge\
     \tanh\!\left(\operatorname{atanh}(97/521)-6\beta\delta\right)
          > .186-.0036>.182 .
\]
Here \(6\beta<14.4\) and the hyperbolic subtraction formula bounds the loss by at most \(6\beta\delta\). Since \(31(.182)^2>1\), this proves
\[
                              q_M>1/30.                           \tag{4}
\]
The separator prior in this comparison is allowed by the definition of \(q_M\). The probability of \(\mathcal E\) below is under the ordinary Wilson law on the original ring.

Conditional on all other links, the density of each constrained link against Haar is at least \(e^{-12\beta}>10^{-13}\). Indeed its field length is at most \(6\beta\) and the normalizer is at most \(e^{6\beta}\). Use \(12\beta<29,\ e<11/4,\ (11/4)^{29}<10^{13}\). The Haar mass of a chordal cap is at least \(\delta^3/5>10^{-12}\) by the sine integral in GLUE6op §4. Each cotree condition may use the 19 tree links for its target but none of the other five cotree links. Single-link conditioning removes the indicators successively, at cost greater than \(10^{-25}\) per link. This gives
\[
           \Pr_\mu(\mathcal E\mid U_{B(C_i)^c})>10^{-150}.        \tag{5}
\]
This bound is uniform in the outside links in the normalized density convention.

### 3. The actual reflected product

For the five-cell tiling at \(s=2\) the reference site box is \([-4,6]^4\) relative to the lower site of its central cell. The full local read has both endpoints in \([-2,4]^4\), strictly inside. In fact the marked tree and cotree edges have both endpoints in \([-1,3]^4\), by the table in GLUE6op §1. On a reflected box pull back directed links by the exact embedding, inverting on reversed edges. The 25 edges in one marked graph remain distinct and share no edge with any other marked graph. There is no integration over separately chosen boundary frames. The tree change of variables is only used to specify each event. The reflected single-link cap still has the same Haar mass by left and right multiplication and inversion.

Consequently the same conditional removal on all \(6J\) constrained links gives
\[
 \Pr_\mu\!\left(\bigcap_k \mathcal E^{[k]}\right)>10^{-150J}.
\]
This argument uses neither independence nor a product of expectations. Applying (4) to every reflected read on that event yields
\[
 E_\mu\prod_{k=1}^J(q_M^{[k]})^{625}
                      > 30^{-625J}10^{-150J}.
\]
Taking the root gives (1) because \(10^{150/625}<10^{1/4}<9/5\). Equations (4)–(5) give the same lower bound for the 625th conditional moment root. This is a lower bound on the normalized Wilson quantity, with no replacement of its partition function by Haar volume.

The strictly interior marked support also works inside the three-cell boxes on their fitting tori. The same reasoning there gives only \(30^{-1}10^{-150/81}\) as a lower bound for the 81st root. This does not decide the smaller-power test.

### 4. Which budgets fail

With unit weights the recurrent row costs at least \(66 b_M>1\). The mask has fourteen pins, so it lies outside both exceptional classes of GLUE6p. It has all three negative singleton pins, so its children are outside those classes as well by GLUE6p §3. The same failure holds for those particular two-level weights.

For the full-list neighbor-count weights in GLUE6n (5) the local envelope \(H(N)\) is at least \(5240-14\cdot79=4134\). Even retaining the actual earlier pins outside the current box gives an obstruction. Only earlier pins within distance two of \(C_i\) can suppress any child count beyond the sibling count used in \(H(N)\). The lift calculation in §1 excludes all pairs \(k\ge2\) from that radius, using circular \(t\) distance at least three for \(k=2,3\) and actual time for \(k\ge4\). For \(k=1\) only those with relative \(t\) coordinate two can contribute. There are at most eight, corresponding to the full negative offset, three negative pairs and three negative triples containing \(t\), and \(-t\) in \(S'\). Each can affect only children with positive \(t\) coordinate, at most 27. Hence the sum of actual child counts is at least \(4134-8\cdot27=3918\). Dividing by 66 gives more than 54, so even the actual row fails the \(w=|N|\) inequality using the 625th roots.

## Not done / not checked

**GAP:** this is a failure of specific sufficient budgets on fitting tori at one coupling and width. It does not show that the products of the true costs along a path are large. The recurrence concerns geometry alone. The simultaneous events used in §3 are on disjoint reflected blocks, not the overlapping reads of (2). More detailed history weights, other reveal policies, the 81st root and physical spectral estimates remain open.

## Resume here

Audit the physical time versus singleton-axis distinction, the exact 14-pin mask and the reflected cap product. For other powers or geometries, first check whether the event supports remain disjoint and retain the normalization exponent \(1/(LJ)\).
