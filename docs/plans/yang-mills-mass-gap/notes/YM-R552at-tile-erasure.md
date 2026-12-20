# YM-R552at. Paying for exceptional components by occupied tiles

## Result

A modified R552as comparison charges every occupied tile a cost
growing faster than the log of its number of possible neighbors.
A single regular-law lower bound on the probability of clearing
a tile would then pay the full pressure error to every mesh power.
The lower bound can tend to zero. It must hold with specified
clean constraints and exterior data. This is a new required
estimate, separate from the output window variance condition.

## Labels

**Conjectured** for the paper implication and estimates here.
**Source-claims** for the November budgets. No assertion of
the clearing estimate for the physical action.

## Evidence

### 1. A stronger flag charge

Use R552as `4310c59b0`, including \(M,s,h,B,\kappa_0,w_0,L,r,D,a\)
and the truncated regular exponent \(E_*\) there. In particular
\(s=\log(1/a_k)\), \(L=\lceil(1+s)^3\rceil,\ r=hL,\ D=rL\)
and \(a=\exp(-\kappa_0 L/16)\). Use large \(k\) and fitting
periods. Only the allocation of the activity budget changes.

Let \(\lambda=\lceil\log^2(2+s)\rceil\), \(p_0=h\lambda\).
In each direction partition the torus into consecutive intervals
of lengths in \([p_0,2p_0]\), merging a final short remainder
with its predecessor. Use their product tiles. A tile is occupied
when it contains a flag. Denote by \(N(X)\) the number of tiles
meeting the site set \(X\). A forced support satisfies
\[
 N(X_i)\le C(1+c_i/\lambda),\qquad C=3\cdot 8^4 .                \tag{1}
\]
Indeed follow a doubled spanning tree walk of covering centers
as in R552as (4). Divide the walk into pieces of at most
\(\lambda\) edges, using at most \(1+2c_i/\lambda\) pieces
including the singleton case. Every covered site is within
\(h\lambda+B\le2p_0\) of some piece start. Such a ball meets
at most eight intervals per coordinate by minimum interval
length, also across a periodic seam.

Put
\[
 u=\kappa_0\lambda/(32C),\qquad
 d_x=u/|F\cap{\rm tile}(x)|\quad (x\in F).
\]
Now \(d(F)=uN(F)\). Since \(p_0=o(r)\), all flags in one tile
belong to the same \(4r\)-component. For each inventory
\[
        d(I_i)\le u N(X_i)\le\kappa_0(\lambda+c_i)/32 .          \tag{2}
\]
For large \(k\), \(\kappa_0\lambda/32\le\tfrac12\log(1/w_0)\).
Indeed \(\log(1/w_0)=\exp((\log\log\widehat\beta_k)^2/5)\)
dominates every fixed power of \(\log(2+s)\), since
\(\widehat\beta_k\) is affine in \(s\) with positive slope.
It is also \(s^{o(1)}\), as emphasized in CAL1 Section 2.
Thus one allowance cannot by itself pay a physical volume.
We use it for the intercept of (1), and the cover exponent
for its slope.

Replace \(b_i\) in the estimates of R552as by \(b_i/\sqrt{w_0}\).
Their weighted incidence bound is now \(\sqrt{w_0}\le1\), and
\[
          e^{d(I_i)}|K_i|\le(b_i/\sqrt{w_0})e^{\kappa_0 c_i/4}.
\]
Consequently the induction on remaining inventory, the resource
estimate and the deletion argument there all still apply.
The additional reads in \(d_x\) fit within \(2p_0\) of \(x\),
so the locality radius there can be enlarged by \(2p_0+4\).
No new support conflicts arise because these charges are
computed at fixed field. Recompute \(g_C,m_C,\mathcal G\)
of R552as with these weights. The new trial density is
\[
       q_*=\exp(E_*)\exp[-uN(F)]\prod_C m_C .                    \tag{3}
\]
Call its probability law \(\gamma\). In particular (8) of
R552as holds with this law. The tiling may break translation
symmetry of the trial, which R552ar (6) permits.

### 2. The regular-law input

Use only the positive density \(\exp(E_*)\), with product
Haar as base measure. For a set of sites \(A\), let
\(\mathcal H_A=\{F\cap A=\varnothing\}\). Write \(N_b(A)\)
for the set of sites within distance \(b\), distinct from
the count \(N(A)\). For each tile \(T\) let \(B_T=N_r(T)\).
Assume, for each \(T\), a.e. values of the bonds based outside
\(B_T\), and every union \(A\) of other tiles, that
\[
 \int_{B_T} e^{E_*}{\bf1}_{\mathcal H_{A\cup T}}
 \ \ge\ e^{-u/2}
 \int_{B_T} e^{E_*}{\bf1}_{\mathcal H_A}.                        \tag{4}
\]
The integrals resample all bonds based in \(B_T\), with the
same exterior. Conditions at sites outside the variable region
still use their incident plaquettes. Constraints depending only
on the exterior cancel or make both sides zero. Thus only
nearby constraints matter. All quantities are local, with the
range of \(E_*\) added to the integration box. This lower bound
is for the truncated regular exponent alone. It contains no
signed gas or imposed nonempty inventory.

Here is a useful consequence. Let \(S\) be a union of \(m\)
tiles, \(A\) a disjoint union of other tiles, and \(W\ge0\)
a bounded function of the field outside \(N_r(S)\). Then
\[
 \int W e^{E_*}{\bf1}_{\mathcal H_A}
 \le e^{u m/2}\int W e^{E_*}{\bf1}_{\mathcal H_{A\cup S}} .       \tag{5}
\]
Insert the \(m\) requirements successively by (4). In each
step \(W\) is exterior measurable. This is the reason for
including other clean constraints in (4). An unconditioned
typical tile estimate does not justify the iteration.

### 3. Integrating out all exceptional components

For each exceptional component \(C\), record only its set
\(\mathcal S_C\) of occupied tiles. They are disjoint between
components. Fix the unordered family of these sets and let
\(S\) be their union in sites, \(m\) its tile count. Every
flag outside \(S\) has distance greater than \(4r-2p_0\)
from \(S\). Indeed each tile in \(S\) contains a flag in one
of the recorded components. Take \(A\) to be the union of
all unselected tiles of distance at most \(3r\) from \(S\).
These must be empty, since \(4p_0<r\) eventually.

Form the remaining components from flags in the other tiles,
outside \(S\cup A\). In this construction set the flags on
\(S\cup A\) to absent. Let \(W\) include the indicator that all
remaining components are good, their factors \(m_C\), and
\(\exp(-u)\) per remaining occupied tile. This can be computed
from outside \(N_r(S)\). In detail, the remaining flag sites
are farther than \(3r\) from \(S\). Any short label contributing
to a remaining component has a nonempty inventory there and
support within \(r\) of a member of that inventory. Its reads,
including neighboring plaquettes and the tile charges, lie at
distance greater than \(r\) from \(S\) for large \(k\). The
component graph and diameter test on these remaining flags
use no other field values. This definition only needs to agree
with the true outside factors on the original event and on
\(\mathcal H_{A\cup S}\). The remaining density dependence
through \(E_*\) is left inside (5).

Let \(b\) be the number of recorded small components where
\(|g_C|<a\). For precision record also which sets are of this
type and which are large. On the specified event their factors
are exactly \(a^b\), since large components have factor one.
Bounding its integral using (3) and dropping all its other
requirements gives
\[
 \int_{\rm event} q_*
 \le a^b e^{-um}\int W e^{E_*}{\bf1}_{\mathcal H_A}
 \le a^b e^{-um/2}\int_{\mathcal G}q_* .                         \tag{6}
\]
For the last inequality apply (5). Once the entire region
\(S\cup A\) is clean, \(W\) is precisely the remaining factor
with the good condition. The empty family is handled directly.
The argument never divides by a signed sum or conditions on
the value of a short label. In particular it avoids separate
enumeration of the flag patterns within tiles.

### 4. Cost per site

Join tiles when their minimum distance is at most \(4r\).
Each recorded set is connected. The maximum degree is at most
\(\Delta=(12r+10)^4\) for large \(k\), by counting sites
within \(4r+2p_0\) of one fixed tile point. The number of
connected tile sets of size \(j\) containing a given root is
at most \(\Delta^{2(j-1)}\). A chosen doubled spanning tree
walk from the root visits the whole set and determines its
vertex set. If a component is large, its \(j\) tiles allow
any two of its flags to be joined at total distance at most
\(4r(j-1)+2p_0 j\le 5rj\) along a simple tile path. Hence
\(j>L/5\).

Sum (6) over unordered families, dropping disjointness for
the exponential upper bound. There are at most \(M\) possible
root tiles, since every tile contains a site. Thus
\[
 \begin{split}
  -M^{-1}\log\gamma(\mathcal G)
  &\le\sum_{j\ge1}\Delta^{2(j-1)}e^{-uj/2}
                 (a+{\bf1}_{j>L/5})\\
  &\le 2a+2e^{-uL/20}
       =o(a_k^b)\qquad\text{for every fixed } b>0 .              \tag{7}
 \end{split}
\]
Indeed sum the weights of all single typed sets and use
\(\prod(1+x)\le e^{\sum x}\). Here
\(2\log\Delta=O(\log(2+s))=o(u)\), so each geometric term
before the parenthesis is at most \(e^{-u j/4}\) for large
\(k\). The all-clean set has positive Haar measure at each
finite regulator by a neighborhood of the identity.

The two gains are different. The small signed sums pay the
floor directly. Large components pay through a growing number
of occupied tiles. Neither argument treats the full set of
nonempty flags as a negligible event in a physical box.
Together with R552as (8) and R552ar (5), (7) gives the
required window influence estimate subject to (4). The
independent window variance estimate in R552ar (1) remains
necessary for that route.

### 5. Source checks

`FAS` is the path to `YM-R552as-gas-majorant.md` in the
notes directory. The schedule comparison also uses CAL1
Section 2 as identified on the tracker. These commands displayed
the inputs in the session. `S` is the November source repository
and `V` its pin `c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show 4310c59b0:$FAS |sed -n '33,67p;128,161p'
git show 4310c59b0:$FAS |sed -n '71,98p;282,302p'
git show 4310c59b0:$FAS |sed -n '98,107p;242,251p'
git show 4310c59b0:$FAS |sed -n '147,167p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Gauge/Casimir '172,180p'
so YM/RG/History '70,77p'
```

## Not done / not checked

**GAP:** No proof of (4) for the truncated regular November
action with the stated pins and clean constraints. A positive
finite density only guarantees ordinary unconditioned open
sets positive mass. The needed quantitative ratio and even
compatibility of the constrained extension require checks.
No variance bound, measurement or unconditional spectral claim.

## Resume here

Test (4) first as an extension problem with fixed boundary
values and plaquette inequalities. If worst-case pins block
it, try a version of (5) averaged with the actual exterior
factor of Section 3. Check whether the flag charge can also
be assigned across more than one tile scale.
