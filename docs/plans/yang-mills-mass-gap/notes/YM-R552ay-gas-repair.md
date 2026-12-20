# YM-R552ay. A pointwise local approximation to the actual log density

## Result

A short signed gas sum on a small group of high-curvature
sites has a lower bound from the actual last-step noise and
SU(2) filling. This gives a local approximation to the log
density on **all** configurations. Its error is bounded by
a uniform small cost per site and the number of sites in
large high-curvature components. The latter count is itself
local. This avoids estimating a trial avoidance pressure.

## Labels

**Conjectured** for the paper argument under the growth conditions
below, R552ax and the resource bound of R552as. **Source-claims**
for the actual producer and positivity inputs. This is a
deterministic estimate, with no variance or gap conclusion.

## Evidence

### 1. The log change for a single output bond

Use the ordinary SU(2) history at \(k<N\) as in R552aw.
Write \(M\) for the number of sites, \(s=\log(1/a_k)\),
\(b_0=\widehat\beta_k\), \(P=\exp[(\log\log b_0)^2]\),
\(z=\sqrt{P/b_0}\) and \(t=P/\sqrt{b_0}\). Let
\(Q(U)=\exp(E(U))G(U)\) be `Rep.eval`, with its vacuum
constant included. \(G\) is the actual signed-cover sum,
strictly positive. Use \(C_0,\sigma,b,\Lambda_0,\delta_0\)
for the path bound, width, relaxation, loop and regular budgets,
and \(h=2B+1,\kappa_0\) from R552as `4310c59b0`. Let
\(c_{\rm dir},c_{\rm lin}\) be the clip coefficients.
Set \(\rho=\beta(N,p,k+1)\,{\rm kernel.penalty}\).

For fields differing on at most \(m\) positive bonds,
\[
 \begin{split}
 |\log Q(U)-\log Q(V)|&\le 2|\rho|m,\\
 |\log G(U)-\log G(V)|&\le Wm,\\
 W&=2|\rho|+
 C(1+\beta)(1+C_0+c_{\rm dir}+\Lambda_0+\delta_0)^2
       (1+\sigma^{-1}+b\log(2/t)+h/\kappa_0)^4 .                 \tag{1}
 \end{split}
\]
Here \(\beta\) is the level \(k\) scalar and \(C\) is a
sufficiently large fixed dimensional constant. Indeed
`History.Transfer` is equality of functions, and the selected
positive push is a mixture of products of the last bond noises.
With the preceding field and tags fixed, each changed noise
has ratio at most \(e^{2|\rho|}\) in either direction by the
range of the fundamental price. Integration preserves these
bounds even where some tag masses vanish. Pointwise equality
is important since fillings may land on Haar-null sets.

For the change in \(E\), telescope over single bonds. For
one bond use distance \(j\) to its base from each physical
anchor, translating signed channel anchors back first. There
are at most \(C'(j+1)^3\) anchors per shell per channel, also
on the torus by taking minimal lifts. The following bounds
justify (1).

* Direct terms have fixed range and cost \(O(\beta c_{\rm dir})\)
  since \(c_{\rm lin}<c_{\rm dir}/16\) and \(t\le1\).
  A row gate can switch only out to \(b\log(2/t)+O(1)\).
  Pay the full \(O(\beta C_0^2)\) there. Beyond that radius
  the difference of row vectors involves only slots of
  length at least \((j-6)_+\), costing
  \(4C_0 e^{-\sigma(j-6)_+}\) in norm. Both full norms
  are at most \(2C_0\).
* The atom including its health test can change only for total
  length at least \((j-6)_+\), by the walk, footprint and
  one plaquette read layer. Its summed change over all three
  orders per anchor is at most a constant times
  \((\beta C_0+\Lambda_0)e^{-\sigma(j-6)_+}\).
  These fixed margins include reversal of a bond base.
* The regular addresses have anchor in support. Those reading
  the changed bond, including flags, have cover number at least
  \((j-6)_+/h\). The summed cost of both masked values at an
  anchor is at most \(2\delta_0 e^{-\kappa_0(j-6)_+/h}\).

Use \(\sum_{j\ge0}(j+1)^3 e^{-v(j-6)_+}\le C''(1+v^{-1})^4\)
by the geometric series and its first three derivatives.
The signed channel average preserves these bounds. Subtract
\(E\) from \(\log Q\) to get (1). No pointwise ratio of
individual signed activities occurs.

### 2. Grouping and local sums

Use
\[
 q=\lceil z^{-1/2}\rceil,\quad m_*=\lceil(1+s)^2\rceil,\quad
 L=\lceil\exp(P^{1/3})\rceil,\quad
 r=hL,\quad a=e^{-\kappa_0 L/16},\quad K=64(2q+1)^4 W .
\]
Here \(L\) is a cover cutoff, not a torus side. Assume
\[
 \log(2+b_0+\widehat\beta_{k+1}+C_0+c_{\rm dir}
                     +\sigma^{-1}+b)=o(P^{1/3}) .                \tag{2}
\]
Use fixed kernel penalty and `Conv.band` at both levels.
Since \(\log(2+s)=o(P^{1/3})\), \(P=s^{o(1)}\),
\(\Lambda_0\le2P,\ \delta_0\le1,\ h=O(1+\log^2 b_0)\),
we have \(K m_* =o(L)\), and all the radii below are
\(e^{o(s)}\). All inequalities are for sufficiently large
openings under (2) and fitting tori. This is a growth
hypothesis, not a consequence asserted of all schedules.

Let \(Y\) be the sites incident to a plaquette above \(z\).
The actual flags \(F\) at \(t\) form a subset of \(Y\).
Join sites of \(Y\) at max-distance at most \(4r\). Call a
component \(C\) small if \(|C|\le m_*\), large otherwise.
Write \(F_C=F\cap C\). Define \(g_C(U)\) on a small component
as the original signed sum of disjoint exact covers of
\(F_C\) using only labels of cover number \(\le L\).
Use **no** flag weight rescaling. A cover here uses only
nonempty inventories contained in \(F_C\), and the empty
sum of labels covering no flags has product one. Short
supports have diameter at most \(r\) and all nonzero ones
contain an inventory site. Their reads lie within \(r+4\)
of that site. Thus no interaction with another component
is needed to evaluate \(g_C\).

We claim
\[
             1\ge g_C(U)\ge a \quad\text{for every small }C.      \tag{3}
\]
The absolute upper bound follows by the inventory induction
of R552as with original weights. To prove the lower bound
fix \(U,C\). Use R552ax `920f4c2d9` Section 5 to fill all
subdivision boxes containing sites of \(Y\setminus C\).
This is allowed since \(4r>10q\). Call the result \(U_C\).
Its actual flags are exactly \(F_C\), as all new plaquettes
are below \(t\), and nothing changes within \(r+4\) of \(C\).
In particular the short sum is unchanged, including its
extra tests. We do not require agreement of the sets \(Y\)
at the lower threshold after filling.

Next in \(U_C\) fill the boxes containing sites of \(C\).
Their boundaries are unchanged from the original field, with
all interface plaquettes of chord at most \(z\). Hence the
same construction applies, irrespective of new lower-threshold
events far away. This leaves no actual flags anywhere and
thus \(G=1\). The second operation changes at most
\(64(2q+1)^4 |C|\) links. Apply (1) only to that operation.
It follows that \(G(U_C)\ge e^{-K|C|}\).

The total absolute cost of covers of \(F_C\) in \(U_C\)
using a long label is at most
\[
              |F_C| w_0 e^{-\kappa_0 L}.
\]
Indeed choose a long label and a site of its nonempty inventory,
use R552as (1) there, and bound the remaining absolute sum by
one. Overcounting is harmless. Subtracting this bound from
\(e^{-K m_*}\) gives (3), since \(K m_*=o(L)\). No volume
factor was used to isolate one component, and no positivity
of a single short payload was assumed.

### 3. Repair the large components

Let \(N_{\rm large}(U)\) be the number of sites in large
components of \(Y\). Fill all boxes meeting those sites as in
Section 2, producing \(U'\). The first field comparison now
costs
\[
              |\log G(U)-\log G(U')|\le K N_{\rm large}(U).     \tag{4}
\]
The remaining flags are precisely those attached to original
small components. Keep the **original grouping** of those
flags, omitting empty groups. Each group has diameter at most
\(4r m_*\), distinct groups are separated by more than \(4r\),
and its short sum is unchanged. Recomputing the \(z\)-graph
in \(U'\) could change these statements and is unnecessary.

Apply the resource estimate and deletion proof of R552as
Sections 3–4 to these groups. We specify the changes to that
argument to make the dependence explicit.

* The proof uses only separation of the groups, the diameter
  bound, and nonempty inventories. Connectivity of the flags
  within a group is unnecessary. Short labels in distinct
  groups cannot meet, and a long support meeting any short
  support comes within \(r\) of its group.
* For a long label \(i\) let \(T_i\) be the groups within
  distance \(r\) of \(X_i\). R552as (4) gives
  \(|T_i|\le 3c_i/L\). Use resources \(S_i=X_i\sqcup T_i\)
  and costs \(b_i e^{\kappa_0 c_i/4}a^{-|T_i|}\), where \(b_i\)
  is the original incidence weight. The first exponential
  can be kept as slack. The bound in R552as (5) on one
  group is at most \((8rm_*+2r+1)^4 a^4\le a/4\), since
  the log of the polynomial factor is \(o(L)\). A site
  costs at most \(a^4\). There are at most \(2M\) resources.
* Divide by the short sums from (3). Each changed short sum
  with forbidden supports and remaining inventory has absolute
  value at most one. Thus the connected-set recursion and tree
  domination of R552as (6) apply with these costs, giving a
  lower ratio \(e^{-2Ma}\). The sum of absolute costs over
  long selections gives the upper ratio \(e^{Ma/4}\).

Consequently
\[
   \left|\log G(U')-\sum_{C\ {\rm small}}\log g_C(U)\right|
                       \le 2Ma.                                  \tag{5}
\]
All replacements were pointwise comparisons. There is no
integral over fields selected by a filling algorithm.

### 4. A local function with a local error

Truncate \(E\) to \(E_*\) by R552as Section 5 using this new
\(L\). Its (7) gives \(\|E-E_*\|_\infty\le M\Delta\),
with \(\Delta=o(a_k^j)\) for each fixed \(j>0\) by (2),
since \(s=o(L)\). Its interaction radius is \(e^{o(s)}\).
Combining (4)–(5) gives the pointwise estimate
\[
 \begin{split}
 \Phi(U)&=E_*(U)+\sum_{C\ {\rm small}}\log g_C(U),\\
 |\log Q(U)-\Phi(U)| &\le
             M(\Delta+2a)+K N_{\rm large}(U).                    \tag{6}
 \end{split}
\]
For a site of \(Y\), expose its component until either it
ends or \(m_*+1\) vertices have appeared. This uses distance
at most \(4r(m_*+1)\) plus plaquette margins. A large-component
indicator is therefore local. For a small component assign
each member \(\log g_C/|C|\), adding at most \(r+4\) to the
read radius. These are bounded measurable functions at each
regulator by (3) and the absolute sums. Both \(\Phi\) and
\(N_{\rm large}\) are sums of terms of diameter \(e^{o(s)}\),
much smaller than \(n\asymp e^s\). The latter sum is taken
on the **input** configuration to the comparison.

Under R552aw (7) in addition to (2), applying its (6) at
\(z=\sqrt{P/b_0}\) gives exponent at least \(P^{1-o(1)}\)
per specified site. The new graph degree is at most
\((8r+1)^4\) with log \(O(P^{1/3})\). A connected witness
of size \(m_*+1\) through a specified site has at most
\(((8r+1)^4)^{2m_*}\) possible shapes by rooted tree walks.
Hence
\[
         M^{-1}\mathbb E_\nu N_{\rm large}
                    \le e^{-P^{2/3}m_*}                          \tag{7}
\]
eventually, uniformly over the fitting regulators. In
particular \(K\) times (7) beats every mesh power.
This estimate is for the true law, and remains identical
under any law sharing all the indicated local marginals.

### 5. Source checks

The commands below displayed the inputs in the session.
`F` variables denote the corresponding relative note paths,
`S` the November repository and `V` the pin
`c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show 920f4c2d9:$FAX |sed -n '187,218p'
git show 854927089:$FAW |sed -n '181,208p'
git show 4310c59b0:$FAS |sed -n '127,166p'
git show 4310c59b0:$FAS |sed -n '165,201p'
git show 4310c59b0:$FAS |sed -n '201,235p'
git show 4310c59b0:$FAS |sed -n '233,275p'
git show 2d7424977:$FAI |sed -n '72,84p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/RG/History '204,218p'
so YM/RG/History '225,232p'
so YM/RG/Block '39,49p;63,67p'
so YM/RG/Block '68,75p'
```

## Not done / not checked

**GAP:** The opening gates (2) and R552aw (7) require a
source check for the intended family. No variance or spectral
estimate is obtained just from the pointwise approximation.
No measurement or unconditional locality assertion.

## Resume here

Audit the one-link summation, isolation of all other components,
the grouping after filling and the change of cover cutoff.
Apply (6) to an entropy comparison preserving the local
marginals, with large components charged by (7).
