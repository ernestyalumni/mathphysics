# YM-SEED71qvq. Relative parity on a common Wilson surface

## Result

Use any of the three one-bit masks of SEED71 with active spatial direction j. Let \(S\) be the sign of the chart connector, \(X=X_r\) the actual observation of SEED71qvc and \(m=m_r=E[S\mid X]\). Let W be **any** standard Borel subreading of X, with no fitting or smoothness requirement. A finite center expansion and two independent conditional draws given W produce a random variable \(\Omega\in\{-1,0,1\}\). Its nonzero outcomes are relative parities on one surface shared by the two draws. For all sufficiently large \(\beta,s\), uniformly in \(s/4\le r\le s/2\),
\[
 \begin{split}
     \Pr(\Omega=0)&\le C e^{-c\beta s},\\
     \|E[m\mid W]\|_2^2
        &=E\Omega+O(e^{-c\beta s})
          =1-2\Pr(\Omega=-1)+O(e^{-c\beta s}).                      \tag{1}
 \end{split}
\]
The expansion keeps its full positive normalizer. In particular replacing the signed observable by its absolute value yields a bound approaching one even for an uninformative W. No hidden coordinates used to compute the integrals are supplied to the observer.

For a SEED71qvk projection P with range measurable in W, put \(g=m_{r-1}\). The second residual of SEED71qvo has the form
\[
        \|E[m\mid W]-Pm\|_2^2
           =1-2\Pr(\Omega=-1)-\|Pg\|_2^2+O(e^{-c\beta s}).          \tag{2}
\]
This is an obstruction to the unsigned surface estimate and a signed test at the prescribed projection. It leaves the actual parity probability open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the boundary chart, Wilson face softening and radial projection. The surface proof reader proposed the character expansion, the dual cut and the two-copy construction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71c-sign SEED71qvc-radial-response SEED71qvi-fresh-runs SEED71qvk-inward-contraction SEED71qvo-twelve-cube-erasure
do
    git show 395ed0da6:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A finite orbit that preserves the observation

Let G denote the graph of SEED71 §3 and use the positive-link anchor convention there. Keep the following links fixed under the orbit actions.

* All P pins of SEED71 and all raw radius-r readings.
* All G links except the outgoing positive j leads of the box.

On those leads use one common sign. Use an independent sign coordinate on **each** other remaining link. The common lead action fixes the unsigned chart. Indeed its plaquettes are internal to the box and the short paths in that chart use zero or two such leads. Equivalently it is the site center at all positive j contacts on G alone. The connector uses one such lead. Hence its sign S changes under just the common lead bit. The other free signs touch none of the readings. This proves X is fixed. The term P for the projection in (2) will be used again only after the geometry.

Let J denote the orbit in raw configuration space, taking a measurable representative with \(S=+1\). For instance first choose this lead sign and choose the first nonzero coordinate positive on each independently signed link. At J write the bit vector as \(x\in\mathbb F_2^d\), and let e select the common lead coordinate, so \(S=(-1)^{e\cdot x}\). The real part of a face holonomy is
\[
                   t_f(J)(-1)^{D_f\cdot x},
\]
where \(D_f\) records the parity of each coordinate in the face and \(t_f(J)\) is the real part at the representative.

### 2. Conditional normalization

The finite action is free and preserves product Haar, giving the uniform orbit law at that reference. Wilson reweights it by \(\prod_f\exp(\beta t_f(-1)^{D_f\cdot x})\). Set \(s_f=\operatorname{sgn}t_f\) with value one at zero. Use on each face
\[
 e^{\beta t_f(-1)^{D_f\cdot x}}
     =e^{-\beta|t_f|}
        \big[1+(e^{2\beta|t_f|}-1)
                     {\bf1}_{(-1)^{D_f\cdot x}=s_f}\big].
\]
For a set L of active faces let \(D_L\) be the row matrix and call it consistent if its displayed sign equations have a solution. At J the conditional mass of L is proportional to
\[
 w(J,L)=e^{-\beta\sum_f |t_f|}
   \prod_{f\in L}(e^{2\beta|t_f|}-1)\,
   2^{-\operatorname{rank}D_L}\,{\bf1}_{\rm consistent} .          \tag{3}
\]
Take all faces, including any with zero row. The law at J divides by \(\sum_L w(J,L)>0\). The marginal of J given W uses the true Wilson weight. Equivalently one can use the Haar orbit marginal disintegrated at W, multiply by this same sum and divide by its conditional integral. This equivalence holds since W is orbit invariant. The constants from centering the Wilson action cancel.

At \(J,L\) sample x uniformly over the affine solution space. The conditional sign mean is
\[
 \omega(J,L)=
 \begin{cases}
     0,&e\notin\operatorname{rowspan}D_L,\\
     \displaystyle\prod_{f\in\Sigma}s_f,
       &\Sigma\subset L,\quad \sum_{f\in\Sigma}D_f=e .
 \end{cases}                                                       \tag{4}
\]
Indeed translation by a null vector reversing S pairs solutions in the first case. In the second, multiplying equations gives the same answer on every solution and for every admissible \(\Sigma\).

In particular \(E[\omega\mid W]=E[S\mid W]=E[m\mid W]\). In the reverse sampling order, draw the ordinary raw field first. Given it the inactivity indicators of the faces are independent with probabilities
\[
                        \exp[-2\beta(\Re U_f)_+].                    \tag{5}
\]
This follows from the two terms of the expansion. It is useful for estimates averaged over the true W.

### 3. A common cut surface

Take two independent draws of \(J,L\) and \(J',L'\) from the normalized conditional law at the same W. Choose spatial coordinate z different from j and put the last spatial coordinate equal to zero. Use the three-dimensional rectangular prism with vertex intervals
\[
       (t,x_j,z)\in[-r,0]\times[-r,s-1+r]\times[0,s-1].
\]
No interval wraps. Its four side walls are the two extremes of t and of \(x_j\). All tangential edges in these walls are fixed by the orbit except the common-sign leads along j at \(t=0,\ x_j=s-1\). In detail the three walls at \(-r\) in time and at either extreme in j have radius-r tangential anchors, with any P duplicates already fixed. On \(t=0\), the tangential edges based at \(x_j<0\) or \(x_j\ge s\) are P pins since the only nonzero spatial offset is j. For \(0\le x_j<s\) the edges lie in G. The tangent j links based at \(s-1\) are exactly the leads here. These facts use the positive anchor even for a reversed traversal.

Make a dual graph with a vertex per unit cube, and a single terminal for each z end. The faces between adjacent cubes and the two end planes give edges, using the corresponding terminal at an end. Omit the four side walls. Mark an edge missing when its face is outside \(L\cap L'\).

If no missing path joins the terminals, take \(\Sigma\) to be all faces of the edge cut of the first terminal's missing-edge component. They are active in both copies. The boundary of this mod-two chain lies on the four walls. At each primal edge off those walls, the incident faces correspond to a dual cycle, with the appropriate terminal closing the cycle at a z end. A cut meets this cycle evenly. Thus there are no uncanceled independent bit coordinates. The dual z column with unit transverse cell based at \(t=-1,\ x_j=s-1\) runs between the terminals. Its faces are exactly the nonwall faces of the prism incident to the marked leads. Each uses one lead. The column meets the cut oddly, so
\(\sum_{f\in\Sigma}D_f=e\).
This argument handles both end sections including their leads. It counts only incidences in the chosen chain.

Set \(\Omega=0\) when a missing path exists. Otherwise take
\[
                     \Omega=\prod_{f\in\Sigma}s_f s_f'.
\]
By (4) it then equals \(\omega(J,L)\omega(J',L')\). The choice of the representative with \(S=+1\) ensures that no further relative sign is needed.

### 4. Probability of the exceptional event

Under the single-copy law, a prescribed list of n distinct faces is inactive with probability at most \(p^n\), where
\[
                         p=2^{3/2}e^{-\beta/2}.
\]
In (5) put \(c_f=1-\Re U_f\). The exponent is at most \(\beta(c_f-1)/2\). Apply SEED41e (3) to the resulting product. For a prescribed list missing in the common graph, assign each miss to one of its two possible copies. Each copy has the ordinary marginal after integration over W. Cauchy for any fixed assignment, then the union bound, gives at most \((2\sqrt p)^n\). This uses no independence of the copies after forgetting W.

Any path joining the two terminals contains a simple such path with \(n\ge s\). There are at most \(C s^2 5^{n-1}\) choices since after the first edge at most five directions remain at each cube. Summing gives the exceptional bound in (1). The upper estimate is in the ordinary mean and need not hold uniformly at every W.

Conditional independence in the sampling at W gives \(E[\omega\omega']=\|E[m\mid W]\|_2^2\). The missing-path exception changes this expectation by at most its probability. This proves (1). Since \(Pg=Pm=P E[m\mid W]\) for the space in (2), the projection theorem gives (2).

### 5. Integrating out the activation variables

There is also a deterministic parity at the orbit. In the auxiliary law before taking the W forks, define
\[
        h(J)=\frac{\sum_L w(J,L)\omega(J,L)}{\sum_L w(J,L)},\qquad
                  d(J)=\operatorname{sgn} h(J)
\]
with value \(+1\) at zero. Then \(h(J)=E[S\mid J]\). To see its accuracy, use two independent activations at the **same J**. The common-cut proof of §§3–4 applies with this different conditioning. It required only two correct marginal laws. On success the two parities agree because the representative is identical. Thus
\[
   E(1-h(J)^2)\le C e^{-c\beta s},\qquad
   \Pr(d(J)\ne S)=\tfrac12 E(1-|h(J)|)\le C e^{-c\beta s}.           \tag{6}
\]
For the two draws at W in (1), one can consequently use the deterministic product \(d(J)d(J')\) instead of \(\Omega\) at the same error. Indeed their respective expectations differ by at most the exceptional cost and \(2 E|h-d|\). This comparison concerns the signed **mean**. It still integrates both projective backgrounds in the original law conditional on W. The near-determinism in (6) is for a strictly larger reading than X.

### 6. What the signed comparison must estimate

Write \(p(W)=\Pr(\Omega=-1)\), with the law of the two draws determined by the choice of reading W. For nested readings \(W_0\subset W_1\subset X\), (1) gives
\[
     \|E[m\mid W_1]-E[m\mid W_0]\|_2^2
          =2(p(W_0)-p(W_1))+O(e^{-c\beta s}).                      \tag{7}
\]
In particular, for the erasures of SEED71qvo at the minimizing radius, \(k=O(\sqrt{N/\log s})\), the averaged difference from \(p(X)\) is \(O(1/s)\). Use the mask as an independent public variable or apply (6) separately and then average. This estimate fixes the sparse contribution. For W with just the chart and P pins the sign is fair and \(p(W)=1/2+O(e^{-c\beta s})\) by the pin-component center action. Both readings have the same high probability of admitting a surface up to the stated error.

There is a stronger actual cancellation for a particular retained sigma-field. Use SEED71qvi (5) and keep all X except the individual longitudinal rails in one active interval of length \(l\ge5(1+6\beta)\log s\), keeping all their whole products instead. If this fits strictly in the active arc then the squared projection is \(O(s^{-8})\). Thus
\[
               p(W)=\tfrac12+O(s^{-8}+e^{-c\beta s})
\]
even with every transverse link and every product retained. The change in parity on restoring the individual links of this interval is not bounded by the sparse estimate of SEED71qvo.

## Not done / not checked

**GAP:** At W retaining the large raw set of SEED71qvo the right side of (2) still needs to be \(o(\alpha_r)\) at the chosen deficit. A bound on surface existence alone cannot yield this. The paired measure in (1) includes the common W law and two conditionally normalized orbit laws. Using independent unconditional copies would change it. No physical sign or continuum decay follows.

## Resume here

Seek variation of the signed relative parity under the common W conditioning, or estimate the change in (7) on restoring the individual longitudinal links. Retain the normalizers in (3) when changing either conditional law.
