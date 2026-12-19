# YM-R552ad. A rare-endpoint control for local weak block decay

## Result

In a translation-invariant, finite-range, time-reflection-positive
four-dimensional spin model, the W5 local weak inequality holds
with vanishing ordered defect. A one-site mark of size
\(a^{-4}\log(1/a)\) has continuous returns on every separated
configuration, yet has a gapless filtered time spectrum and vanishes
in ordinary \(L^1\). All its reflected absolute powers of order
above one fail a uniform second-moment test. The model is time
anisotropic and uses growing local alphabets. It is a control for
an implication from estimates, with no Wilson conclusion.

## Labels

**Conjectured** for this paper construction pending independent
audit. **Source-claims** for the comparison targets in W5 and
R552ac. No measurement, field simulation or Lean check.

## Evidence

### 1. Geometry and the finite law

Take integer physical torus sides \(P\) divisible by four,
\(a=1/N\), \(N\ge2\), with \(PN\) sites in each direction.
We take \(N\to\infty\) first, then \(P\to\infty\). There are
\(M=\lfloor\sqrt P\rfloor\) species, with \(E_j=1/j\) and
\(w_j=2^{-j}\) for \(1\le j\le M\). The construction below
uses \(2N\) internal time stages per time site, so the internal
circle has \(2PN^2\) stages. Only the stages numbered \(0\bmod 2N\)
are observed. The other stages are auxiliary spins stored within
the same time layer.

A directed edge advances by one internal stage. From even stages
its spatial increment in lattice units is uniform in \(\{0,1\}^3\),
from odd stages uniform in \(\{0,-1\}^3\). Give the eight choices
weight \(e^{-E_j/(2N^2)}/8\) each. Let \(Q_j\) be the corresponding
matrix on internal spacetime, rows at the starting vertices.
It has both row and column sums \(e^{-E_j/(2N^2)}<1\).
A pair of stages consists of a move followed by the transposed
move. The spatial transition for one pair without the scalar
weight will be denoted \(D\).

Initially allow nonnegative integer multiplicities \(k_e\) on
each directed edge of each species, with independent species
weights. For one species at vertex \(x\) let \(I_x,O_x\) be total
incoming and outgoing multiplicities, \(s_x,d_x\) counts of
starts and ends, \(r_x\) a matching count. Take weight
\[
 \prod_e \frac{Q_j(e)^{k_e}}{k_e!}
 \prod_x \frac{r_x!\,h_{j,x}^{s_x+d_x}}{s_x!d_x!}
             \mathbf1_{\{I_x+s_x=r_x=O_x+d_x\}} .              \tag{1}
\]
Starts and ends occur only on observed stages. There set
\(h_{j,x}=h w_j,\ h=N^{-5/2}/\log N\), and elsewhere set them
to zero, with \(0^0=1\). At an observed vertex the mark is
\[
       O(x)=A_N\,\mathbf1_{\{\sum_j(s_{j,x}+d_{j,x})=1\}},
                \qquad A_N=N^4\log N .                          \tag{2}
\]
Store vertex variables and outgoing edges at their bases.
At any vertex the incoming bases are all in a single unit cube
with the outgoing base, because the sign of the increments is
the same in all coordinates at that stage. Even across a layer
boundary the temporal diameter in original site units is one.
Every interaction therefore has base diameter at most one in sup
distance. The local alphabet may be large. Section 5 makes it
finite with strictly positive weights.

Time reflection in an observed plane reverses each oriented edge
and reverses stage order, exchanging starts and ends. Edge weights
agree by the alternating rule. On the two bounding planes,
condition on \(r_x\) for every vertex and species. Each constraint
then separates into an incoming factor with \(s_x\) and an
outgoing factor with \(d_x\). The scalar \(r_x!\) can be shared
by square roots. All other weights belong to the respective
halves. The arc laws are independent and mirror images. Thus
strictly interior observables give a positive reflected Gram by
conditioning, with the mark in (2) reflection even. Edge variables
are assigned to their geometric edges in this reflection, including
when the stored base changes. A fixed interior margin covers these
conventions. No spacetime rotation symmetry is imposed.

### 2. Exact generating formula

Write \(G_j=(I-Q_j)^{-1}\), where \(I\) is the identity matrix.
Allow separate start and end activities \(u,v\) in (1) initially.
The partition function of one species is
\[
  \exp\left(\sum_{\ell\ge1}\frac{\operatorname{Tr}Q_j^\ell}{\ell}
                                  + u^\top G_j v\right).         \tag{3}
\]
Indeed label each occurrence of an edge, start and end. There
are \(r_x!\) bijections from incoming edges and starts to outgoing
edges and ends at \(x\). A choice gives directed open paths
(including paths of length zero) and directed cycles. The product
of the multiplicity factorials in the denominator removes the
occurrence labels. Equivalently after removal, repeated identical
components have the reciprocal multiplicity factorial and a cycle
has the reciprocal size of its rotational symmetry group. The
trace divided by length counts precisely the latter, since each
rooted cyclic word has length divided by that group size many
distinct rotations. Open paths have distinguished ends and sum to
\(u^\top\sum_{\ell\ge0} Q_j^\ell v\). Expanding the exponential
now gives (1) summed over all multiplicities. Absolute convergence
follows from the strict row sum at fixed parameters. We use (3)
with \(u=v=h_j\).

Only multiples of \(2PN^2\) contribute to the cycle trace. With
spatial Fourier indices \(r\) in centered representatives modulo
\(PN\), the multiplier of \(D\) is
\[
              \lambda_r=\prod_{i=1}^3\cos^2(\pi r_i/(PN)).
\]
Consequently the cycle part of the log partition function for all
species is
\[
     \sum_{j=1}^{M}\sum_{s\ge1}\frac{e^{-sP E_j}}s
                              \sum_r\lambda_r^{s P N^2}
         \le C M(1+P^{3/2})\sum_{s\ge1}e^{-s\sqrt P}/s .           \tag{4}
\]
Here \(\lambda_r\le e^{-c|r|^2/(PN)^2}\) follows from the cosine
bound on a half period. The resulting Gaussian sum follows by
comparison in each coordinate with an integral.
For rows starting at an observed stage, the sum of \(G_j\)
over all observed terminals is \(\sum_{k\ge0}e^{-kE_j/N}
\le C N j\), also for columns. Hence the open-path log cost is
\[
     \sum_j h_j^\top G_j h_j\le C (PN)^4 h^2 N\sum_j j w_j^2
                                  \le C P^4/(\log N)^2 .          \tag{5}
\]
The empty configuration has weight one. By (4)–(5) the probability
of any nonempty configuration therefore vanishes in the ordered
limit, even after multiplication by any fixed power of \(P\).
The inner limit of the cycle bound alone need not vanish.

### 3. All separated returns including equal times

Take finitely many distinct observed vertices \(x_i\). Introduce
a multiplier \(z_i\) on every start and end activity there.
The coefficient of \(\prod_i z_i\) in the normalized generating
function, times \(A_N\) per point, is the moment of (2).
Let \(h^0\) be the activity array with these vertices removed.
By (3) the result is
\[
 \frac{Z(h^0)}{Z(h)}
 \sum_{\text{partitions into singles and pairs}}
             \prod_{\{i\}} a_i \prod_{\{i,l\}} b_{il},
\]
where, with the species subscript on \(h^0\) understood,
\[
 \begin{aligned}
 a_i&=A_N h\sum_j w_j [(G_j+G_j^\top)h_j^0](x_i),\\
 b_{il}&=N^3\sum_j w_j^2 [G_j(x_i,x_l)+G_j(x_l,x_i)] .
 \end{aligned}                                                   \tag{6}
\]
The exponent terms in \(z_i^2\) do not contribute. The pair factor
uses \(A_N^2 h^2=N^3\). By (5) the prefactor tends to one at fixed
\(P\), and the row and column bounds give \(0\le a_i\le C/\log N\).
In particular \(\mathbb E|O(x)|\to0\).

Write \(\tau\in[0,P)\) for forward time difference modulo the
period in physical units and \(y\) for terminal minus initial
spatial position modulo \(P\). At lattice arguments
\[
 N^3 G_j(x_i,x_l)=
 \sum_{s\ge0} e^{-E_j(\tau+sP)}
                 N^3 D^{N^2(\tau+sP)}(0,Ny).                    \tag{7}
\]
At zero time a length-zero path contributes only for coincident
sites. For positive \(r=\tau+sP\), the spatial term tends to
\[
 K^P_r(y)=P^{-3}\sum_{m\in\mathbb Z^3}
       e^{-\pi^2 r|m|^2/P^2}e^{2\pi i m\cdot y/P}
   =\sum_{l\in\mathbb Z^3} (\pi r)^{-3/2}e^{-|y+Pl|^2/r}.
\]
Indeed the first limit follows by the Fourier multipliers in
(4), with uniform convergence away from \(r=0\) by Gaussian
domination. The second identity follows by computing the Fourier
coefficients of the periodized Gaussian. The same estimates give
\(N^3D^{N^2r}(0,Ny)\le C(P^{-3}+r^{-3/2})\) for \(r>0\).

For the small-time boundary a distinct spatial displacement must
be kept. In one coordinate the lifted \(k\)-pair transition is
\(4^{-k}\binom{2k}{k+l}\) at displacement \(l\), by the two
independent Bernoulli moves per pair. Its central value is
\(O(k^{-1/2})\) by the cosine integral, and the ratio at \(l\)
to the central value is at most \(e^{-l^2/(2k)}\) by multiplying
\((k-i+1)/(k+i)\) for \(1\le i\le|l|\le k\), zero outside.
Taking products and summing periodic images gives a bound by
\(C r^{-3/2}\sum_l e^{-c|y+Pl|^2/r}\). Thus when the time
difference approaches zero with spatial separation bounded
below on the torus, the direct term tends uniformly to zero.
The wrap terms pass continuously from one end of the time
interval to the other by reindexing. At fixed \(P\), \(M\) is
finite and the positive-time tails in (7) are uniformly summable.
This proves convergence for moving arguments on compact separated
patches, including at equal times. No estimate across a collision
is asserted.

Now take \(P\to\infty\) at fixed bounded physical separations.
There is a direct term in one orientation for a nonzero time
difference. All terms traveling at least \(P-O(1)\) are negligible
by the Gaussian bound and \(E_j\ge1/M\). The spatial images of
the direct term vanish uniformly on compact separated sets.
Summing the absolutely summable weights gives a centered Wick
table with two-point function
\[
 C(t,y)=\sum_{j\ge1}4^{-j}e^{-|t|/j}
                  (\pi |t|)^{-3/2} e^{-|y|^2/|t|}
                          \quad(t\ne0),\qquad
 C(0,y)=0\quad(y\ne0).                                         \tag{8}
\]
At equal time the direct terms vanish in both orientations.
These are continuous separated readings. They are diffusive,
without Euclidean rotation invariance. The proof uses the full
periodic law in both limits.

### 4. Local weak inequality and invisible positive energies

Partition the original four-torus into \(P^4\) disjoint cubes of
side \(n=N\) sites, with a common offset. Each site holds its
whole local alphabet. On the product space telescope any change
of configuration through the cubes and use Cauchy–Schwarz. Then
average the partitions over all \(N^4\) offsets. With oscillations
over **all** configurations one has
\[
 \operatorname{osc}(f)^2\le P^4 J_N(f),\qquad
             J_N(f)=N^{-4}\sum_x\operatorname{osc}_x(f)^2 .
\]
For the strictly positive version below these are also essential
oscillations. If \(\delta\) is the nonempty probability, test the
variance against the value at the empty configuration to get
\[
  \omega\operatorname{Var}(f)
 \le N^{-4}\sum_x\mathbb E\operatorname{Var}(f\mid V_x^c)
               +\omega P^4\delta\,J_N(f).
\]
This holds even omitting the nonnegative resampling term.
The defect tends to zero in the prescribed order by (4)–(5)
for any fixed \(0<\omega\le4\), with \(na=1\). Bounded
observations become trivial. The local weak criterion itself
does not relate their limiting vectors to the singular fields.

In contrast, take the mark at positive time \(d\) and spatial
zero and the filter \(g=(1-\tau_t)O_d\), \(t>0\).
The returned reflected norm at additional separation \(s\ge0\)
is
\[
 \sum_{j\ge1}4^{-j}\int_{\mathbb R^3}
  e^{-(2d+s)E}(1-e^{-t E})^2\,\frac{dp}{(2\pi)^3},
 \qquad E=1/j+|p|^2/4 .                                         \tag{9}
\]
This follows by Gaussian integration in (8). It is positive
and has spectral mass in every interval \((0,\epsilon)\).
Yet \(\mathbb E|g|\to0\) already in the inner limit, so all
bounded marginal tests in R552ac vanish even for every fixed
polynomial of translates. Moreover \(|g|\) takes values only
zero and \(A_N\). For any \(p>1\),
\[
 \mathbb E[(\Theta |g|^p)|g|^p]
   =A_N^{2p-2}\mathbb E[(\Theta |g|)|g|]
   \ge A_N^{2p-2}|\mathbb E[(\Theta g)g]|.
\]
The last reflected reading has strictly positive return by (9).
In particular all compact separated powers involving copies at
distinct points do not supply the reflected repeated-point power
needed in this estimate.

### 5. Finite alphabets and positivity

At each \(N,P\), first bound every multiplicity including the
matching counts by the same finite integer \(K\). Keep only
\(s_x=d_x=0\) on nonobserved stages. Monotone convergence in
(3) lets one choose \(K\) so the resulting probability is within
\(e^{-(PN)^2}\) in total variation of the original law. To remove
zeros replace each of the two factors
\(\mathbf1_{\{I_x+s_x=r_x\}}\) and
\(\mathbf1_{\{O_x+d_x=r_x\}}\) by that factor plus the same
strictly positive \(\eta\). At finite \(K,N,P\), continuity of
finite probabilities allows \(\eta\) small enough for a further
error \(e^{-(PN)^2}\). Each site now has a finite product alphabet
and every configuration has positive weight. Make both choices
common to all translates. Neither operation changes the geometry
or the conditional splitting at reflection planes. In particular
the matching variable is retained when softening the two sides
separately. Hard constraints alone would require care about
essential oscillations and possible interpolating configurations.

For each fixed number of marks these total variation errors times
any fixed power of \(A_N\) vanish in the inner limit, uniformly
in the placements. They also pay the error in the empty probability.
Thus all stated conclusions hold for the strictly positive finite
laws. This is an existence argument with no efficiency claim for
the alphabet size.

### 6. Source comparison

The quantitative targets are W5 (4) and the extra observation
assumption in W5 Section 5, and the local marginal test in R552ac
(3)–(4). W5's two local pins are on tracker item 13. The comparison
with separated points refers to the following original source
locations, read in `OpenAI-YM-20261104`. The construction and
all estimates above are direct paper calculations.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git -C "$S" show "$V:lean/YangMills/FiniteVolume.lean" | cat -n | sed -n '14,54p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean" | cat -n | sed -n '10,55p'
```

In particular the compact-set conditions at lines 37–42 and
22–29, respectively, keep distinct points separated. This model
matches that type of convergence for its single marked field and
its finite products, including uniformity for moving arguments.
It is not an instance of the source's Wilson family.

## Not done / not checked

**GAP:** This example disproves an implication from local weak
block control, time reflection positivity, polynomial mark size
and separated returns alone. It does not address the additional
force of the fixed group, Wilson weights, spacetime symmetry,
native renormalization identities or other November hypotheses.
The local alphabets depend on the regulator. No independent
audit, simulation or physical gap claim.

## Resume here

Check matching factorials and the degree-one coefficient extraction,
the small-time limit at spatial separation, the reflection planes
and the order of (4)–(5). To seek a positive Wilson estimate focus
on a feature absent here, for example quantitative control of a
nonzero signed marginal by a reference insertion under the actual
blocking transformations.
