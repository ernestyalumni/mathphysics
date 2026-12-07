# YM-R101c. A single positive sequence with the physical spectral edge

## Result

Fix the selected OS theory, $t>0$ and $s\ge0$. Choose a countable family of individual future words $w_j$ whose plants span densely. YM-R101b gives a paper construction using basis labels and rational sites in one bounded ball. Write $C_j(u)$ for the reflected correlation of word $j$ with its temporal translate. For any positive integers $J(n)$ tending to infinity, form the **finite** sum
$$
 A_n=\sum_{j=1}^{J(n)}
 \frac{2^{-j}}{1+C_j(0)}
 [C_j(s+nt)-C_j(s+(n+1)t)].
$$
The limit $\lim A_n^{1/n}$ exists and equals $\exp(-t E_*)$, where $E_*$ is the infimum of the positive-energy spectrum of the OS Hamiltonian. Take the value zero if the positive-energy space is empty. The construction removes the entire zero-energy subspace without requiring that it be one dimensional. No quantitative lower bound on overlaps of local fields with slow states is assumed. $J(n)$ can grow as slowly as desired. Ratios $A_{n+1}/A_n$ with a changing list need not estimate this edge at finite time.

**Kernel-checked** for the implication from an eventual exponential upper bound on the finite sums to vanishing of the actual November OS and attached Minkowski positive-band projections. The code accepts any positive weights and any eventually exhaustive prefix lengths. The explicit root formula, its converse and the fixed-ball inputs are paper results. A common physical exponential estimate for the aggregates of the constructed Wilson theory remains open.

## Why the limit detects the lowest positive energy

Let $\mu_j$ be the individual word's finite diagonal energy measure and $x=e^{-tE}$. Its contribution is the moment $\int x^n e^{-sE}(1-x)\,d\mu_j$. It is nonnegative. The denominator $1+C_j(0)=1+\|w_j\|^2$ is finite and independent of time. Define $R$ as the supremum of the essential upper endpoints of $x$ on the **positive-energy** parts of all these measures, using zero for an empty part. Each difference divided by its denominator is at most $R^n$ for $n>0$. Summing the weights gives $A_n\le R^n$, without a bound on the norms of all the words.

Every fixed $j$ eventually appears. Taking its single positive term gives $\liminf A_n^{1/n}$ at least its own endpoint, since a finite positive measure has that endpoint as its moment root limit. Hence $\lim A_n^{1/n}=R$, including continuous spectral edges with no eigenvector at the threshold. If a positive-energy band has zero diagonal mass for all words, its projection kills each plant, and therefore vanishes by density. Conversely any nonzero band projection has positive diagonal mass for at least one word. By the support characterization of the spectral measure this identifies $R=e^{-tE_*}$. This calculation never trades a nonuniform limit in word number for a limit in time. The positive partial sums themselves give the lower estimate.

For example, $J(n)=1+\lfloor\log_2(1+\log_2(n+1))\rfloor$ works. Alternatively inspect just word $1+v_2(n)$ at separation $s+nt$ for $n\ge1$, where $v_2$ is the exponent of two in $n$. Every index recurs infinitely many times. The **limsup** of the normalized single-term roots equals $R$ because each word has its own actual limit along its subsequence and every word obeys the same upper bound $R^n$. The sequence with a growing list gives a limit and also works along any unbounded subsequence for which the lists exhaust the dictionary.

For finite numerical studies, comparing a fixed list at neighboring times keeps the same positive spectral measure. A ratio above a proposed threshold then rules out that threshold **in the matched vacuum theory**. This implication does not apply to changing-list ratios. An upper envelope with verified $\liminf U_n^{1/n}\le e^{-tm}$ and $A_n\le U_n$ on an unbounded eligible subsequence would exclude $0<E<m$; estimating a finite set of these numbers cannot establish such an envelope. If the infinite series itself is needed, the omitted portion is bounded by $2^{-J(n)}\max_{0\le x\le1}x^n(1-x)=2^{-J(n)}n^n/(n+1)^{n+1}$, independently of word norms. This tail estimate is unnecessary for the partial-sum theorem.

## Compact Wilson check for a changing dictionary

Take the purely electric SU(2) Wilson transfer at temporal coupling one on a periodic $2\times3\times4$ spatial torus with vanishing magnetic coupling. Single links have normalized transfer eigenvalues $r_d=I_d(1)/I_1(1)$ with $r_{d+1}/r_d\le1/[2(d+1)]$. No link is a self-loop, so any nonconstant gauge-invariant electric network needs at least two nontrivial links: one nontrivial irreducible on a single link cannot be invariant at its two separate endpoints. A length-two fundamental winding character attains $r_2^2$. The nonleading physical radius is therefore $r_2^2$.

One ordinary fundamental plaquette character has radius $r_2^4$, since its four distinct links each carry one fundamental index. Both characters have Haar mean zero and variance one. In one-step units and at delay zero the two differences are exactly $x^n(1-x)$ for $x=r_2^4,r_2^2$, respectively. Use just the plaquette through $n=15$ and add the winding loop at $n=16$. The changing-list ratio then exceeds $10^{17}$ on this gapped, normalized transfer. The late roots converge to $0.0576930250$; the plaquette-only edge is $0.0033284851$. The two words already detect the full edge in this finite example because the winding character attains it. Density is the general sufficient guarantee. The example uses an anisotropic compact finite model and its vacuum.

## Reproduction

Run `python3 -B sequence_control.py` in the evidence directory. It encloses the Bessel values by rational positive series, certifies the changing-list ratio and prints the long-time roots. For the native proof, run `bash check-sequence.sh "$PACKAGES" "$NOVEMBER_REPLAY"` with the audited offline source objects at November pin c1bb5a5566b2bad9d593980d470439f815895317. The checker compiles the individual-word lemma from the sibling YM-R101 evidence, then the three sequence statements. All seven listed declarations use only propext, Classical.choice and Quot.sound. The limited spectral interval in the code is $0<E\le b$ for $q<e^{-tb}$ when the eventual aggregate bound is $Kq^n$. The passage to the attached Minkowski PVM uses the source's field core and spectral attachment.

The estimate still required on the actual selected Wilson family concerns arbitrarily large **physical** separations after the appropriate continuum and phase limits. Local density, compact transfer examples, and the formal spectral implication supply no value of that physical rate.
