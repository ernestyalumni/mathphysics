# YM-R278r | What a crossing check would need to exclude

## Result

The finite crossing and the strict step bounds hold. The revised statement makes the actual spectral exclusion primary. The length-bit hypothesis is a sufficient way of ruling out the spectral window and can require more than the desired endpoint inequality. This is a conditional reduction. It does not establish small information anywhere near a crossing.

## Labels

**conjectured**. Three independent mathematical reviews of 0d9da85c and a check of scope, constants and error allowance at 4568e20e. No lattice run, extrapolation or formal verification.

## Evidence

For every segment \(A=T^a T_\lambda^j T^a\), the Wilson endpoint factors and the positive electric series give a positive semidefinite transfer with positive kernel. Projection commutes with each simultaneous gauge invariant step. The two modified segments in the short ring and six in the long ring give the stated square-root densities. The same \(\lambda\) occurs in each central band. For \(m=4\) all electric steps are modified. This fact does not change the rank-one starting point.

### 1. Exclusion versus improvement

With \(x,y,z\) the three excesses, the ratio of the opposite-pair square-root overlap to one is \((1+y)/\sqrt{(1+x)(1+z)}\). The estimate \(y\le x^2\) comes from squaring the sum of nonnegative squared ratios. At \(1/50\le x\le1/40\), differentiation and the stated rational comparisons give overlap below \(109/110\). Thus the TV distance exceeds \(1/110\) and the information exceeds \((11/16)/110=1/160\). In that same range \(2x-2x^2\le K<1/20\), with the lower bound above \(3/80\).

One reader correctly noted that any proof of the proposed estimates in this range would have to **exclude it outright**. A general inference that small defect makes the bit sufficiently weak fails on the very window used. A viable argument must use additional structure. The most direct spectral statement is that absence of any grid point in the window forces \(x<1/50\) at every grid point, hence \(K_m<2\log(51/50)\). This statement uses a path starting at zero excess. The modified upper tests in YM-R278 (1) need only hold on the possible larger band in (2). They are not equivalent to the smallness of the unmodified endpoint. The discussion of a nonmonotone sign path illustrates the distinction.

### 2. A factor of two in the grid

One report objects to \(12jV(v-u)\) on the uniform grid and proposes \(24jV(v-u)\). The wider bound is valid but loses the common sign. For \(D=6jV(v-u)\) **both** log-norm increments are in \([-D,0]\) by pointwise comparison of positive kernels. This holds even for the operator norm since nonnegative test vectors suffice. If the increments are \(-p,-q\) with \(p,q\in[0,D]\), then the absolute change in \(\log(1+x)\) is \(2|p-q|\le2D\). Taking two unrelated absolute bounds would discard the sign. The uniform count \(\lceil3072jVt\rceil\) is sufficient, since \((51/50)(256/255)<41/40\).

For the adaptive grid the variance of the sum of the two half prices dominates four times the variance of their common conditional expectation. The latter variance is the squared speed of the normalized segment. The minimum angle gap across the window is greater than \(1/64\), and Cauchy gives at most \(1/64\) across a terminal interval. Neither the angle nor the bit must be monotone. The derivative starts at \(-6jV\) because the modified electric links are Haar at zero coupling. The disjoint increment count gives the two geometric sums in the note. A derivative error \(1/(8192t)\) at each end makes the enlarged product overestimate the true one by at most \(4t/(8192t)=1/2048\), as claimed for the conservative rule. There is no assertion of such measurement accuracy.

### 3. The ordinary test is different

At the last ordinary dyadic length with \(x\ge1/40\), one has \(y\le\min(1/40,x^2)\). The upper bound on overlap is decreasing on both pieces because \(4\sqrt{1/40}+3/40<1\). This gives the separate thresholds \(1/88\) and \(1/128\). The last-length argument avoids summing small errors. The kernel minorization yields \(S_Q-1\le1/80\) on the stated stopping length, allowing a finite list that stops one dyadic step before \(Q\). A fixed set of comparable ordinary lengths cannot replace this list by positivity alone, as the nearly conserved sign shows.

The following records pin the mathematical inputs and the separate replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R278 | Grok 4.7 | feac075eaf15e7a3ad4fc8d13bcd7ec4fb8bfad91f1cb4ecdf7c1e8374ecff15 | b165be029cefb05e470fb9bbc2691d1190db5c67234c0af89ba22e462e1f315c |
| R278 | Kimi K3.1 Pro | feac075eaf15e7a3ad4fc8d13bcd7ec4fb8bfad91f1cb4ecdf7c1e8374ecff15 | 35d0f9d82bcf032a121c87f0870536a0db97de853311bb0cfcc0e594a524564a |
| R278 | Opus 5.5 | feac075eaf15e7a3ad4fc8d13bcd7ec4fb8bfad91f1cb4ecdf7c1e8374ecff15 | e8cdccd50f55a7851f308a9aefcb940f3e39ea8b5b8ee334f556ef4b938b0c77 |

## Not done / not checked

GAP: the physical Wilson law has not been shown to exclude the crossing. The bootstrap premise is an improvement over its assumed band. A comparison with a near-constant endpoint, an estimate on each mesh separately at different couplings, or an unchecked energy measurement does not supply it.

## Resume here

Investigate a connected response localized around a changed electric band. Seek estimates that use the physical distance to the observed slices and remain valid on a single common sequence of boxes.
