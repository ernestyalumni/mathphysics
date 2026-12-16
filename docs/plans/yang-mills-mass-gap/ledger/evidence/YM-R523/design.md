# YM-R523. Preregister the exact SU(2) disk pressure control

Use a disk convolution with \(n\) Wilson steps and both endpoints
at the identity, with product probability Haar on the \(n-1\)
internal vertices. In the unit quaternion convention of R483 put
\[
 Z_n(\beta)=\sum_{d=1}^\infty d^2\lambda_d(\beta)^n,\qquad
 \lambda_d(\beta)=\frac{2}{\beta}e^{-\beta}I_d(\beta).
\]
The open \(2\)-dimensional tile in R483 is the \(n=4\) case
at flat coarse holonomy. This calculation tests the bare conditional
pressure in the disk. It does not use a new lattice acquisition.

Use \(n=2,4,5,8\) and
\(\beta=16,32,64,128,256,512,1024\).
The leading factor from the three copies of the Dirichlet bridge
Hessian of determinant \(n\), and from probability Haar
at the origin, is
\[
 L_n(\beta)=\left(\sqrt{2/\pi}\right)^{n-1}
             \beta^{-3(n-1)/2} n^{-3/2}.
\]
Test the proposed log-partition coefficients
\[
 b_n=\frac{(n-1)(n-5)}{8n},\qquad
 c_n=\frac{(n-1)(n^2-9n+11)}{16n^2}.
\]
The second prediction comes from the second formal Fourier Gaussian
correction for \(e^{-\beta}I_d\), independently of the Gaussian
bridge derivation of the leading coefficient. Report
\(A_n=\beta\log(Z_n/L_n)\) and
\(B_n=\beta(A_n-b_n)\) as separate exact enclosures.

## Independent directed character reductions

The first reader uses a positive convolution of two Poisson sequences:
\(e^{-\beta}I_d(\beta)=\sum_{j\ge0}p_jp_{j+d}\) for Poisson mean
\(\beta/2\). Start weights at one at the integer Poisson mode and
recur in both directions to cutoff \(2(\beta/2)+256\).
Normalize by their rigorously enclosed sum, and bound the terms in
the character convolution with index beyond this cutoff by the
discarded Poisson probability.

The second reader uses
\(r_j=I_{j+1}(x)/I_j(x)=x/[2(j+1)+x r_{j+1}]\) backwards,
starting at \(0\le r_M\le x/[2(M+1)]\).
Sum the characters normalized by \(I_1(\beta)\). Use the exact
identity \(Z_2(\beta)=\lambda_1(2\beta)\) from the \(n=2\)
integral, and normalize the latter independently by the
Fourier identity \(e^x=I_0(x)+2\sum_{d\ge1}I_d(x)\) at
\(x=2\beta\). Backward grid enclosures and the absolute-mode
Poisson construction are different algorithms.

Use a character cutoff \(d_{\max}=\beta/2+64\) in both finite
partition sums. The bound \(I_{d+1}(x)/I_d(x)\le x/[2(d+1)]\)
controls each positive tail. Sum the \(d^2\) factor against the
geometric ratio exactly. Use cutoff \(x/2+96\) in the separate
Fourier normalization at \(x=2\beta\).
Use dyadic intervals with 384 bits in the primary and 512 in the
second reader. Enclose \(\pi\) by Machin's formula and the
near-unity log by its atanh series, both with explicit tails.

## Predictions and checks

Require overlapping exact-input intervals for \(Z_n\), \(A_n\),
and \(B_n\) for all 28 cells. Require width less than \(2^{-160}\)
for each reader's \(A_n\) and \(B_n\) enclosures.

- From \(\beta=64\) onward, predict negative \(A_2,A_4,A_5\)
  and positive \(A_8\).
- At \(\beta=1024\), predict \(|A_n-b_n|<1/1024\) and
  \(|B_n-c_n|<1/500\) for all four \(n\).
- For the canceled first coefficient at \(n=5\), predict
  \(|A_5|<1/1000\) from \(\beta=128\) onward.
- At \(\beta=512,1024\), predict the sign of \(A_n-b_n\) equals
  the sign of \(c_n\) for all \(n\).

Preserve every miss. Keep the raw directed endpoints and hashes
outside git. Freeze both readers and comparison before execution.
Use one niced desktop CPU after a fresh resource claim and release
that claim after the calculation. The two arithmetic paths share
the same authoring model family. An independent model-family review
is needed for program reliance.
