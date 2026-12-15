# YM-R443. Thermal fitting of an elementary plaquette in the noncollapsed SU(2) transfer

## Result

Take an even periodic spatial \(SU(2)\) lattice with lengths at least two and distinct positive links. Use \(A(s)=D^{1/2}e^{sM}D^{1/2}\), \(M=\sum_p\operatorname{Tr}U_p/2\). On the patch of four links of one elementary face, use the orthonormal gauge singlets \(e_0=1\) and \(e_1=\chi_1(U_p)\). They carry the same center charges. Put \(a=I_2(t)/I_1(t)\), \(d=a^4\), \(Z_0=\operatorname{Tr}_{\rm phys}D^n\), and let \(Z_{\rm ext}\) be the electric trace of the same lattice after deleting the four patch links. For all \(n\ge1\) the best first-order tilt from \(e_0\) towards \(e_1\) in the compressed two-dimensional thermal density is
\[
       \alpha(t)=\frac{a^2}{2(1-a^4)} .
\]
It is independent of period and volume. The projection onto \(e_0+s\alpha e_1\) gives a one-time normalized retention gain
\[
            \alpha^2(1-d^n)(Z_{\rm ext}/Z_0)s^2+O(s^4).
\]
This holds with all spins or a common electric cutoff retaining at least \(j=1/2\).

## Labels

**Conjectured** under the program's review convention. The paper response is exact under the stated hypotheses. The independent numerical attachment evaluates only the electric trace ratio.

## Evidence

The patch vectors are separately gauge-invariant, leaving the physical exterior gauge trace in each matrix element. They have electric multipliers \(1,d\). Write \(A_{00}(s),A_{11}(s),c(s)\) for the two diagonals and the off-diagonal of the unnormalized period-n patch density. At zero their values are \(Z_{\rm ext},d^n Z_{\rm ext},0\). The derivative of \(A(s)^n\) at zero is \(\sum_{j=0}^{n-1}D^{j+1/2} M D^{n-j-1/2}\). Only the marked plaquette in M contributes to the off-diagonal. Any other indexed face omits at least one patch link and gives an unmatched fundamental Haar integral. The marked face gives \(1/2\) times the exterior identity. Therefore
\[
        c'(0)=\tfrac12\sqrt d\,Z_{\rm ext}\sum_{j=0}^{n-1}d^j
                      =\alpha(1-d^n)Z_{\rm ext}.
\]
The slope of the top two-by-two eigenvector is this derivative divided by the unperturbed diagonal difference. For test tilt b the normalized gain is \([2bc(s)+b^2(A_{11}(s)-A_{00}(s))]/[(1+b^2)\operatorname{Tr}A(s)^n]\).

The periodic central transformation \(U_{x,b}\mapsto(-1)^{\sum_{a<b}x_a}U_{x,b}\) negates every spatial plaquette and leaves D unchanged. The off-diagonal is odd and both diagonals and the full trace are even. This gives the even remainder. For a finite bound put \(E=3\prod_a L_a\), \(C=nE\), \(g=(1-d^n)Z_{\rm ext}/Z_0\), and \(B=e(\alpha C^3/3+\alpha^2 C^2/2)\), where e in the last expression is Euler's number. Schatten Hölder bounds the degree-k trace coefficient for a norm-one insertion by \(Z_0 C^k/k!\). Use the odd remainder for \(c(s)\), and the even remainder for the norm-one difference of the two rank-one insertions. The numerator of the gain at \(b=s\alpha\) is at least \(Z_0(\alpha^2 g s^2-B s^4)\) when \(C|s|\le1\). Thus for \(0<|s|\le\min\{1/C,\alpha\sqrt{g/(2B)}\}\) the gain is at least \(\alpha^2g s^2 e^{-C|s|}/[2(1+\alpha^2s^2)]\), using \(\operatorname{Tr}A(s)^n\le e^{C|s|}Z_0\).

On the periodic \(2^3\) graph, the exterior graph deletes one nonseam positive link from each doubled horizontal pair in the lower xy square. An exact input for the coefficient is therefore available by adapting the C2 electric fusion contraction to distinct upper and lower horizontal tensors. This is a first noncollapsed \(SU(2)\) patch benchmark.

## Not done / not checked

GAP: The result concerns a one-time local thermal objective. Exact interacting repeated traces, full seed and continuum control require separate bounds. The explicit positivity interval uses fixed volume.
