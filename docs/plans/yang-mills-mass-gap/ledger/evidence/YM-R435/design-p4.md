# YM-R435b. Full noncollapsed fourth-period trace by independent dual reductions

## Prospective design

Use only the noncollapsed interacting Stage I R435 fixture. Keep the same gauge sectors, exact scale \(A=2^{72}T\), and the same local \(P_0\). Before computing full traces, require the registered R435 three-difference sample to match the independent direct CPU comparison and the measured GPU budget to pass. Run all eleven registered moduli in canonical order. A one-prime timing pilot remains a timing experiment.

### Independent methods

The first source extends the original charge-coordinate CUDA algorithm of R435 to all moduli without changing its first-prime modes. In each sector calculate the original convolution expression for \(\operatorname{Tr}A^4\) and the repeated projection trace with diagonal \(d^0\).

The independent author receives only the R435 design, schema, already-authored independent CPU geometry code, and this packet. Let \(F_{xy}=(-1)^{x\cdot y}\) be the unnormalized Walsh matrix, \(F^2=N I\), \(N=2^{14}\). Under \(F/\sqrt N\), \(C_m\) becomes \(\operatorname{diag}(\widehat m)\) and \(\operatorname{diag}(d)\) becomes \(C_{\widehat d}/N\). Thus the independent algorithm uses the dual diagonal \(\widehat m\) and dual kernel \(\widehat d\) to compute the fourth trace, then divides its modular output by \(N^4\). For the retained trace use the dual kernel \(\widehat {d^0}\) with the same dual diagonal. Reduce signed kernel coefficients modulo each prime before entering the independent runtime. The identity follows by cyclicity of trace and orthogonal conjugation. The two sources do not exchange GPU implementation or data before freezing and execution.

### Input and output contract

The optional independent binary input consists of little-endian unsigned 32-bit words, with no padding. Its header is \((N,11,8)\). For each prime in registered order, append the prime, then the length-\(N\) reduced common diagonal \(\widehat m\), then two length-\(N\) reduced kernel rows \((\widehat d,\widehat {d^0})\) for each sector integer 0 through 7. A host input producer uses the independent CPU basis and integer transform. Validate the actual input length and header before allocating GPU buffers.

Each implementation outputs 88 lines in sector-major, prime-minor order:
```
fourth cube interacting SECTOR PRIME Z4 Z4_P0
```
The original physical traces are CRT-reconstructed in integer units and then divided by \(2^{288}\). For \(p=4\) the upper integer bound per sector is \(2^{14+288}\), with \(2^{305}\) sufficient for every aggregate. The modulus product exceeds that bound. Maximum device allocation stays under 768 MiB per reader and optional chunked runs preserve the ordering.

### Frozen decisions

1. Require exact agreement of both independent residue rows and agreement of first-prime full results with the originally gated R435 primary pilot. Require both coordinate normalizations and every center sector once per prime.
2. In each sector \(0\le Z_{4,P_0}\le Z_4\), with all \(Z_4>0\). Uncompressed traces match among sectors related by cube axis permutations. The patch breaks that symmetry unless it is transformed with the axes.
3. Compute full and retained purities from exact summed fourth traces and the sealed Stage I powers. With original-state \(\epsilon_0=\sum T_{\rm reject,0}/\sum Z_2\), verify \(P_{\rm full}\ge(1-\epsilon_0)^4 P_{\rm retained}\) by exact comparison. Scale factors cancel because both periods use the same transfer. A changed fourth-power residue, missing channel, or omission of \(N^{-4}\) must be rejected by cross-reader agreement.
4. Report the true purity and its sufficient compressed lower bound. The result calibrates a finite-group error certificate. No particular seed threshold outcome or rate of spin convergence is predicted.

The laptop and desktop may time-share after fresh snapshots and tracked claims.
