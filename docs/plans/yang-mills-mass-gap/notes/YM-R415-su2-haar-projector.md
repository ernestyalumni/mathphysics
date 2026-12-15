# YM-R415. Six-leg SU(2) Haar projectors agree exactly on CUDA

## Result

The CUDA quaternion-moment implementation matches the independent invariant-pairing oracle on all 9216 entries on each of two devices. Both even-factor matrices are exactly Hermitian and idempotent with rank five. The five-factor matrix vanishes. Treating one of the three conjugate factors as defining changes 800 entries of the mixed matrix and is rejected.

## Labels

**Reproduced** local deterministic control, with independent oracle from a different model family. The computation is a Haar projector for specified fundamental factors. It supplies a tensor-building check at one Wilson link and no bound on a Wilson partition, trace tail, or physical energy.

## Evidence

The design was recorded at `7e540cc3`. The CUDA source and verifier were frozen at `ec1af1e4`, and the independently produced pairing oracle at `286745d5`, all before the runs. The mutation was described as a parity mutation in the task; it changes conjugation orientation while preserving even center parity. The odd-factor control separately checks center parity. The CUDA 13.0.48 desktop run and CUDA 12.6.85 laptop run are byte-identical. The receipt stores the common SHA-256 and the rejected control's digest.

For a monomial of total degree six on \(S^3\), any odd coordinate exponent gives zero. For even exponents the Haar moment has denominator \(4\cdot6\cdot8=192\) and numerator the product of the coordinate odd double factorials. The device sums the 64 two-term products for each entry, retaining both real and imaginary integer pieces. The independent CPU oracle constructs invariant vectors from the five noncrossing epsilon pairings and inverts their Gram matrix over the rationals. The mixed projector uses \(J U J^{-1}=\overline U\) on the specified factors. Neither the device nor the oracle relies on floating-point cancellation. For verification over the integers, a matrix of numerators \(M=192P\) satisfies \(M=M^T\), \(M^2=192M\), and \(\operatorname{Tr}M=960\). The odd matrix is zero by center parity.

From the evidence directory on an SM 86 device, choose an out-of-tree build location and run:

```sh
nvcc -std=c++17 -O2 -arch=sm_86 haar_projector.cu -o "$build/haar_projector"
"$build/haar_projector" > "$build/device.csv"
"$build/haar_projector" --orientation-mutant > "$build/mutant.csv"
python3 -I -B pairing_opus.py > "$build/pairings.csv"
python3 -I -B verify.py "$build/pairings.csv" "$build/device.csv" "$build/other_device.csv" "$build/mutant.csv"
```

The higher-dimensional sparse tensor construction in Yosprakob, arXiv:2311.02541, provides context for replacing dense link projectors by symmetry blocks. This control only exercises the lowest nontrivial representation.

## Not done / not checked

GAP: Combining the projectors into the open temporal transfer requires specifying contractions, plaquette weights, center sectors and the normalization of the spatial-slice basis. No discarded-spin estimate has been tested against such a transfer. The next finite step is the small periodic non-Abelian transfer in YM-R414, with both retained and omitted traces compared.
