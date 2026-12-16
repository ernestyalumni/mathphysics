# YM-R508. Flat Wilson Hessian floor and finite spectral enclosures

## Result

The 45 local free-link comparisons use at most six adjacent swaps.
The maximum path-length-weighted face occurrence count is exactly 20.
It occurs in the parity-zero \((2,3)\) face orbit of the declared
forest. This gives the uniform unit-background flat lower bound
\(C_f^*C_f\ge (1/20)I\) on periodic even shapes with extents at least
four. The same bound holds on the pure-gauge conjugates of the unit
reference by orthogonal conjugation.

Exact spectral intervals for the two finite boxes, in the scalar
free-link sector, are

| Fine shape | Exact lower endpoint | Exact upper endpoint | Full real-space Rayleigh witness, rounded |
| --- | ---: | ---: | ---: |
| \(4^4\) | \(7707/65536\) | \(1927/16384\) | \(0.1176041868970\) |
| \(4\times6\times4\times4\) | \(7987/65536\) | \(1997/16384\) | \(0.1218771474649\) |

Both intervals have width \(2^{-16}\). They apply directly to
each color of the unit-background Wilson Hessian. The limiting
character for both boxes is \((1,1,1,0)\). Its last leading
principal pivot, index 44, determines the upper cutoff. Ordinary
rational elimination agrees with the fraction-free endpoint tests.
The exact Rayleigh witnesses also agree between the character-block
and full real-space computations.

## Labels

- **Reproduced.** The flat path argument of R483b §1 holds for the
  declared forest. The exact local template enumeration gives a
  numerical floor via the translated-face incidence count.
- **Reproduced by two algebraic scopes.** Exact positivity checks
  on the character blocks and direct periodic Rayleigh witnesses
  place the finite minima in the stated intervals. Review by
  another model family is pending.

## Evidence

For each free type \(e\), the script checks the full signed cubical
boundary identity in integer coordinates and checks that discarding
forest and prescribed links leaves only \(e\). An occurrence of a
face in a comparison with \(m_e\) swaps contributes the weight
\(m_e\). Thus Cauchy–Schwarz and summation over coarse translates
give the quadratic bound with constant 20. The frequencies of
swap counts \(1,2,3,4,5,6\) are \(17,15,6,5,1,1\), respectively.

The script verifies Hermiticity, the diagonal value six, and
conjugate-character symmetry. It emits receipts for all 16 and 24
exact Gram matrices of order 45. The failing-threshold
witness uses ordinary Gaussian elimination with rational
Eisenstein coordinates. Its quotient is recomputed directly from
free-link values and all periodic signed face curls on the full box.

The preregistration and arithmetic are in
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508/spectral-design.md`
and
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508/flat_spectrum.py`,
sealed at `cb6d0198\). The check ran under Python 3.10.12 in
19.20 seconds on one low-priority CPU with 17,536 KiB maximum
resident memory.

```sh
R508_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508
nice -n 10 timeout 300 python3 -E "$R508_PACKET/flat_spectrum.py" \
    > "$R508_EVIDENCE/spectrum.tsv" 2> "$R508_EVIDENCE/spectrum.log"
```

```text
0fd87527e7c8ff65ca3d811a250d51e70c2bbc4eacb84e60228489563278bfcc  spectral-design.md
3160cf0b6634e2c14ddcbb11d8c4d419f10d351c2e5b2aa58b7f57d3be088ac7  flat_spectrum.py
3de9ce5f6fb04c24de8c840297afeeff00005f019d6d200ca60b80a36a222787  spectrum.tsv
```

## Not done / not checked

The finite minima depend on the set of allowed periodic characters.
A nonflat curvature threshold requires a uniform bound on the
errors from curved adjoint transports and from the plaquette
acceleration, in addition to a coercivity floor. The floor here
uses local translated templates and is independent of the two
finite spectral values. The spectral test treats the pure-gauge
conjugates only. Different-family review remains pending.
