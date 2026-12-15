# K5c7a. Residual tensors for the entire open-cube interval

## Scope

Work with the full open SU(2) cube of K5c1 `8745f2a9`.
Use K5c3 `05e2d48e` degree-20 Schur probes and the
five Y nodes of K5c6b `23d2779d`. Keep the free seed
space P exactly. The complement Q is \(K\ge9\).
The aim is to certify estimates for **every** \(0\le c\le2\)
with the same trial span, including the interval of
extrapolation above \(7/4\). This first registration
fixes the arithmetic inputs. No interpolation, root or
thermal test is made here. Those need a separate design.

## Exact task

Use the same K5c1 graph, signed coordinates and K5c3
expanded file as K5c6a `0bb5f9d2`. Let \(D=420^4\),
\(R_0=(10!(6!)^3)^8\), with diagonal physical metric R.
Use blocks A, E, T and their unnormalized marks w. In
the A block include both the G and A complementary
directions, as they transform identically. In each
block use nodes \(1/2,1,3/2,7/4\) in this order, two
directions G then A at each node in the scalar block.
With y the K5c3 integer vector in Q, set
\[
       u=-y\quad\text{except in E},\qquad
       u_E=-(2-I_\rho-I_\rho^2)y .
\]
Here \(\rho\) is the cyclic rotation used in K5c6a.
For each link cap \(J=3,4,5\) separately project each u
onto words with maximum label at most J. The projector
preserves the signed symmetries. These m columns, m=8
or 4, together with the free seeds span the corresponding
Y space because the nonzero raw scales can be undone.

Build \(1+3m\) integer columns in Q numbered from zero,
\[
     H=(D Q S w,\ u_i,\ K u_i,\ D Q S u_i).
\]
In this formula each successive family occupies m
consecutive positions. In particular the first entry
is \(2D x\) where \(x=QMw,\ M=S/2\). **Do not cap
outputs** after the S operation. They include degree
22 and 24 and any newly generated link labels. This
is the complete residual, since one S adds at most
four total units. In the first moment table of K5c6a
these outputs had zero overlap with the trial vectors
and could be omitted.

Emit integer upper triangular entries
\(R_0 H_i^* R \Pi H_j\) as decimal rows

    J block bucket i j value

in cap, block A,E,T, bucket and index order. Bucket
zero includes all Q with degree at most twenty, and
all column pairs. Each subsequent bucket k is the
projector to degree above twenty and \(K=k\), for
**every** distinct K in those two shells on the
full graph in increasing order. Use all upper
triangular pairs in the last m columns only there,
including exact zeros. There is no other support.
Check the minimum bucket k is at least 43 and the
maximum at most 96.

## Predictions and controls

- Compare every integer against a separately written
  CPU reducer starting from the raw graph and expanded
  probes. Expect complete agreement. Register resource
  claims first, use one niced core per participating
  host and retain discrepancies.
- Require \(\|x\|^2/\|w\|^2\) to give \(11/4\)
  in A and \(5/4\) in E and T. Require the metric
  symmetry of K and S on the u entries, and strictly
  positive Gram determinants for each successive u
  prefix.
- Rebuild all G,A,E,T positive Y-node pairs from
  the bucket zero products, including the free seed
  coefficients and the vacuum pole. Compare to all
  corresponding K5c6a raw forms. Require agreement
  with all 168 triples (56 at each cap).
- Expect strictly positive residual weight above degree
  twenty for every positive node and representative
  in all three caps. At least one diagonal contribution
  must come from degree 24, which is not reachable if
  the single-hop degree rule is incorrectly set at two.
  Require at least one change in the high-shell table
  from cap four to five. These are arithmetic tests of
  the discarded states, not predictions of the error
  made in the energy.
