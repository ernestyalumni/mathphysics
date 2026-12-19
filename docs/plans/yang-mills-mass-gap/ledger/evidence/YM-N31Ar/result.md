# YM-N31Ar independent arithmetic results

The source was frozen at 338bd27f8 before any inspection of
the primary reducer or its output. The preregistered one-core
CPU run completed in 2.98 seconds with maximum RSS 12,928 KiB.
No errors. Output SHA-256:

d88b2d44b4363e0ee08779bd5f87f040a602fe427cc0ffbe8bf129911cad8e9a

All nine temporal fixtures passed the depth-256 vs depth-512
nested interval checks. All five primary predictions passed.
The edge-sharing coefficient b was strictly negative on every
registered coupling in the full transfer, so the known largest
graph eigenvalue determines each of the one- and two-cube
lowest response values.

| t | full one-cube lower | full two-cube lower |
|---:|---:|---:|
| 1/4 | 0.123071297634760972 | 0.122315699938702531 |
| 1 | 0.099156197924195319 | 0.088484675376669311 |
| 2 | 0.059835169666966751 | 0.028170910691103319 |
| 2.3898 | 0.049853740646577374 | 0.009996177526567552 |
| 5/2 | 0.047693376573869793 | 0.005578971674145468 |
| 3 | 0.041158319083130850 | -0.010865030375201730 |
| 4 | 0.039711696096352952 | -0.030955755412824826 |
| 8 | 0.077035693033836862 | -0.065657027880271796 |
| 64 | 0.679946670407871239 | -0.500871541131912864 |

Each upper endpoint is the indicated lower endpoint plus
(10^{-18}). There is a sign change between the grid values
2.5 and 3. No uniqueness of the zero is claimed.
The two-cube Perron radius is enclosed by
[11.123105625617660549,11.123105625617660550].
At t=64 the two-cube coefficient divided by t is enclosed by
[-0.007826117830186139,-0.007826117830186138], and the
difference from the limiting rotor value by
[0.000049510893728507,0.000049510893728508].
The fundamental-only magnetic and electric coefficients are
strictly positive over the entire allowed graph interval
[0,24] at every fixture.

The safe signed windows (0<|s|\le s_{\rm safe}) below charge
at most half the strict quadratic coefficient margin to the
quartic term. They apply to the actual all-spin open transfer.

| t | one cube | two cubes |
|---:|---:|---:|
| 2.3898 | 0.000000109985242118907585987712 | 0.000000014652767237604196376620 |
| 4 | 0.000000561860584192146239804243 | 0.000000147590084706038013316127 |

After both outputs were frozen, the primary file at c837d41df
(ledger/evidence/YM-N31A/primary.txt) was opened. The independent
continued-fraction and principal positive-series methods gave
86 exact interval, sign, lower-endpoint or signed-window
inclusion agreements. In particular all 18 full graph enclosures
and all 18 x,w enclosures coincide at 18 decimal places, as do
the 9 b enclosures, the radius, the limiting rotor coefficient,
the rotor difference, and the displayed truncation lower bounds.
The primary two-cube windows 2^-27 and 2^-23 are inside the
respective independent safe windows. No primary input or result
was used to adapt this reducer.

This is a same-model-family calibration with different arithmetic
algorithms. Independent-family review remains necessary. The
very small spatial windows are finite anisotropic tests of the
quadratic sign only, without an isotropic, periodic, or
continuum mass-gap conclusion.
