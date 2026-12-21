# F11 exact old cap-two held-out reconstruction gate

Prospective additional check before any new uniform Fourier coefficients
are read. The earlier E2d fully active three-rim physical K=2 grid20
fixture was registered at 1376d0c73 on the independent Cartesian
branch. The six exact rational moments separately evaluated by the
GPU/spin consumer and the Mac Cartesian oracle matched all residues
and final rational values (E2d result notes). The old sealed
moment CSV SHA-256 is
6120ac80092a7462a62ba0ac5529d01f305d3bac53b07d0a8510fd82a9ae05c4.
Schema moment,re_num,re_den,im_num,im_den with M,Z,U,V,U0,V0
in that order, each imaginary part zero. No old values or new
uniform moment values are used to construct this source.

Fixed rational ancestor quaternions in the registered order
x12=(1,2,2,4)/5, x13=(2,1,-4,2)/5, x23=(2,-4,2,1)/5.
The isotropic grid20 coefficients, all three active rims and
the omitted-spin-free cap-two physical row are the same
benchmark. Direct dot products and determinant give invariant
tuple (a1,a2,a3,p,q,r,omega) =
(1/5,2/5,2/5,2/25,0,-2/5,-18/25). This is an independent
held-out evaluation of the complete all-ancestor polynomial,
checking common orientation and overall scale/contraction
conventions end-to-end. It must recover all six old exact
moment fractions, not an interval or epsilon-adjusted value:
the old and new coefficient grids are identical. A disagreement
is a reconstruction failure; do not proceed to signs.

The primary F11 driver requires an additional --heldout-moments
SEALED_OLD_CSV argument and checks all six full polynomial
values after its conversion, before any chart formation or
sign test. The scheduler passes this argument to every chart.
A standalone preliminary gate runs exactly the conversion and
held-out check without forming any chart, to isolate gate failure
before allocating the eight-chart schedule:

    python3 -B F11-heldout-reconstruction-check.py --fourier SEALED_FOURIER --fourier-sha256 SHA --conversion SEALED_F1B --heldout-moments SEALED_OLD_CSV --output-dir NEW_DIRECTORY

One niced CPU, 60 s/512 MiB, fresh sample and claim/release,
no GPU or new physical acquisition. Source freeze before
uniform physical input. Run once after the complete physical
coefficients are independently sealed and PI dispatches. Preserve
private invariant.csv and heldout.json (exact six values and
read hash), logs and resource receipt. Every dispatched chart
also writes its own heldout.json with the same exact check.
The separate independent F11 verifier independently evaluates the
old fixture using its own exact reconstruction, and checks all
six fractions against the sealed old table. No change to
manifest or tree schema, proof thresholds, resource caps of
actual chart work or finite/full-spin interpretation.
