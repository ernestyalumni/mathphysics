# CUDA mixed-incidence affine oracle

Build after both independent sources are frozen. Run only under the registered hardware claim.

```sh
nvcc -std=c++17 -O2 -arch=sm_86 active_twists.cu -o "$BUILD/active_twists"
"$BUILD/active_twists" pilot > "$OUT/primary-pilot.txt"
"$BUILD/active_twists" pilot --mutant wrong-01-23 > "$OUT/primary-mutant.txt"
```

After the pilot and mutant gates pass, use `active_twists full` under the full claim. Standard output uses the registered five decimal fields `GEOMETRY FIELD SAMPLE RANK MASK64`. The pilot has 3,939 rows and the full run has 12,393 rows.

The mixed-coordinate implementation uses the link-first elimination and parity-table method of YM-R450 at `7ede6026`. A row packs 96 link bits, six twist bits, and one sign across two 64-bit words. Each sample eliminates its link columns before intersecting the six-bit conditions. The allowed mask can be zero, with the link rank still reported. Every repeated sample retains its own sample id.

The optional mutant swaps twist columns 01 and 23. All three sign fields are formed from the unmutated geometry. On shape 0, field 0, sample 26, the pure 01 two-torus has rank zero. Its ordinary mask is \(6148914691236517205\), and the swapped mask is \(4294967295\). These are hand checks of the intended fault, with exact comparison deferred to the registered run.

At the largest shape the program requests 2,258,408 bytes of global data for 1,433 sample masks, one private 96-pivot array per sample, and the output records. The immutable device tables use 2,816 bytes. An occupied-bit mask keeps each thread's elimination from reading a pivot left over from a preceding field.
