# F4 independent exact total-color map and reduced-pair reconstruction result

Both registered independent stages of 689c46029 passed on the first invocation, with CPU claims released.

Stage A completed exit zero in .30 s with peak RSS 17,268 KiB. The two full 125-dimensional basis maps each have 691 nonzero entries. Both exact inverse compositions, total-weight preservation, zero-weight multiplicities, all 125 paired-basis values under noncentral conjugation, coefficient-side singlet projector, center-position and Euclidean metric mutation, invariant central-product factor and antisymmetric zero-product control passed. The independent forward and inverse CSV files are byte-identical to the corresponding primary files of d616456996:

- F4-forward-independent.csv SHA-256 c2e356a41bd1ded8ec1d2899930955b21a6f4f5bfb0e4e1c9c74f1597039e380.
- F4-inverse-independent.csv SHA-256 e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a.

Stage B completed exit zero in 12.11 s with peak RSS 21,888 KiB. It independently recovered all 594 Fourier values, using both full opposite-weight coefficient-dual reconstruction and the dimension-weighted center-product projection, from the sealed 15 reduced means and 3655 logical reduced pairs. The input hashes were respectively c059f6d96f1bde44aae8c0ed7c12dbf4edc946c3d62c2854833fa84568f50489 and 175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8. Both independently reconstructed Fourier tables agreed exactly, including all zeros. The independent output is byte-identical to all three primary Fourier outputs and the earlier sealed F2 Fourier table, SHA-256 011f6d4ced470b6a2e2e210ea834aae438e50e158d0154d4298058d4f4f88e2b. Reduced physical raw tables and the Fourier output remain in the computation records; this public receipt preserves their exact hashes.

This is a same-family independent algebraic check of the total-color metric and both central-weight reconstruction formulas on the exact cap-one physical coefficient table. The independent source does not generate those reduced pair coefficients from H. This does not establish their complete cap-two analogue, the omitted-tail uniform physical row sign, or any continuum mass bound.
