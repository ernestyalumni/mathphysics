# YM-R450b. Exact mixed-axis affine twist comparison

Both CUDA devices and an independent Opus cycle-space implementation on ARM64 matched all **12,393** exact rank and affine-class records. The result extends the strongly collapsed R450 fixtures to \((1,1,2,2)\), \(2^4\) and \((2,2,2,3)\). Each design has 1,280 fixed density masks and explicit coordinate two-torus, full-incidence and singleton checks. The 3,939-row pilot agreed before full replay. The full masks have link ranks \(3V-3\), identify classes 0 and 37 in the first two sign fields, and detect the registered inconsistent flipped sign field. The 01/23 column mutant fails on its designated two-torus witness.

The CUDA implementation tracks link-column pivots while maintaining augmented equations. The independent oracle identifies dependencies of active boundaries and evaluates their six seam periods and sign pairings. It also compares two seam placements and checks the pure coordinate planes. These are independent synthetic topology controls, not physical Wilson draws and not a timing statement on a large torus.

Registration ba3e7af7, CUDA 6378c3ce, independent cee04d7e, comparison 86fe9061. The complete stream has SHA-256 6d5051858abbc35290601ddba29cb570e3218db490a83c5f58ca4ee1d424e45b. All allocations were released. The next application is the separately registered one-cut Wilson feasibility pilot R453.
