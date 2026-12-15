# R483a arithmetic seal

The design and control predictions were committed at 7af53fa5.
The Walsh-character reader is frozen at e30f9d0f. The
independent Kimi real-space reader is frozen at 90e7ed1d.
It constructs the fine plaquette Hessians in physical
real space and obtains the inverse by translating
character-sector inverses. Both programs test the pure
gradient and the dimension-two disk predictions.
The compiler used C++17, -O2 and strict warnings.

| Object | SHA-256 |
|:---|:---|
| Primary source | b1ac9770878f27b11be4c67675575984db69d2f5329fef2d5e40e6da0b85f90a |
| Primary x86-64 executable | 7539a2b201357848bdfc8d575aa70f839dc81b602fa663e6417699234e636994 |
| Independent source | 3e6c78a79b70439d5200e01590e9506267dd4a324cafb82c303862680a29c9f8 |
| Independent ARM64 executable | 53e4dee8688af5050b27a1082d4569ce823a7d1bc56edcbf2e07ec33d04bc7f9 |

The tolerance is exact equality of complete streams for
these fixed finite-field records. This validation addresses
the arithmetic in R483 (3). It does not test the
thermodynamic limit or certify a four-dimensional
rational reconstruction by itself.
