# R491 acquisition and reduction seal

Design b10ed651, coordinate clarification 27410ca8.
Masked acquisition 75c08a21 preserves the native CUDA
update source and uses only a filtered class list.
Quaternion reducer fb67ee78, independent Cursor
Grok complex matrix reducer 70c0f8c8, and paired
comparison 133bb746. No runs preceded this seal.

| Object | SHA-256 |
|:---|:---|
| Native CUDA source | 08051dbb0d2b2fb5332aebd2e275748f37da4e0b653ec0a07e8f49aed58f4de0 |
| Masked sampler source | 6c2b0c23edb622093c8af5a3f52b2a90c0dc00205377a7cb9fd51122eb861e04 |
| Desktop CUDA executable | 8cdd18b52884dc9108d8b795543f7fa4ffef968d2d2e9d587b26f0ba7d2a3d37 |
| Laptop CUDA executable | 7a99803354ef736275d3baf2fc6da40575adc188bb1539b7a75c8423e9000ea7 |
| Quaternion source | a7aede961a75bf609527c1627ae352817303607340eac321114d4f1dcf0b37ce |
| Desktop quaternion executable | f74d67cc4863f7ff90a8d49cedfb65b5393c2d4c2ce620b80e44406390c54877 |
| Grok matrix source | af45d464a689d83b8a423708abe92288f33a6e64165733c0a6d7f5d762352042 |
| Mac matrix executable | 36fbd911d296a62b255eb337d0124617c2cb6e06fe697cf3bed0b97f090aa4ae |
| Python comparator | 2f71df85fc55077e421a10a34bdd79c0ca403f970becb6ab130378247d0906e1 |

The raw Kimi response was incomplete and was not used.
The completed Grok matrix algebra and its independent
Cholesky solve were preserved. Output normalization
and registered header checks were aligned before the
independent binary was built, with raw provenance
recorded alongside that source.
