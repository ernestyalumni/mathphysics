# R496a pre-execution seal

Design 8154eba7. CUDA source f3dfb7ed, independent
offline Qwen CPU reader bb4d1208. The initial local draft
was discarded before any run because it used a collapsed
two-dimensional denominator. Provenance is in the paired
source note. The CUDA paths were built for RTX sm_86 with
FMA disabled. CPU uses long-double four-dimensional sums.

| Object | SHA-256 |
|:---|:---|
| CUDA source | c06712cb63f10194f2bcdb1aa2d98e79913822d63429356c9709ad2f4b21c29f |
| Desktop GPU executable | 871cb44becf555d5f1a69ccb91ef1e4f71ebe93b8eaf372abe3f5d82ce564a27 |
| Laptop GPU executable | 5a4032f32d21cf69ac288a0f51045ff9b33591a35391b72f851e139c8875bd86 |
| Offline Qwen source | df6bcbe92358bd3bee26894ba08d71833332204946fba2aa0ba4e23705cbb3a8 |
| Mac CPU executable | a1e7689c5d06533d4de0a79859616ed8fb58356b978f53649130f34dffd24ac0 |

Both readers use the exact fixed input dimensions
and enforce the stated variance bounds. Core comparison
is required before the optional stretch.
