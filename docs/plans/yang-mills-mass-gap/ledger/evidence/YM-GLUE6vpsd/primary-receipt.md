# GLUE6v exact finite PSD primary synthetic receipt

**Primary PASS on the prospective 34-case corpus.** Source `6ea0ea5cb08e5a0a0616eac1701dcaa8b3e43e80` and independent reference source `75408225097bb5a79126eaf58edfca153f98e35e` were both frozen before execution. The independent reference admitted all input fixtures before the primary acquired output. Source and predictions were unchanged. Independent computational replay of the primary certificate is pending as of this receipt.

All 34 expected case statuses agree with the registration (17 PASS, 11 designated mathematical FAIL, 4 INVALID, 2 UNRESOLVED). All 11 FAIL cases have a strictly negative rational witness field. A read-only status summary of the sealed file found the expected case IDs, schema, counts and input hash. The two-exterior general polynomial failure witness is rescaled by the inverse-affine reconstruction; its reported form is -40/9, while the registered unit-test value at the midpoint is -1/160. The common-kernel, rare endpoint, zero-diagonal and lifted Schur witnesses have values -1/64, -1/160000, -1/8 and -3/32, respectively. The narrow-interval scalar control produced a negative rational value -8951/38654705664000000. These are synthetic fixtures.

## Seals and resources

- Primary source SHA256 `a63dd109cf76b279db98014ad43c8a88a1d752160a0abdee583fa1c7220d0e8e`.
- Fixture SHA256 `112b548bd224c96e9797e20f3c9c4c60702b2aa9cded030df6521630f51b34d9`.
- Registration SHA256 `b6e48438b8d913920695b7e44416c2024ef3c05d420a0683d336f7fd2388063f`.
- Generic certificate `workspace2/Data/Reviews/YM-GLUE6vpsd-synthetic-6ea0ea5c/certificate.json` (relative to OpenClaw workspace), SHA256 `d465e609fa4414c91914f79bbb6278357a7679e98ca8a525eb86ea48f3194831`, 53469 bytes. Full generic timing and status logs are retained alongside it.
- The first attempt to sample ym-mon within the default tool sandbox exited on its GPU UUID array handling; a normal host resource sample then succeeded. After the independently frozen reference CPU released, a fresh ym-mon sample reported CPU 22.5%, four runnable, 44 C, 5.2 GiB memory available (16% advisory), zero memory/swap stalls and mounted Expansion. A one-desktop-CPU claim was recorded in STATUS. A single `timeout 90s nice -n 19 python3 -B finite_psd.py fixtures.json certificate.json` under 256 MiB address-space limit ran and exited 0, wall 0.11 s, peak RSS 17704 KiB. The claim was released. No GPU was used, and the checker was not retried.

The exact independent reader must replay normalized data, moments, endpoint/pair certificates, and direct witness validity before the implementation is relied on. No physical Wilson data, native grid, truncation, local channel or joint conditional path moment was acquired.
