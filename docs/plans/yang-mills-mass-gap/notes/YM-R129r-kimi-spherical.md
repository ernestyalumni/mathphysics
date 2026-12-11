# YM-R129r independent review of the full Wilson seed on the strong-coupling box

Kimi K3.1 Pro independently rederived the paper argument at `e3dacf96`, from the public note with no tools or numerical outputs supplied. The table identifies the exact inputs and verbatim review.

| Item | SHA-256 |
| --- | --- |
| Public note | `6a6d23cd4fe97264edfcb464a59190532749ffe51d6e1fe555878588c111d874` |
| Supplied input | `6a6d23cd4fe97264edfcb464a59190532749ffe51d6e1fe555878588c111d874` |
| Verbatim review, `ledger/evidence/YM-R129r/kimi-output.md` | `15a5db6d350994a54c1c47d1d5066c433f2bd883580e0b864b974cf1d76c6108` |

The reviewer accepts the normalized gauge projection, magnetic multiplication and rank-one comparison, the full-sector trace, orthogonal moment domination, and the Gaussian determinant. Its independent series checks at the weaker endpoints agree with the registered rational oracle. The proof that one directed bound covers the entire interval is also accepted. The physical system is the single fixed-geometry pure isotropic Wilson box with short side two. These bounds do not extend to bare couplings on a continuum-returning family.

The reviewer did not independently execute or reconstruct the 64-site elimination arithmetic at the stronger endpoints 0.326 and 0.348. The original source branch supplies the deterministic Rust routine and its output. Independent arithmetic at those two endpoints remains outstanding in this review. Neither the presence of the author output nor a second reader's review of the recursion is an independent reproduction of those numbers.
