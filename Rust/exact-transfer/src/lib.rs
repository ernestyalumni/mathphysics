//! Exact rational transfer chains on small positive models.
//!
//! `exact` holds the shared arithmetic (rationals, integer matrices with a common scale, accurate
//! logarithms, Python-compatible number formatting). `ladder` is the interacting seam model with two
//! contraction orders (enumeration and transfer in time) and its temporal blocks. `column` contracts
//! the same weights along the ring and gives spatial blocks.
pub mod column;
pub mod exact;
pub mod ladder;
pub mod z2_slab;
