//! The staple sum must follow the public `torus` field even if it is replaced after construction
//! (regression found in the Codex review of YM-N09: a tabulated neighbor list went stale).
use lattice_gauge::{su2::Quaternion, torus::Torus, wilson::Lattice};

#[test]
fn staple_follows_a_replaced_torus() {
    let mut lattice = Lattice::cold(&[2, 4], 1.0, 0, 0).unwrap();
    lattice.torus = Torus::new(&[4, 2]).unwrap();
    let link = lattice.torus.link_index(4, 0);
    lattice.links[link] = Quaternion::IDENTITY.scale(-1.0);
    assert_eq!(lattice.staple(0, 0).half_trace(), -2.0);
}
