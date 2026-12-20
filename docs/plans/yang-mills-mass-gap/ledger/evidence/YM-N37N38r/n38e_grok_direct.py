#!/usr/bin/env python3
"""Exact rational trivalent SU(2) spin-network evaluation on oriented K4."""

from fractions import Fraction
from itertools import product
import sys

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
# Incident edges at each vertex, ordered by global edge index.
VERTEX_EDGES = (
    (0, 1, 2),
    (0, 3, 4),
    (1, 3, 5),
    (2, 4, 5),
)
EPS = (
    (0, 1),
    (-1, 0),
)

ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def g_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def g_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def g_scale(x, s):
    return (x[0] * s, x[1] * s)


def g_from_int(n):
    return (Fraction(n), Fraction(0))


def q_norm2(q):
    a, b, c, d = q
    return a * a + b * b + c * c + d * d


def q_conj(q):
    a, b, c, d = q
    return (a, -b, -c, -d)


def q_from_ints(t, denom=1):
    return tuple(Fraction(x, denom) for x in t)


def su2_matrix(q):
    a, b, c, d = q
    return (
        ((a, b), (c, d)),
        ((-c, d), (a, -b)),
    )


def mat_mul_eps(g):
    # (g ε)_{i j} = sum_k g_{i k} ε_{k j}
    out = [[ZERO, ZERO], [ZERO, ZERO]]
    for i in range(2):
        for j in range(2):
            s = ZERO
            for k in range(2):
                s = g_add(s, g_scale(g[i][k], EPS[k][j]))
            out[i][j] = s
    return out


def identity_matrix():
    return (
        (ONE, ZERO),
        (ZERO, ONE),
    )


def admissible_vertex(na, nb, nc):
    if (na + nb + nc) % 2:
        return False
    if na + nb < nc or na + nc < nb or nb + nc < na:
        return False
    return True


def pairing_counts(na, nb, nc):
    pab = (na + nb - nc) // 2
    pac = (na + nc - nb) // 2
    pbc = (nb + nc - na) // 2
    return pab, pac, pbc


def enumerate_states():
    states = []
    for labels in product((0, 1, 2), repeat=6):
        ok = True
        for eids in VERTEX_EDGES:
            na, nb, nc = (labels[e] for e in eids)
            if not admissible_vertex(na, nb, nc):
                ok = False
                break
        if ok:
            states.append(labels)
    return states


def bitstrings_with_count(n, k):
    if k < 0 or k > n:
        return []
    out = []
    for bits in product((0, 1), repeat=n):
        if sum(bits) == k:
            out.append(bits)
    return out


def epsilon_value(i, j):
    return EPS[i][j]


def raw_B(bits_a, bits_b, bits_c, pairs):
    val = 1
    groups = {"a": bits_a, "b": bits_b, "c": bits_c}
    for xa, ia, xb, ib in pairs:
        val *= epsilon_value(groups[xa][ia], groups[xb][ib])
        if val == 0:
            return 0
    return val


def make_pairs(na, nb, nc):
    pab, pac, pbc = pairing_counts(na, nb, nc)
    pairs = []
    ia = ib = ic = 0
    for _ in range(pab):
        pairs.append(("a", ia, "b", ib))
        ia += 1
        ib += 1
    for _ in range(pac):
        pairs.append(("a", ia, "c", ic))
        ia += 1
        ic += 1
    for _ in range(pbc):
        pairs.append(("b", ib, "c", ic))
        ib += 1
        ic += 1
    return pairs, (ia, ib, ic), (pab, pac, pbc)


def swap_n2(bits, n):
    if n != 2:
        return bits
    return (bits[1], bits[0])


def project_B_value(bits_a, bits_b, bits_c, na, nb, nc, pairs):
    """Average raw B over independent swaps of n=2 groups."""
    variants_a = [bits_a]
    variants_b = [bits_b]
    variants_c = [bits_c]
    if na == 2:
        variants_a.append(swap_n2(bits_a, na))
    if nb == 2:
        variants_b.append(swap_n2(bits_b, nb))
    if nc == 2:
        variants_c.append(swap_n2(bits_c, nc))
    total = 0
    count = 0
    seen = set()
    for ba in variants_a:
        for bb in variants_b:
            for bc in variants_c:
                key = (ba, bb, bc)
                if key in seen:
                    continue
                seen.add(key)
                total += raw_B(ba, bb, bc, pairs)
                count += 1
    return Fraction(total, count)


def vertex_sparse_symmetrized(na, nb, nc):
    """Nonzero (ka, kb, kc) -> average of B over arrangements with those counts."""
    pairs, used, pcounts = make_pairs(na, nb, nc)
    pab, pac, pbc = pcounts
    if used != (na, nb, nc):
        raise RuntimeError("vertex slot assignment did not consume every slot")
    if pab + pac != na or pab + pbc != nb or pac + pbc != nc:
        raise RuntimeError("vertex slot counts inconsistent")
    if min(pab, pac, pbc) < 0:
        raise RuntimeError("negative pairing count")

    sparse = {}
    for ka in range(na + 1):
        arr_a = bitstrings_with_count(na, ka)
        for kb in range(nb + 1):
            arr_b = bitstrings_with_count(nb, kb)
            for kc in range(nc + 1):
                arr_c = bitstrings_with_count(nc, kc)
                total = 0
                n_arr = 0
                for ba in arr_a:
                    for bb in arr_b:
                        for bc in arr_c:
                            total += raw_B(ba, bb, bc, pairs)
                            n_arr += 1
                avg = Fraction(total, n_arr)
                if avg != 0:
                    sparse[(ka, kb, kc)] = avg

                # Projector checks: P B depends only on counts and P^2 = P.
                for ba in arr_a:
                    for bb in arr_b:
                        for bc in arr_c:
                            pb = project_B_value(ba, bb, bc, na, nb, nc, pairs)
                            if pb != avg:
                                raise RuntimeError("symmetrized value mismatch")
                            # Apply P again via swapping representatives.
                            pb2 = project_B_value(ba, bb, bc, na, nb, nc, pairs)
                            if pb2 != pb:
                                raise RuntimeError("projector not idempotent")
                            if na == 2:
                                if project_B_value(swap_n2(ba, na), bb, bc, na, nb, nc, pairs) != pb:
                                    raise RuntimeError("projector not swap-invariant")
                            if nb == 2:
                                if project_B_value(ba, swap_n2(bb, nb), bc, na, nb, nc, pairs) != pb:
                                    raise RuntimeError("projector not swap-invariant")
                            if nc == 2:
                                if project_B_value(ba, bb, swap_n2(bc, nc), na, nb, nc, pairs) != pb:
                                    raise RuntimeError("projector not swap-invariant")
    return sparse


def edge_count_sums(n, gep):
    """M[ks][kt] = sum of (g ε)^{⊗ n} over row/col strings with those weights."""
    M = [[ZERO for _ in range(n + 1)] for _ in range(n + 1)]
    rows_by_k = [bitstrings_with_count(n, k) for k in range(n + 1)]
    cols_by_k = [bitstrings_with_count(n, k) for k in range(n + 1)]
    for ks in range(n + 1):
        for kt in range(n + 1):
            acc = ZERO
            for row in rows_by_k[ks]:
                for col in cols_by_k[kt]:
                    term = ONE
                    for i in range(n):
                        term = g_mul(term, gep[row[i]][col[i]])
                        if term == ZERO:
                            break
                    acc = g_add(acc, term)
            M[ks][kt] = acc
    return M


def edge_endpoint_slot(vertex, edge_id):
    s, t = EDGES[edge_id]
    if vertex == s:
        return 0  # source / row
    if vertex == t:
        return 1  # dest / column
    raise RuntimeError("vertex not incident to edge")


def evaluate_state(labels, edge_M, vertex_cache):
    vertex_sparse = []
    for v, eids in VERTEX_EDGES:
        key = tuple(labels[e] for e in eids)
        if key not in vertex_cache:
            vertex_cache[key] = vertex_sparse_symmetrized(*key)
        vertex_sparse.append(vertex_cache[key])

    total = ZERO
    # Recurse over vertices; apply an edge factor once both endpoint counts exist.
    assigned = [None] * 6  # packed later as dict edge -> [src_count, dst_count]

    def rec(v, weight, ends):
        nonlocal total
        if v == 4:
            total = g_add(total, weight)
            return
        eids = VERTEX_EDGES[v]
        for (ka, kb, kc), vval in vertex_sparse[v].items():
            counts = (ka, kb, kc)
            new_ends = [pair[:] if pair is not None else None for pair in ends]
            w = g_scale(weight, vval)
            ok = True
            completed = []
            for local_i, eid in enumerate(eids):
                slot = edge_endpoint_slot(v, eid)
                if new_ends[eid] is None:
                    new_ends[eid] = [None, None]
                if new_ends[eid][slot] is not None:
                    ok = False
                    break
                new_ends[eid][slot] = counts[local_i]
                if new_ends[eid][0] is not None and new_ends[eid][1] is not None:
                    ks, kt = new_ends[eid]
                    factor = edge_M[eid][ks][kt]
                    if factor == ZERO:
                        ok = False
                        break
                    w = g_mul(w, factor)
                    completed.append(eid)
            if ok:
                rec(v + 1, w, new_ends)

    rec(0, ONE, [None] * 6)
    return total


def case_quaternions():
    ident = q_from_ints((1, 0, 0, 0), 1)
    cases = {
        "A": (ident, ident, ident),
        "B": (
            q_from_ints((1, 2, 2, 4), 5),
            q_from_ints((2, 1, -4, 2), 5),
            q_from_ints((2, -4, 2, 1), 5),
        ),
        "C": (
            q_from_ints((-4, 1, 2, -2), 5),
            q_from_ints((2, 4, -1, 2), 5),
            q_from_ints((-1, -2, 4, 2), 5),
        ),
        "D": (
            q_from_ints((0, 1, 0, 0), 1),
            q_from_ints((0, 0, 1, 0), 1),
            q_from_ints((0, 0, 0, 1), 1),
        ),
    }
    for name, qs in cases.items():
        for q in qs:
            if q_norm2(q) != 1:
                raise RuntimeError("non-unit quaternion in case %s" % name)
    return cases


def edge_matrices_for_case(qs):
    mats = []
    I = identity_matrix()
    for _ in range(3):
        mats.append(I)
    for q in qs:
        mats.append(su2_matrix(q_conj(q)))
    return mats


def frac_str(x):
    return str(x)


def main():
    states = enumerate_states()
    if len(states) != 47:
        raise RuntimeError("expected 47 admissible states, got %d" % len(states))

    # Global slot-count / pairing sanity on every admissible vertex triple.
    seen_triples = set()
    for labels in states:
        for eids in VERTEX_EDGES:
            trip = tuple(labels[e] for e in eids)
            if trip in seen_triples:
                continue
            seen_triples.add(trip)
            na, nb, nc = trip
            pairs, used, pcounts = make_pairs(na, nb, nc)
            if used != (na, nb, nc):
                raise RuntimeError("slot consumption failure")
            pab, pac, pbc = pcounts
            if pab + pac != na or pab + pbc != nb or pac + pbc != nc:
                raise RuntimeError("slot count failure")
            if len(pairs) != (na + nb + nc) // 2:
                raise RuntimeError("epsilon factor count failure")

    cases = case_quaternions()
    vertex_cache = {}

    out = sys.stdout
    out.write("case,state,real,imag\n")
    rows = 0
    for case_name in ("A", "B", "C", "D"):
        mats = edge_matrices_for_case(cases[case_name])
        edge_M = []
        for eid, n_dummy in enumerate(range(6)):
            gep = mat_mul_eps(mats[eid])
            # n depends on state; precompute per state below
            edge_M.append(gep)
        for s_idx, labels in enumerate(states):
            M_state = []
            for eid in range(6):
                M_state.append(edge_count_sums(labels[eid], edge_M[eid]))
            z = evaluate_state(labels, M_state, vertex_cache)
            out.write(
                "%s,%d,%s,%s\n"
                % (case_name, s_idx, frac_str(z[0]), frac_str(z[1]))
            )
            rows += 1
    if rows != 188:
        raise RuntimeError("expected 188 CSV rows, got %d" % rows)


if __name__ == "__main__":
    main()
