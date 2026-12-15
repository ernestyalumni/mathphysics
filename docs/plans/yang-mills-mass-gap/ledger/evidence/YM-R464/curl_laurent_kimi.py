"""
Independent exact walk arithmetic for the twisted curl control.

Let U_j be the signed forward translation and d_j = U_j - I.  The scalar
stencil is

    H = sum_j d_j^* d_j = sum_j (2I - U_j - U_j^{-1}).

If D is the twisted gradient and A = C^*C, then CD = 0 and, with B = DD^*,
A + B = H on each of the three edge components.  Moreover AB = BA = 0.
Consequently, for every m > 0,

    A^m = H^m I_3 - B^m,
    tr(B^m) = tr((DD^*)^m) = tr((D^*D)^m) = tr(H^m),

so tr(A^m) = 3 tr(H^m) - tr(H^m) = 2 tr(H^m).  This argument is only for
m > 0; at m = 0 the edge space has 3V coordinates.

On the infinite lattice the scalar walk polynomial is

    h = 6 - sum_j (z_j + z_j^{-1}).

Only displacements divisible by every side contribute to a finite-torus
return.  If displacement_j = n_j L_j, the seam sign is
(-1)^(mask_bit_j * n_j).  Indeed U_j^L_j = (-1)^mask_bit_j I, and likewise
for the negative power.  Since the U_j commute, every returning word with
those net displacements has exactly this sign, independently of its starting
site; backtracking seam crossings cancel in pairs.  Thus the walk expansion
can ignore seams until full returns are classified by their winding parities.
"""

MODULUS1 = 1000000007
MODULUS2 = 1000000009
SHAPES = ((2, 2, 2), (2, 3, 4), (4, 4, 4), (4, 6, 8), (8, 8, 8))
MOVES = ((1, 0, 0), (-1, 0, 0),
         (0, 1, 0), (0, -1, 0),
         (0, 0, 1), (0, 0, -1))


def make_walk_powers(maximum):
    # powers[m][displacement] is the exact coefficient of h^m.
    powers = [{(0, 0, 0): 1}]
    for _ in range(maximum):
        following = {}
        for (x, y, z), coefficient in powers[-1].items():
            origin = (x, y, z)
            following[origin] = following.get(origin, 0) + 6 * coefficient
            for dx, dy, dz in MOVES:
                destination = (x + dx, y + dy, z + dz)
                following[destination] = (
                    following.get(destination, 0) - coefficient
                )
        powers.append(following)
    return powers


def main():
    powers = make_walk_powers(10)
    row_count = 0

    for length1, length2, length3 in SHAPES:
        volume = length1 * length2 * length3

        # Separate m=0 dimension check: the factor-two identity does not apply.
        scalar_trace_zero = volume * powers[0][(0, 0, 0)]
        edge_coordinates = 3 * volume
        assert scalar_trace_zero == volume
        assert edge_coordinates == 3 * scalar_trace_zero
        assert edge_coordinates != 2 * scalar_trace_zero

        parity_sums_by_power = []
        for m in range(1, 11):
            # Index bit j records the parity of winding n_j, axis order x,y,z.
            parity_sums = [0] * 8
            for (x, y, z), coefficient in powers[m].items():
                if (x % length1 != 0 or y % length2 != 0
                        or z % length3 != 0):
                    continue
                winding1 = x // length1
                winding2 = y // length2
                winding3 = z // length3
                key = ((winding1 & 1)
                       | ((winding2 & 1) << 1)
                       | ((winding3 & 1) << 2))
                parity_sums[key] += coefficient
            parity_sums_by_power.append(parity_sums)

        for mask in range(8):
            for m in range(1, 11):
                closed_sum = 0
                for key, coefficient in enumerate(
                        parity_sums_by_power[m - 1]):
                    # bin/count is Python 3.9 compatible; odd parity means -1.
                    if bin(mask & key).count("1") & 1:
                        closed_sum -= coefficient
                    else:
                        closed_sum += coefficient

                exact_curl_trace = 2 * volume * closed_sum

                # First-order moment: tr(C^*C) = 12V for every shape and mask.
                if m == 1:
                    assert closed_sum == 6
                    assert exact_curl_trace == 12 * volume

                residue1 = exact_curl_trace % MODULUS1
                residue2 = exact_curl_trace % MODULUS2
                assert 0 <= residue1 < MODULUS1
                assert 0 <= residue2 < MODULUS2

                print("CURL", f"{length1},{length2},{length3}",
                      mask, m, residue1, residue2)
                row_count += 1

    assert row_count == 400


if __name__ == "__main__":
    main()
