/* Product tensor layout matches mapped_controls: [k, i*45+j].
   Operate only on initialized FLINT matrices from the same FLINT ABI. */
#include <flint/fmpz_mat.h>

static void add_scaled(fmpz *out, const fmpz *weight, const fmpz *value) {
    if (fmpz_is_one(weight)) {
        fmpz_add(out, out, value);
    } else {
        fmpz_addmul(out, weight, value);
    }
}

int f11_blossom_axis(fmpz_mat_t out, const fmpz_mat_t input,
                     const fmpz_mat_t weights, int axis) {
    const slong ni = 9, nj = 45, nk = 165;
    const slong sizes[] = {ni, nj, nk};
    if (axis < 0 || axis > 2 || out == input ||
        out->r != nk || input->r != nk ||
        out->c != ni*nj || input->c != ni*nj ||
        weights->r != sizes[axis] || weights->c != sizes[axis]) return 1;
    fmpz_mat_zero(out);
    for (slong dst = 0; dst < sizes[axis]; ++dst) {
        for (slong src = 0; src < sizes[axis]; ++src) {
            const fmpz *weight = fmpz_mat_entry(weights, dst, src);
            if (fmpz_is_zero(weight)) continue;
            if (axis == 2) {
                for (slong col = 0; col < ni*nj; ++col)
                    add_scaled(fmpz_mat_entry(out, dst, col), weight,
                               fmpz_mat_entry(input, src, col));
            } else {
                const slong stride = axis == 0 ? nj : 1;
                const slong other_size = axis == 0 ? nj : ni;
                const slong other_stride = axis == 0 ? 1 : nj;
                for (slong k = 0; k < nk; ++k) {
                    for (slong t = 0; t < other_size; ++t) {
                        slong base = t*other_stride;
                        add_scaled(fmpz_mat_entry(out, k, base+dst*stride), weight,
                                   fmpz_mat_entry(input, k, base+src*stride));
                    }
                }
            }
        }
    }
    return 0;
}

int f11_blossom_min(fmpz_mat_t out, const fmpz_mat_t input) {
    if (out->r != 1 || out->c != 1 || input->r != 165 || input->c != 405) return 1;
    const fmpz *best = fmpz_mat_entry(input, 0, 0);
    for (slong k = 0; k < input->r; ++k) {
        for (slong c = 0; c < input->c; ++c) {
            const fmpz *v = fmpz_mat_entry(input, k, c);
            if (fmpz_cmp(v, best) < 0) best = v;
        }
    }
    fmpz_set(fmpz_mat_entry(out, 0, 0), best);
    return 0;
}
