// Exact FLINT tensor-axis copies, with no polynomial or Bernstein logic.
#include <flint/fmpz_mat.h>

extern "C" int ym_f11_repack_second(
    fmpz_mat_struct* dst, const fmpz_mat_struct* src,
    slong n1, slong n2, slong n3
) {
    if (n1 <= 0 || n2 <= 0 || n3 <= 0 || dst == src ||
        fmpz_mat_nrows(src) != n1 || fmpz_mat_ncols(src) != n2*n3 ||
        fmpz_mat_nrows(dst) != n2 || fmpz_mat_ncols(dst) != n1*n3)
        return 1;
    for (slong j=0; j<n2; ++j)
        for (slong i=0; i<n1; ++i)
            for (slong k=0; k<n3; ++k)
                fmpz_set(fmpz_mat_entry(dst,j,i*n3+k),
                         fmpz_mat_entry(src,i,j*n3+k));
    return 0;
}

extern "C" int ym_f11_repack_third(
    fmpz_mat_struct* dst, const fmpz_mat_struct* src,
    slong n1, slong n2, slong n3
) {
    if (n1 <= 0 || n2 <= 0 || n3 <= 0 || dst == src ||
        fmpz_mat_nrows(src) != n2 || fmpz_mat_ncols(src) != n1*n3 ||
        fmpz_mat_nrows(dst) != n3 || fmpz_mat_ncols(dst) != n1*n2)
        return 1;
    for (slong k=0; k<n3; ++k)
        for (slong i=0; i<n1; ++i)
            for (slong j=0; j<n2; ++j)
                fmpz_set(fmpz_mat_entry(dst,k,i*n2+j),
                         fmpz_mat_entry(src,j,i*n3+k));
    return 0;
}

extern "C" int ym_f11_minimum_index(
    const fmpz_mat_struct* src, slong* ri, slong* ci
) {
    const slong nrows=fmpz_mat_nrows(src);
    const slong ncols=fmpz_mat_ncols(src);
    if (nrows<=0 || ncols<=0 || ri==nullptr || ci==nullptr)
        return 1;
    *ri=0;
    *ci=0;
    for (slong i=0; i<nrows; ++i)
        for (slong j=0; j<ncols; ++j)
            if (fmpz_cmp(fmpz_mat_entry(src,i,j),
                         fmpz_mat_entry(src,*ri,*ci))<0) {
                *ri=i;
                *ci=j;
            }
    return 0;
}
