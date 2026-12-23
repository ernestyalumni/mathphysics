// Prospective GLUE6q directed FP64 interval kernel. No GPU run is registered here.
// Input masses are already normalized and directed by the exact host reader.
#include <cuda_runtime.h>
#include <math_constants.h>
#include <cstdint>
#include <cstddef>
#include <cmath>

struct OverlapQuery {
    std::uint32_t first;
    std::uint32_t second;
    double lower_u;
    double upper_u;
    double witness_u;
};

struct OverlapResult {
    double lower_h;
    double upper_h;
    std::uint32_t flags;
};

enum : std::uint32_t {
    InvalidInput = 1u,
    // A lower endpoint, per-row rounded term, or the final lower sum is zero.
    NonpositiveLower = 2u,
    UnusableUpperDenominator = 4u,
    InconsistentBounds = 8u
};

__device__ double denominator_up(double a, double b, double u) {
    const double left = __dmul_ru(__dsub_ru(1.0, u), a);
    const double right = __dmul_ru(u, b);
    return __dadd_ru(left, right);
}

__device__ double denominator_down(double a, double b, double u) {
    const double left = __dmul_rd(__dsub_rd(1.0, u), a);
    const double right = __dmul_rd(u, b);
    return __dadd_rd(left, right);
}

__device__ bool valid_mass(double lower, double upper) {
    return isfinite(lower) && isfinite(upper) && lower >= 0.0 && upper > 0.0
           && lower <= upper;
}

// One CUDA block per pair/interval query. Use a power-of-two block size <= 256.
// Columns are contiguous: masses[column * row_count + row].
// u endpoints and the witness are exact binary64 points in [0,1]; a host
// choosing dyadics through depth 52 can represent them exactly.
extern "C" __global__ void harmonic_overlap_intervals(
    const double* mass_lower, const double* mass_upper,
    std::uint32_t row_count, std::uint32_t column_count,
    const OverlapQuery* queries, std::uint32_t query_count,
    OverlapResult* results) {
    const std::uint32_t query_index = blockIdx.x;
    if (query_index >= query_count) return;
    const OverlapQuery query = queries[query_index];
    const unsigned tid = threadIdx.x;
    if (blockDim.x > 256 || (blockDim.x & (blockDim.x - 1)) != 0 ||
        row_count == 0 || query.first >= column_count || query.second >= column_count ||
        !isfinite(query.lower_u) || !isfinite(query.upper_u) || !isfinite(query.witness_u) ||
        query.lower_u < 0.0 || query.upper_u > 1.0 ||
        query.lower_u > query.witness_u || query.witness_u > query.upper_u) {
        if (tid == 0) results[query_index] = {0.0, 1.0, InvalidInput};
        return;
    }
    if (query.first == query.second) {
        // Actual columns normalize exactly. The host verifies the input table.
        if (tid == 0) results[query_index] = {1.0, 1.0, 0u};
        return;
    }
    __shared__ double lower_sum[256];
    __shared__ double upper_sum[256];
    __shared__ std::uint32_t status[256];
    double lower = 0.0;
    double upper = 0.0;
    std::uint32_t flags = 0u;
    for (std::size_t i = tid; i < row_count; i += blockDim.x) {
        const std::size_t first = static_cast<std::size_t>(query.first) * row_count + i;
        const std::size_t second = static_cast<std::size_t>(query.second) * row_count + i;
        const double a_lo = mass_lower[first];
        const double a_hi = mass_upper[first];
        const double b_lo = mass_lower[second];
        const double b_hi = mass_upper[second];
        if (!valid_mass(a_lo, a_hi) || !valid_mass(b_lo, b_hi)) {
            flags |= InvalidInput;
            continue;
        }
        // Monotonicity in a,b lets us use their lower endpoints in both the
        // numerator and denominator. The affine denominator is maximized at
        // an interval endpoint. Every operation rounds in the safe direction.
        if (a_lo > 0.0 && b_lo > 0.0) {
            const double denominator = fmax(denominator_up(a_lo, b_lo, query.lower_u),
                                            denominator_up(a_lo, b_lo, query.upper_u));
            const double numerator = __dmul_rd(a_lo, b_lo);
            if (denominator > 0.0 && isfinite(numerator)) {
                const double term = __ddiv_rd(numerator, denominator);
                if (isfinite(term) && term >= 0.0) {
                    // Positive exact products can round down to zero, even
                    // when the other rows keep the total lower bound positive.
                    if (term == 0.0) flags |= NonpositiveLower;
                    lower = __dadd_rd(lower, term);
                } else {
                    flags |= NonpositiveLower;
                }
            } else {
                flags |= NonpositiveLower;
            }
        } else {
            flags |= NonpositiveLower;
        }
        // At an exact witness point substitute upper mass endpoints. A zero
        // downward-rounded denominator is handled by the universal h<=1 cap.
        if (query.witness_u != 0.0 && query.witness_u != 1.0) {
            const double denominator = denominator_down(a_hi, b_hi, query.witness_u);
            if (denominator > 0.0) {
                const double term = __ddiv_ru(__dmul_ru(a_hi, b_hi), denominator);
                if (isnan(term) || term < 0.0) {
                    flags |= UnusableUpperDenominator;
                    upper = CUDART_INF;
                } else {
                    upper = __dadd_ru(upper, term);
                }
            } else {
                flags |= UnusableUpperDenominator;
                upper = CUDART_INF;
            }
        }
    }
    lower_sum[tid] = lower;
    upper_sum[tid] = upper;
    status[tid] = flags;
    __syncthreads();
    for (unsigned stride = blockDim.x / 2; stride != 0; stride /= 2) {
        if (tid < stride) {
            lower_sum[tid] = __dadd_rd(lower_sum[tid], lower_sum[tid + stride]);
            upper_sum[tid] = __dadd_ru(upper_sum[tid], upper_sum[tid + stride]);
            status[tid] |= status[tid + stride];
        }
        __syncthreads();
    }
    if (tid == 0) {
        double h_lo = lower_sum[0];
        double h_hi = (query.witness_u == 0.0 || query.witness_u == 1.0)
                          ? 1.0 : fmin(1.0, upper_sum[0]);
        flags = status[0];
        if (!(h_lo >= 0.0 && h_lo <= h_hi && h_hi <= 1.0)) {
            flags |= InconsistentBounds;
        }
        if ((flags & (InvalidInput | InconsistentBounds)) != 0u) {
            h_lo = 0.0;
            h_hi = 1.0;
        }
        if (!(h_lo > 0.0)) flags |= NonpositiveLower;
        results[query_index] = {h_lo, h_hi, flags};
    }
}
