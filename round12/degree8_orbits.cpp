// Orbit Gram evaluator for the order-eight SDP. See round8's Young symmetrizer.
#include "../round8/code/fast_orbit_n8_deg8.cpp"

extern "C" void eval_gram_subset(
    int begin, int end, const double* matrices, const uint8_t* perms,
    const uint16_t* composition, const int8_t* outer_sign, int outer_count,
    const uint16_t* coset, const int8_t* coset_sign, int coset_count,
    int transpose_sign, int features, const int32_t* degrees, const int32_t* edges,
    int pairs, const int32_t* left, const int32_t* right, const int32_t* counts,
    const int32_t* offsets, double* output) {
    std::vector<double> sums(coset_count), work(G8);
    std::vector<double> orbit(static_cast<size_t>(features) * G8);
    std::vector<uint8_t> required(features);
    for (int point = begin; point < end; ++point) {
        std::fill(required.begin(), required.end(), 0);
        for (int c = 0; c < pairs; ++c) {
            if (point < counts[c]) required[left[c]] = required[right[c]] = 1;
        }
        for (int i = 0; i < features; ++i) {
            if (!required[i]) continue;
            compute_poly_orbit_n8(
                matrices + static_cast<size_t>(point) * 64, perms, composition, outer_sign,
                outer_count, coset, coset_sign, coset_count, transpose_sign, degrees[i],
                edges + static_cast<size_t>(i) * 8, sums.data(), work.data(),
                orbit.data() + static_cast<size_t>(i) * G8);
        }
        for (int c = 0; c < pairs; ++c) {
            if (point >= counts[c]) continue;
            const double* u = orbit.data() + static_cast<size_t>(left[c]) * G8;
            const double* v = orbit.data() + static_cast<size_t>(right[c]) * G8;
            double dot = 0;
            for (int g = 0; g < G8; ++g) dot += u[g] * v[g];
            output[offsets[c] + point] = dot;
        }
    }
}



// Exact raw Gram data on bounded integer tangent samples. The orbit features
// are integers with all intermediate magnitudes < 2^53 for |E_ij| <= 512.
// Each digit dot product is exact in binary64: 40320 * 2^36 < 2^52.
extern "C" void eval_gram_exact_subset(
    int begin, int end, const double* matrices, const uint8_t* perms,
    const uint16_t* composition, const int8_t* outer_sign, int outer_count,
    const uint16_t* coset, const int8_t* coset_sign, int coset_count,
    int transpose_sign, int features, const int32_t* degrees, const int32_t* edges,
    int pairs, const int32_t* left, const int32_t* right, const int32_t* counts,
    const int32_t* offsets, uint64_t* low, int64_t* high) {
    constexpr int64_t base = int64_t{1} << 18;
    using i128 = __int128;
    using u128 = unsigned __int128;
    std::vector<double> sums(coset_count), work(G8), single(G8);
    std::vector<double> digits(static_cast<size_t>(3) * features * G8);
    std::vector<int> lengths(features);
    std::vector<uint8_t> required(features);
    std::vector<int64_t> constant(features);
    for (int point = begin; point < end; ++point) {
        std::fill(required.begin(), required.end(), 0);
        for (int c = 0; c < pairs; ++c) {
            if (point < counts[c]) required[left[c]] = required[right[c]] = 1;
        }
        for (int i = 0; i < features; ++i) {
            if (!required[i]) continue;
            compute_poly_orbit_n8(
                matrices + static_cast<size_t>(point) * 64, perms, composition, outer_sign,
                outer_count, coset, coset_sign, coset_count, transpose_sign, degrees[i],
                edges + static_cast<size_t>(i) * 8, sums.data(), work.data(), single.data());
            if (coset_count == 1 && outer_count == 1) {
                constant[i] = static_cast<int64_t>(single[0]);
                continue;
            }
            double* lo = digits.data() + static_cast<size_t>(3) * i * G8;
            double* mi = lo + G8;
            double* hi = mi + G8;
            int64_t any_mid = 0, any_hi = 0;
            for (int g = 0; g < G8; ++g) {
                const int64_t x = static_cast<int64_t>(single[g]);
                const int64_t m = x / base;
                const int64_t h = m / base;
                lo[g] = static_cast<double>(x - m * base);
                mi[g] = static_cast<double>(m - h * base);
                hi[g] = static_cast<double>(h);
                any_mid |= m;
                any_hi |= h;
            }
            lengths[i] = any_hi != 0 ? 3 : (any_mid != 0 ? 2 : 1);
        }
        for (int c = 0; c < pairs; ++c) {
            if (point >= counts[c]) continue;
            const int i = left[c], j = right[c];
            i128 value = 0;
            if (coset_count == 1 && outer_count == 1) {
                value = static_cast<i128>(constant[i]) * constant[j] * G8;
            } else {
                for (int a = 0; a < lengths[i]; ++a) {
                    const double* u = digits.data() + (static_cast<size_t>(3)*i + a)*G8;
                    for (int b = 0; b < lengths[j]; ++b) {
                        const double* v = digits.data() + (static_cast<size_t>(3)*j + b)*G8;
                        double dot = 0;
                        for (int g = 0; g < G8; ++g) dot += u[g] * v[g];
                        value += static_cast<i128>(static_cast<int64_t>(dot)) *
                                 (static_cast<i128>(1) << (18*(a+b)));
                    }
                }
            }
            const u128 bits = static_cast<u128>(value);
            low[offsets[c] + point] = static_cast<uint64_t>(bits);
            const uint64_t upper = static_cast<uint64_t>(bits >> 64);
            std::memcpy(high + offsets[c] + point, &upper, sizeof(upper));
        }
    }
}



#include "../round6/code/exact_i256_matvec.cpp"

static __int128 read_i128(uint64_t lo, int64_t hi) {
    unsigned __int128 bits = static_cast<uint64_t>(hi);
    bits = (bits << 64) | lo;
    __int128 result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
}

// Accumulate packed column-major raw orbit evaluations in homogeneous rows.
extern "C" void accumulate_residual_block(
    int pairs, const int32_t* offsets, const int32_t* degree,
    const int32_t* limits, const int32_t* row_start,
    const uint64_t* low, const int64_t* high,
    const uint64_t* x0low, const int64_t* x0high,
    const uint64_t* x1low, const int64_t* x1high,
    i256* target0, i256* target1) {
    for (int c = 0; c < pairs; ++c) {
        const int d = degree[c];
        const __int128 direct = read_i128(x0low[c], x0high[c]);
        const __int128 shifted = read_i128(x1low[c], x1high[c]);
        if (direct != 0) {
            for (int a = 0; a < limits[d]; ++a) {
                const int idx = offsets[c] + a;
                i256_add_mul_i128(target0[row_start[d] + a], read_i128(low[idx], high[idx]), direct);
            }
        }
        if (shifted != 0) {
            for (int a = 0; a < limits[d + 2]; ++a) {
                const int idx = offsets[c] + a;
                i256_add_mul_i128(target1[row_start[d + 2] + a], read_i128(low[idx], high[idx]), shifted);
            }
        }
    }
}



// Compute signed coset sums, with the edge list padded to four pairs.
static void get_coset_sums(const double* E, const uint8_t* perms,
                          const uint16_t* coset, const int8_t* signs, int nc,
                          int ts, int d, const int32_t* ed, double* dst) {
    std::fill(dst, dst + nc, 0.0);
    for (int g = 0; g < G8; ++g) {
        const uint8_t* p = perms + static_cast<size_t>(g) * 8;
        double a = 1, b = 1;
        for (int k = 0; k < d; ++k) {
            const int i = p[ed[2*k]], j = p[ed[2*k + 1]];
            a *= E[i*8 + j];
            b *= E[j*8 + i];
        }
        dst[coset[g]] += (a + ts*b) * signs[g];
    }
}

extern "C" void eval_gram_contracted(
    int begin, int end, const double* matrices, const uint8_t* perms,
    const uint16_t* coset, const int8_t* coset_sign, int nc,
    int transpose_sign, int features, const int32_t* degrees, const int32_t* edges,
    int pairs, const int32_t* left, const int32_t* right, const int32_t* counts,
    const int32_t* offsets, const int32_t* indptr, const int32_t* indices,
    const int64_t* data, double* output, uint64_t* low, int64_t* high) {
    using i128 = __int128;
    using u128 = unsigned __int128;
    const bool exact = output == nullptr;
    std::vector<double> sums(nc);
    std::vector<double> csf(exact ? 0 : static_cast<size_t>(features)*nc), kcf(csf.size());
    std::vector<int64_t> csi(exact ? static_cast<size_t>(features)*nc : 0);
    std::vector<i128> kci(csi.size());
    std::vector<uint8_t> use(features), mul(features);
    for (int point = begin; point < end; ++point) {
        std::fill(use.begin(), use.end(), 0);
        std::fill(mul.begin(), mul.end(), 0);
        for (int c = 0; c < pairs; ++c) {
            if (point >= counts[c]) continue;
            use[left[c]] = use[right[c]] = 1;
            mul[right[c]] = 1;
        }
        for (int i = 0; i < features; ++i) {
            if (!use[i]) continue;
            const size_t start = static_cast<size_t>(i)*nc;
            get_coset_sums(matrices + static_cast<size_t>(point)*64, perms, coset, coset_sign,
                           nc, transpose_sign, degrees[i], edges + static_cast<size_t>(i)*8, sums.data());
            if (exact) {
                for (int r = 0; r < nc; ++r) csi[start + r] = static_cast<int64_t>(sums[r]);
                if (mul[i]) {
                    for (int r = 0; r < nc; ++r) {
                        i128 value = 0;
                        for (int k = indptr[r]; k < indptr[r+1]; ++k)
                            value += static_cast<i128>(data[k]) * csi[start + indices[k]];
                        kci[start+r] = value;
                    }
                }
            } else {
                std::copy(sums.begin(), sums.end(), csf.begin()+start);
                if (mul[i]) {
                    for (int r = 0; r < nc; ++r) {
                        double value = 0;
                        for (int k = indptr[r]; k < indptr[r+1]; ++k)
                            value += static_cast<double>(data[k]) * csf[start + indices[k]];
                        kcf[start+r] = value;
                    }
                }
            }
        }
        for (int c = 0; c < pairs; ++c) {
            if (point >= counts[c]) continue;
            const size_t i = static_cast<size_t>(left[c])*nc;
            const size_t j = static_cast<size_t>(right[c])*nc;
            const int dest = offsets[c] + point;
            if (exact) {
                i128 value = 0;
                for (int r = 0; r < nc; ++r) value += static_cast<i128>(csi[i+r]) * kci[j+r];
                const u128 bits = static_cast<u128>(value);
                low[dest] = static_cast<uint64_t>(bits);
                const uint64_t upper = static_cast<uint64_t>(bits >> 64);
                std::memcpy(high + dest, &upper, sizeof(upper));
            } else {
                double value = 0;
                for (int r = 0; r < nc; ++r) value += csf[i+r] * kcf[j+r];
                output[dest] = value;
            }
        }
    }
}
