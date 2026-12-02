#ifndef FPM_SUBLATTICES_SUMMED_H
#define FPM_SUBLATTICES_SUMMED_H

#include "fast_principle_minors.h"

constexpr int FPM_MAXN = 12;
constexpr int FPM_MAXDIM = 2 * FPM_MAXN;
constexpr int pow2_table[FPM_MAXN + 1] = {
    1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096
};
constexpr int pow3_table[FPM_MAXN + 1] = {
    1, 3, 9, 27, 81, 243, 729, 2187, 6561, 19683, 59049, 177147, 531441
};
// Retain the legacy workspace bound; the new tree uses less than this.
constexpr size_t calculate_fpm_workspace_size() {
    size_t size = 0;
    for (int d = 1; d < FPM_MAXDIM; d += 2) size += size_t(d) * d;
    return size;
}
constexpr size_t FPM_WORKSPACE_SIZE = calculate_fpm_workspace_size();
constexpr size_t FPM_OUT_RAW_SIZE = pow3_table[FPM_MAXN];

namespace fpm_detail {
inline void validate_ternary_order(int n) {
    if (n < 0 || n > FPM_MAXN)
        throw std::invalid_argument("sublattice FPM: order outside [0,12]");
}

template<class T> struct PairMatrixView {
    const T* data;
    int dim, stride;
    const T& at(int i, int j) const { return data[i * stride + j]; }
};

// Three branches per interaction: omit it, retain sublattice 0, or retain 1.
// Matrix has already received the uniform diagonal shift. The unselected
// partner is discarded, not eliminated. No branch selects both partners.
template<class T>
bool ternary_tree(PairMatrixView<T> m, T prefix_det, int pattern, T threshold,
                  T* workspace, T* out) {
    if (m.dim == 0) { out[pattern] = prefix_det; return finite(prefix_det); }
    const int d = m.dim - 2;
    if (d == 0) {
        out[pattern * 3] = prefix_det;
        out[pattern * 3 + 1] = prefix_det * m.at(0, 0);
        out[pattern * 3 + 2] = prefix_det * m.at(1, 1);
        return finite(out[pattern * 3 + 1]) && finite(out[pattern * 3 + 2]);
    }
    if (!ternary_tree(PairMatrixView<T>{m.data + 2 * m.stride + 2, d, m.stride},
                      prefix_det, pattern * 3, threshold, workspace, out)) return false;
    for (int choice = 0; choice < 2; ++choice) {
        const T pivot = m.at(choice, choice);
        if (!finite(pivot) || pivot == T(0) || abs_helper(pivot) <= threshold) return false;
        for (int i = 0; i < d; ++i) {
            const T factor = m.at(i + 2, choice) / pivot;
            for (int j = 0; j < d; ++j) {
                T value = subtract_product(factor, m.at(choice, j + 2), m.at(i + 2, j + 2));
                if (!finite(value)) return false;
                workspace[i * d + j] = value;
            }
        }
        if (!ternary_tree(PairMatrixView<T>{workspace, d, d}, prefix_det * pivot,
                          pattern * 3 + choice + 1, threshold,
                          workspace + d * d, out)) return false;
    }
    return true;
}

// Retain only the 3^n admissible selections, even on the slower LU fallback.
template<class T>
void ternary_direct(const std::vector<T>& a, int n, T* out) {
    ++ternary_fallbacks;
    for (int pattern = 0; pattern < pow3_table[n]; ++pattern) {
        size_t mask = 0;
        for (int i = 0; i < n; ++i) {
            int choice = (pattern / pow3_table[n - 1 - i]) % 3;
            if (choice) mask |= size_t(1) << (2 * i + choice - 1);
        }
        out[pattern] = determinant_principal_minor_from_buffer(a.data(), 2 * n, mask);
    }
}
} // namespace fpm_detail

// Raw layout is unchanged: the first interaction is the MOST significant
// ternary digit; digits 0/1/2 mean absent/sublattice 0/sublattice 1.
// Uniform shift + multilinearity removal extends the Renyi binary kernel.
// The tree is O(3^n); removal is O(n 3^n); LU fallback is O(n^3 3^n).
template<class T>
void compute_3n_minors(const std::vector<T>& a, int n, T* workspace, T* out,
                       T tol = T(1e-8)) {
    fpm_detail::validate_ternary_order(n);
    const int dim = 2 * n;
    if (a.size() != size_t(dim) * dim || !out || (n > 1 && !workspace))
        throw std::invalid_argument("sublattice FPM: invalid matrix or buffers");
    if (!fpm_detail::finite(tol) || tol < T(0))
        throw std::invalid_argument("sublattice FPM: invalid tolerance");
    T scale(0);
    for (const auto& x : a) {
        if (!fpm_detail::finite(x)) throw std::domain_error("sublattice FPM: non-finite entry");
        scale = std::max(scale, abs_helper(x));
    }
    std::fill_n(out, pow3_table[n], T(0));
    out[0] = T(1);
    if (n == 0 || scale == T(0)) return;
    const T shift = scale / T(dim * dim);
    std::vector<T> shifted(a);
    for (int i = 0; i < dim; ++i) shifted[i * dim + i] += shift;
    if (!fpm_detail::ternary_tree(fpm_detail::PairMatrixView<T>{shifted.data(), dim, dim},
                                 T(1), 0, tol * scale, workspace, out)) {
        fpm_detail::ternary_direct(a, n, out);
        return;
    }
    // For each interaction, det(A_choice + p I) - p det(A_omitted)
    // removes that chosen diagonal shift. This is an exact identity in exact arithmetic.
    for (int i = 0; i < n; ++i) {
        const int step = pow3_table[i];
        for (int block = 0; block < pow3_table[n]; block += 3 * step) {
            for (int offset = 0; offset < step; ++offset) {
                const int absent = block + offset;
                out[absent + step] = subtract_product(shift, out[absent], out[absent + step]);
                out[absent + 2 * step] = subtract_product(shift, out[absent], out[absent + 2 * step]);
            }
        }
    }
    for (int i = 0; i < pow3_table[n]; ++i) {
        if (!fpm_detail::finite(out[i])) { fpm_detail::ternary_direct(a, n, out); return; }
    }
}

template<class T>
void postprocess_mat2pm(const T* up, const T* down, int n, T* result) {
    fpm_detail::validate_ternary_order(n);
    if (n == 0) return; // No nonempty subsets.
    if (!up || !down || !result) throw std::invalid_argument("sublattice FPM: null readout");
    std::fill_n(result, pow2_table[n] - 1, T(0));
    for (int pattern = 1; pattern < pow3_table[n]; ++pattern) {
        unsigned mask = 0;
        for (int i = 0; i < n; ++i) {
            if ((pattern / pow3_table[n - 1 - i]) % 3) mask |= 1u << i;
        }
        // Both spins must use the SAME sublattice assignment before summing.
        result[mask - 1] += up[pattern] * down[pattern];
    }
}

template<class T>
void compute_postprocessed_minors(const std::vector<T>& up, const std::vector<T>& down,
                                 int n, T* workspace, T* raw_up, T* raw_down, T* result,
                                 T tol = T(1e-8)) {
    compute_3n_minors(up, n, workspace, raw_up, tol);
    compute_3n_minors(down, n, workspace, raw_down, tol);
    postprocess_mat2pm(raw_up, raw_down, n, result);
}

// Historical name only: this convenience wrapper uses FPM, not a brute-force oracle.
template<class T>
void brute_force_postprocessed(const std::vector<T>& up, const std::vector<T>& down,
                              int n, std::vector<T>& result) {
    fpm_detail::validate_ternary_order(n);
    std::vector<T> workspace(FPM_WORKSPACE_SIZE);
    std::vector<T> raw(2 * pow3_table[n]);
    result.resize(pow2_table[n] - 1);
    compute_postprocessed_minors(up, down, n, workspace.data(), raw.data(),
                                raw.data() + pow3_table[n], result.data());
}
#endif
