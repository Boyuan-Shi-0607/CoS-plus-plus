# FPM and double-double upgrade (2026-12-02)

This change concerns the numerical core in `CDet_with_double_double/BIPAR_HPC_VERSION_MULTICORES_DD`. The reference is `Boyuan-Shi-0607/cdet-renyi-entanglement-hpc`, commit `8f471b329af8c93b4145212cd47237caf06e5626`, particularly `include/cdet/fast_principle_minors.h` and `include/cdet/utility/types.h`. The starting CoS++ commit is `a4e8d667ee9c211f3e5b22d6dd14cbeaa6dd0ceb`.

## Numerical changes

- Binary FPM now computes minors of `A + p I`, with `p = max(abs(A_ij))/n^2`, then removes the common diagonal shift by multilinearity. A zero or dangerously small shifted pivot causes a partial-pivoted LU evaluation of the original minors. No Schur contribution is replaced by zero. Non-finite input is rejected; overflow detected in the LU determinant is reported.
- The constrained three-branch sublattice kernel uses the same construction on a `2n x 2n` matrix. Each interaction is omitted or supplies one of its two rows/columns. Only the `3^n` admissible selections are evaluated, including on the LU fallback.
- The raw ternary convention is preserved: interaction zero is the most significant ternary digit. The readout now maps that interaction to bit zero of the subset mask. Previously the labels were reversed. Spin-up and spin-down determinants are multiplied for the same sublattice assignment before the sum is taken.
- The sublattice-summed integrand now passes its `tol` parameter to FPM; it previously silently used the kernel default. Workspace is allocated lazily for the precision and maximum order used by each thread.
- The summed integrand now subtracts the first-order scalar shift term, matching the existing randomly sampled path. For sublattice `s=+1,-1`, the scalar is `(alpha_down+s*delta_down)*(alpha_up+s*delta_up)/U^2`. Before this fix, the test's shifted first-order result was `-0.1415`, while explicit averaging of the two sampled sublattices gave `-0.0835`. Both routes now agree. Higher-order connected coefficients already remove this scalar through connected subtraction.
- Double-double addition compensates both high- and low-word sums; division has one further residual correction. Two-word construction is normalized, 64-bit integer conversion retains low bits, NaN comparisons are unordered, and stream output retains the low word while respecting the caller's precision/format flags. The existing binary multiprecision aliases and transcendental-function route are preserved.
- Build flags explicitly disable fast-math reassociation and implicit floating-point contraction. The explicit `std::fma` used by the arithmetic remains fused.

## Identity and API conventions

For a subset S, the shifted determinant satisfies

    det((A+pI)[S,S]) = sum_{T subset S} p^(|S|-|T|) det(A[T,T]).

For each index, subtracting `p * minor_without_index` from `minor_with_index` in the subset table inverts one factor of this transform. For a ternary digit, perform this subtraction for either selected sublattice against the omitted digit. This removes the auxiliary numerical shift; it is separate from the physical alpha/delta shifts already contained in A.

`mat2pm` still returns nonempty minors in `result[mask-1]`. Its fourth argument remains an **absolute pivot threshold**, as in CoS++; the similarly named argument in the reference repo instead denotes a shift. These meanings were deliberately not mixed. Invalid inputs now throw exceptions rather than returning an empty vector or zero. `getpm` uses one-based indices and returns one for the empty determinant.

`compute_3n_minors` supports orders 0 through 12; order zero contains only the empty determinant. Its pointer API requires workspace of at least `FPM_WORKSPACE_SIZE` elements and output of `3^n` elements. `compute_postprocessed_minors` accepts an optional final tolerance argument. Existing seven-argument calls remain valid. The legacy `brute_force_postprocessed` name is retained, but it remains a convenience wrapper around FPM, not an independent reference calculation.

## Cost and limits

The Schur traversal costs O(2^n) for the binary table and O(3^n) for the constrained ternary table. **This implementation's full-table de-shifting adds O(n 2^n) or O(n 3^n)**. The rare direct-LU fallback has O(n^3 2^n) or O(n^3 3^n) worst-case arithmetic cost. This is a correctness-oriented port of the reference method, not a claim of universally optimal speed.

Uniform de-shifting can itself suffer floating-point cancellation. Double-double improves significand precision but retains approximately the exponent range of double; it does not guarantee relative accuracy for arbitrarily ill-conditioned, overflowing or underflowing matrices. The fallback is pivoted floating-point LU, not exact rational arithmetic. No claim about a complete Monte Carlo runtime or sign-problem improvement is made.

## Verification

From this directory, with a C++20 compiler and Boost headers:

    tests/run_numerics.sh
    SANITIZE=1 tests/run_numerics.sh

Set `CXX` and/or `BOOST_INCLUDE_DIR` if necessary. Temporary executables are created outside the repository and removed on exit. Tests use an independent 100-decimal-digit Leibniz permutation sum for small principal minors, an independent set-partition cumulant formula for connected readout, and exhaustive sublattice averaging for the production double-double integrand. Both double and double-double kernels are covered, including singular matrices, small pivots, tiny overall scales, forced fallbacks, subset labels, zero/uniform/non-uniform shifts, and the full order-12 ternary workspace/readout.

All 8,098 checks passed in both the standard and AddressSanitizer/UndefinedBehaviorSanitizer runs on Apple clang 15 / ARM64. This does not replace an HPC production run: the existing main program unconditionally includes x86 `cpuid.h`, so its native build on this ARM Mac fails before linking. That platform code and the cluster build paths were not changed.

One pre-existing limitation remains outside the migrated core: the unused templated `integrand_sublattice_summed<double>` refers to ordinary-double Green-function helpers that are absent in this checkout. The production main program calls `integrand_sublattice_summed_dd`; that path is tested end to end here. Both scalar types are tested at the FPM and connected-readout level. The SU(N) DAG implementations, sampling algorithms, simulation inputs, and reference repo were not modified.
