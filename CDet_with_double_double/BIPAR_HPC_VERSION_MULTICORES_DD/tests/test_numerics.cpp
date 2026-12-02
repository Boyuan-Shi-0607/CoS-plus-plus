#include "fast_principle_minors.h"
#include "fpm_sublattices_summed.h"
#ifdef TEST_INTEGRANDS
#include "integrand_sublattice_randomly_sampled.h"
#include "integrand_sublattice_summed.h"
#endif
#include <numeric>
#include <random>
#include <sstream>
#include <string>

size_t checks = 0;
void require(bool yes, const char* message) {
    ++checks;
    if (!yes) throw std::runtime_error(message);
}
template<class T> MP_Real mp(const T& x) {
    if constexpr (IS_DOUBLEDOUBLE<T>) return x.to_mp_real();
    else return MP_Real(x);
}
// Independent oracle: Leibniz permutation sum, no Schur complements or LU.
template<class T>
MP_Real oracle(const std::vector<T>& a, int dim, const std::vector<int>& indices) {
    int k = int(indices.size());
    std::vector<int> perm(k);
    std::iota(perm.begin(), perm.end(), 0);
    MP_Real value = 0;
    do {
        MP_Real term = 1;
        int parity = 0;
        for (int i = 0; i < k; ++i) {
            term *= mp(a[indices[i] * dim + indices[perm[i]]]);
            for (int j = i + 1; j < k; ++j) parity ^= (perm[i] > perm[j]);
        }
        value += parity ? -term : term;
    } while (std::next_permutation(perm.begin(), perm.end()));
    return value;
}
template<class T> MP_Real matrix_scale(const std::vector<T>& a) {
    MP_Real scale = 0;
    for (auto& x : a) scale = std::max(scale, MP_Real(abs(mp(x))));
    return scale;
}
template<class T>
void close(const T& actual, const MP_Real& expected, MP_Real scale, const char* label) {
    scale = std::max(MP_Real(abs(expected)), scale);
    MP_Real tol = IS_DOUBLEDOUBLE<T> ? MP_Real("2e-27") : MP_Real("2e-11");
    if (abs(mp(actual) - expected) > tol * scale) {
        std::ostringstream out;
        out << label << ": got " << std::setprecision(36) << mp(actual)
            << ", expected " << expected << ", scale " << scale;
        throw std::runtime_error(out.str());
    }
    ++checks;
}
template<class F> void must_throw(F f) {
    bool caught = false;
    try { f(); } catch (const std::exception&) { caught = true; }
    require(caught, "invalid input was accepted");
}
template<class T>
void check_binary(const std::vector<T>& a, int n, T tol = T(1e-12), T threshold = T(-1)) {
    auto result = mat2pm(a, n, tol, threshold);
    MP_Real scale = matrix_scale(a);
    for (size_t mask = 1; mask < (size_t(1) << n); ++mask) {
        std::vector<int> idx;
        for (int i = 0; i < n; ++i) if (mask & (size_t(1) << i)) idx.push_back(i);
        close(result[mask - 1], oracle(a, n, idx), pow(scale, int(idx.size())), "binary minor");
    }
    require(getpm(result, {}) == T(1), "empty determinant must be one");
    must_throw([&] { getpm(result, {0}); });
}
template<class T>
void check_ternary(const std::vector<T>& up, const std::vector<T>& down, int n, T tol=T(1e-12)) {
    std::vector<T> workspace(FPM_WORKSPACE_SIZE), ru(pow3_table[n]), rd(pow3_table[n]);
    std::vector<T> result(pow2_table[n] - 1);
    compute_postprocessed_minors(up, down, n, workspace.data(), ru.data(), rd.data(), result.data(), tol);
    std::vector<MP_Real> expected(pow2_table[n], MP_Real(0));
    const MP_Real scale_up = matrix_scale(up), scale_down = matrix_scale(down);
    for (int pattern = 0; pattern < pow3_table[n]; ++pattern) {
        std::vector<int> idx;
        int mask = 0;
        for (int i = 0; i < n; ++i) {
            int choice = (pattern / pow3_table[n - 1 - i]) % 3;
            if (choice) { idx.push_back(2 * i + choice - 1); mask |= 1 << i; }
        }
        auto u = oracle(up, 2 * n, idx), d = oracle(down, 2 * n, idx);
        close(ru[pattern], u, pow(scale_up, int(idx.size())), "ternary up");
        close(rd[pattern], d, pow(scale_down, int(idx.size())), "ternary down");
        expected[mask] += u * d;
    }
    for (int mask = 1; mask < pow2_table[n]; ++mask)
        close(result[mask - 1], expected[mask], pow(2 * scale_up * scale_down, popcnt(mask)), "subset readout");
#ifdef TEST_INTEGRANDS
    if (n > 0) {
        // Connected coefficient independently via the set-partition cumulant formula.
        MP_Real connected = 0;
        std::vector<unsigned> blocks;
        auto partitions = [&](auto&& self, int vertex) -> void {
            if (vertex == n) {
                MP_Real term = 1;
                for (auto block : blocks) term *= expected[block];
                for (size_t k = 1; k < blocks.size(); ++k) term *= k;
                connected += blocks.size() % 2 ? term : -term;
                return;
            }
            for (size_t j = 0, count = blocks.size(); j < count; ++j) {
                blocks[j] |= 1u << vertex;
                self(self, vertex + 1);
                blocks[j] ^= 1u << vertex;
            }
            blocks.push_back(1u << vertex); self(self, vertex + 1); blocks.pop_back();
        };
        partitions(partitions, 0);
        close(compute_dp_ztransform_premultiplied(result.data(), n), connected,
              pow(2 * scale_up * scale_down, n) * 100, "connected integrand readout");
    }
#endif
}

template<class T> void test_type() {
    std::mt19937_64 rng(20261202);
    for (int n = 1; n <= 6; ++n) {
        for (int trial = 0; trial < 8; ++trial) {
            std::vector<T> a(n * n);
            for (auto& x : a) x = T(int(rng() % 33) - 16) / T(8);
            check_binary(a, n);
        }
    }
    check_binary(std::vector<T>(16, T(0)), 4);
    check_binary(std::vector<T>(16, T(1)), 4); // singular rank one
    check_binary(std::vector<T>{T(1e-9),T(1),T(2), T(3),T(0),T(4), T(5),T(6),T(-1)}, 3, T(1e-6));
    check_binary(std::vector<T>{T(1e-25),T(2e-25),T(3e-25),T(-1e-25)}, 2);
    // Exact shifted zero pivot; scale is 1 and p=1/9.
    size_t before = fpm_detail::binary_fallbacks;
    check_binary(std::vector<T>{-T(1)/T(9),T(1),T(0), T(1),T(0),T(1), T(0),T(1),T(1)}, 3);
    require(fpm_detail::binary_fallbacks > before, "binary fallback not exercised");
    before = fpm_detail::binary_fallbacks;
    check_binary(std::vector<T>{T(1),T(2),T(3),T(4)}, 2, T(0), T(100));
    require(fpm_detail::binary_fallbacks > before, "legacy fourth argument lost threshold semantics");
    for (int n = 0; n <= 4; ++n) {
        for (int trial = 0; trial < 10; ++trial) {
            std::vector<T> a(4*n*n), b(4*n*n);
            for (auto& x : a) x = T(int(rng()%33)-16)/T(8);
            for (auto& x : b) x = T(int(rng()%33)-16)/T(8);
            check_ternary(a, b, n);
        }
    }
    std::vector<T> a(16, T(0)), b(16, T(0));
    a[0]=T(1); a[5]=T(2); a[10]=T(4); a[15]=T(8);
    b[0]=T(3); b[5]=T(5); b[10]=T(7); b[15]=T(11);
    check_ternary(a,b,2); // non-palindromic vertex labels expose the former reversal
    a[0]=-T(1)/T(16); a[5]=T(1); a[10]=T(0); a[15]=T(1);
    size_t tbefore=fpm_detail::ternary_fallbacks;
    check_ternary(a,a,2);
    require(fpm_detail::ternary_fallbacks > tbefore, "ternary fallback not exercised");
    tbefore=fpm_detail::ternary_fallbacks;
    check_ternary(b,b,2,T(100));
    require(fpm_detail::ternary_fallbacks > tbefore, "summed tolerance not forwarded");
    check_ternary(std::vector<T>(36,T(1)),std::vector<T>(36,T(1)),3);
    for (auto& x : b) x *= T(1e-20);
    check_ternary(b,b,2);
    must_throw([&] { mat2pm(std::vector<T>{T(1)},2,T(1e-8)); });
    must_throw([&] { mat2pm(std::vector<T>{T(1)},1,T(-1)); });
    must_throw([&] { mat2pm(std::vector<T>{T(std::numeric_limits<double>::infinity())},1,T(0)); });
    std::vector<T> output;
    must_throw([&] { brute_force_postprocessed(a,b,13,output); });
}

template<class T> void test_max_ternary_order() {
    constexpr int n = FPM_MAXN, d = 2*n;
    std::vector<T> a(d*d,T(0)), work(FPM_WORKSPACE_SIZE), raw(pow3_table[n]);
    for(int i=0;i<d;++i) a[i*d+i]=T(1);
    compute_3n_minors(a,n,work.data(),raw.data());
    T epsilon = IS_DOUBLEDOUBLE<T> ? T(2e-27) : T(2e-11);
    bool correct=true;
    for(auto x:raw) correct = correct && abs_helper(x-T(1)) < epsilon;
    require(correct,"maximum-order raw table");
    std::vector<T> result(pow2_table[n]-1);
    postprocess_mat2pm(raw.data(),raw.data(),n,result.data());
    correct=true;
    for(int mask=1;mask<pow2_table[n];++mask) {
        T expected(pow2_table[popcnt(mask)]);
        correct = correct && abs_helper(result[mask-1]-expected) < epsilon*expected;
    }
    require(correct,"maximum-order subset readout");
}

void test_dd() {
    const DoubleDouble a(1.0, std::ldexp(1.0,-54)), b(-1.0,std::ldexp(1.0,-108));
    require(mp(a+b) == mp(a)+mp(b), "low-word addition rounding not compensated");
    require(mp(a-(-b)) == mp(a)+mp(b), "low-word subtraction rounding not compensated");
    require(mp(DoubleDouble(9007199254740993ULL)) == MP_Real("9007199254740993"), "integer precision lost");
    require(mp(DoubleDouble(std::numeric_limits<unsigned long long>::max())) == MP_Real("18446744073709551615"), "uint64 conversion");
    require(mp(DoubleDouble(std::numeric_limits<long long>::min())) == MP_Real("-9223372036854775808"), "int64 minimum conversion");
    require(DoubleDouble(0,1).hi == 1 && DoubleDouble(0,1).lo == 0, "pair constructor not normalized");
    require(DD_FLOOR_TO_INT(DoubleDouble(1,-1e-30)) == 0, "floor loses low word");
    auto nan = DoubleDouble(std::numeric_limits<double>::quiet_NaN());
    require(!(nan <= a) && !(nan >= a), "NaN comparisons");
    for (int i = 1; i < 40; ++i) {
        DoubleDouble x(MP_Real(i)/MP_Real(7)), y(MP_Real(2*i+1)/MP_Real(13));
        close(x*y,mp(x)*mp(y),MP_Real(1),"DD multiply");
        close(x/y,mp(x)/mp(y),MP_Real(1),"DD divide");
    }
    std::ostringstream stream;
    stream << std::scientific << std::setprecision(32);
    auto flags = stream.flags(); auto precision = stream.precision();
    stream << a;
    require(stream.flags()==flags && stream.precision()==precision, "DD output changes formatting");
    require(abs(MP_Real(stream.str())-mp(a)) < MP_Real("1e-32"), "DD output drops low word");
}
#ifdef TEST_INTEGRANDS
void test_integrand_paths() {
    using D = DoubleDouble;
    D *w, *up, *down, *result;
    FPMWorkspaceManager::get_dd_buffers(w,up,down,result,2);
    require(FPMWorkspaceManager::buffers.dd_out_raw_up.size() == 9, "workspace overallocated");
    require(FPMWorkspaceManager::buffers.d_out_raw_up.empty(), "unused precision allocated");
    DD1DVector gu{D(.2),D(.1),D(.15),D(.35)}, gd{D(.3),D(.12),D(.18),D(.4)};
    for(int n=1; n<=4; ++n) for(int shifted=0; shifted<3; ++shifted) {
        DD1DVector args(4*n,D(.25));
        for(int i=0;i<n;++i) args[3*i]=D(i+1)/D(n+1);
        D au(shifted ? .2 : 0.), ad(shifted ? .3 : 0.);
        D du(shifted == 2 ? .05 : 0.), dd(shifted == 2 ? -.04 : 0.);
        D average(0);
        for(int mask=0;mask<(1<<n);++mask) {
            for(int i=0;i<n;++i) args[3*n+i]=D(mask&(1<<i) ? .75 : .25);
            average += integrand_temp_dd(D(2),D(2),args.data(),gu,gd,n,1,1,D(1e-8),0,au,ad,du,dd,D(1e-12));
        }
        average /= D(1<<n);
        D summed=integrand_sublattice_summed_dd(D(2),D(2),args.data(),gu,gd,n,1,1,D(1e-8),0,au,ad,du,dd,D(1e-12));
        close(summed,mp(average),MP_Real(1),"summed vs enumerated physical integrand");

    }
}
#endif
int main() {
    try {
        test_dd(); test_type<double>(); test_type<DoubleDouble>();
        test_max_ternary_order<double>(); test_max_ternary_order<DoubleDouble>();
#ifdef TEST_INTEGRANDS
        test_integrand_paths();
#endif
        std::cout << "PASS: " << checks << " checks; binary fallbacks=" << fpm_detail::binary_fallbacks
                  << ", ternary fallbacks=" << fpm_detail::ternary_fallbacks << '\n';
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n'; return 1;
    }
}
