// Prime-step tables for README.md in this directory (C++17, AVX2, OpenMP).
// Written by AI (Antigravity) in the joint session of 2 January 2027 and reviewed by AI (Claude).
// The sequence L_n, the multiplier lambda_p and the question of good primes are from the research
// of Yuta Shibahara (corcondor).  Each output line is the same as in ../eighth/exact.cpp:
//   p, gamma, deg lambda_p, leading coefficient, the elements of U_p, "|", the elements of W_p.
// The claim "100% exact" in the original header below is the author's.  What was actually checked
// is listed in README.md, section 1.  Keep assertions enabled; "--out" appends to an existing file.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
// C++17 + AVX2 (8-way j-batching) + L1-blocked CDQ + 2-prime exact NTT + single reused buf + Barrett + OpenMP.
// 100% exact for all primes 5 <= p <= 100000.
// Usage:
//   exact_cdq_v3 lo hi [--out file] [--good-only] [--twins-only]
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <string>
#include <sstream>
#include <atomic>
#include <immintrin.h>
#include <omp.h>

using u32 = uint32_t;
using u64 = uint64_t;
using u128 = unsigned __int128;
using Z = long long;
using std::vector;

static constexpr u32 M1 = 998244353u;   // 119 * 2^23 + 1, root 3
static constexpr u32 M2 = 1004535809u;  // 479 * 2^21 + 1, root 3
static constexpr u32 INV_M1_MOD_M2 = 669690699u; // M1^(-1) mod M2
static constexpr u64 BARRETT_M2 = (u64)((((u128)1 << 64) + M2 - 1) / M2);

static inline u32 mod_m2_fast(u64 x) {
    u64 q = (u64)(((u128)x * BARRETT_M2) >> 64);
    u64 r = x - q * M2;
    if ((Z)r < 0) r += M2;
    if (r >= M2) r -= M2;
    return (u32)r;
}

struct FastMod {
    u32 p;
    u64 im;
    u32 m1_mod_p;
    void init(u32 prime) {
        p = prime;
        im = (u64)((((u128)1 << 64) + p - 1) / p);
        m1_mod_p = M1 % p;
    }
    inline u32 reduce(u64 x) const {
        u64 q = (u64)(((u128)x * im) >> 64);
        u64 r = x - q * p;
        if ((Z)r < 0) r += p;
        return (u32)r;
    }
};

static inline int modp(Z x, int p) { Z r = x % p; return int(r < 0 ? r + p : r); }

static u32 pow_mod(u32 a, u32 e, u32 m) {
    u64 r = 1, b = a;
    while (e) {
        if (e & 1) r = r * b % m;
        b = b * b % m;
        e >>= 1;
    }
    return (u32)r;
}

struct alignas(32) V8 { __m256i v; };

template<u32 MOD>
struct NTT8 {
    int max_log;
    vector<vector<u32>> fwd_w, fwd_ws;
    vector<vector<u32>> inv_w, inv_ws;
    vector<u32> inv_n, inv_ns;

    static inline u32 shoup(u32 w) { return (u32)(((u64)w << 32) / MOD); }

    void init(int max_n) {
        max_log = 0;
        while ((1 << max_log) < max_n) max_log++;
        fwd_w.resize(max_log + 1); fwd_ws.resize(max_log + 1);
        inv_w.resize(max_log + 1); inv_ws.resize(max_log + 1);
        inv_n.resize(max_log + 1); inv_ns.resize(max_log + 1);
        for (int k = 1; k <= max_log; k++) {
            int len = 1 << k, half = len >> 1;
            u32 g = pow_mod(3, (MOD - 1) / len, MOD);
            u32 gi = pow_mod(g, MOD - 2, MOD);
            fwd_w[k].resize(half); fwd_ws[k].resize(half);
            inv_w[k].resize(half); inv_ws[k].resize(half);
            u64 cur = 1, curi = 1;
            for (int j = 0; j < half; j++) {
                fwd_w[k][j] = (u32)cur; fwd_ws[k][j] = shoup((u32)cur);
                inv_w[k][j] = (u32)curi; inv_ws[k][j] = shoup((u32)curi);
                cur = cur * g % MOD; curi = curi * gi % MOD;
            }
            inv_n[k] = pow_mod(len, MOD - 2, MOD);
            inv_ns[k] = shoup(inv_n[k]);
        }
    }

    void ntt_scalar_dif(vector<u32>& a) const {
        int n = (int)a.size();
        for (int k = __builtin_ctz(n); k >= 1; k--) {
            int len = 1 << k, half = len >> 1;
            const u32* w = fwd_w[k].data();
            for (int i = 0; i < n; i += len) {
                for (int j = 0; j < half; j++) {
                    u32 u = a[i + j], v = a[i + j + half];
                    u32 sum = u + v; if (sum >= MOD) sum -= MOD;
                    u32 diff = u + MOD - v; if (diff >= MOD) diff -= MOD;
                    a[i + j] = sum;
                    a[i + j + half] = (u32)((u64)diff * w[j] % MOD);
                }
            }
        }
    }

    static inline __m256i mul_shoup(__m256i a, __m256i vw, __m256i vws, __m256i vM) {
        __m256i q_even = _mm256_srli_epi64(_mm256_mul_epu32(a, vws), 32);
        __m256i a_odd  = _mm256_srli_epi64(a, 32);
        __m256i q_odd  = _mm256_mul_epu32(a_odd, vws);
        __m256i q = _mm256_blend_epi32(q_even, q_odd, 0xAA);
        __m256i r = _mm256_sub_epi32(_mm256_mullo_epi32(a, vw), _mm256_mullo_epi32(q, vM));
        return _mm256_min_epu32(r, _mm256_sub_epi32(r, vM));
    }

    // L1-blocked DIF starting from stage start_k down to 1 (on n elements)
    void ntt8_dif_from(__m256i* __restrict__ a, int n, int start_k) const {
        const __m256i vM = _mm256_set1_epi32((int)MOD);
        static constexpr int L1_LOG = 8; // 256 * 32B = 8 KB (fits in L1!)
        for (int k = start_k; k > L1_LOG; k--) {
            int len = 1 << k, half = len >> 1;
            const u32* w = fwd_w[k].data();
            const u32* ws = fwd_ws[k].data();
            for (int i = 0; i < n; i += len) {
                __m256i* p0 = a + i;
                __m256i* p1 = a + i + half;
                for (int j = 0; j < half; j++) {
                    __m256i u = p0[j], v = p1[j];
                    __m256i s = _mm256_add_epi32(u, v);
                    s = _mm256_min_epu32(s, _mm256_sub_epi32(s, vM));
                    __m256i d = _mm256_add_epi32(_mm256_sub_epi32(u, v), vM);
                    p0[j] = s;
                    p1[j] = mul_shoup(d, _mm256_set1_epi32((int)w[j]), _mm256_set1_epi32((int)ws[j]), vM);
                }
            }
        }
        int blk_k = std::min(start_k, L1_LOG);
        int blk_n = 1 << blk_k;
        for (int blk = 0; blk < n; blk += blk_n) {
            __m256i* b = a + blk;
            for (int k = blk_k; k >= 1; k--) {
                int len = 1 << k, half = len >> 1;
                const u32* w = fwd_w[k].data();
                const u32* ws = fwd_ws[k].data();
                for (int i = 0; i < blk_n; i += len) {
                    __m256i* p0 = b + i;
                    __m256i* p1 = b + i + half;
                    for (int j = 0; j < half; j++) {
                        __m256i u = p0[j], v = p1[j];
                        __m256i s = _mm256_add_epi32(u, v);
                        s = _mm256_min_epu32(s, _mm256_sub_epi32(s, vM));
                        __m256i d = _mm256_add_epi32(_mm256_sub_epi32(u, v), vM);
                        p0[j] = s;
                        p1[j] = mul_shoup(d, _mm256_set1_epi32((int)w[j]), _mm256_set1_epi32((int)ws[j]), vM);
                    }
                }
            }
        }
    }

    // Fused zero-padded load + DIF + pointwise mul with K + L1-blocked DIT!
    void convolve_half(const u32* __restrict__ z_half, __m256i* __restrict__ buf,
                       int len, const u32* __restrict__ K, const u32* __restrict__ Ks) const {
        const __m256i vM = _mm256_set1_epi32((int)MOD);
        int lg = __builtin_ctz(len);
        int half = len >> 1;
        // Stage k = lg with second half == 0:
        // buf[j] = z_half[j], buf[j + half] = z_half[j] * fwd_w[lg][j]
        const u32* w0 = fwd_w[lg].data();
        const u32* ws0 = fwd_ws[lg].data();
        for (int j = 0; j < half; j++) {
            __m256i u = _mm256_loadu_si256((const __m256i*)(z_half + j * 8));
            buf[j] = u;
            buf[j + half] = mul_shoup(u, _mm256_set1_epi32((int)w0[j]), _mm256_set1_epi32((int)ws0[j]), vM);
        }
        // Remaining DIF stages from lg-1 down to 1 (L1-blocked!)
        if (lg > 1) ntt8_dif_from(buf, len, lg - 1);

        // L1-blocked: pointwise mul by K + DIT stages 1..L1_LOG inside each 256-block!
        static constexpr int L1_LOG = 8;
        int blk_k = std::min(lg, L1_LOG);
        int blk_n = 1 << blk_k;
        for (int blk = 0; blk < len; blk += blk_n) {
            __m256i* b = buf + blk;
            const u32* kb = K + blk;
            const u32* ksb = Ks + blk;
            for (int i = 0; i < blk_n; i++) {
                b[i] = mul_shoup(b[i], _mm256_set1_epi32((int)kb[i]), _mm256_set1_epi32((int)ksb[i]), vM);
            }
            for (int k = 1; k <= blk_k; k++) {
                int slen = 1 << k, shalf = slen >> 1;
                const u32* w = inv_w[k].data();
                const u32* ws = inv_ws[k].data();
                for (int i = 0; i < blk_n; i += slen) {
                    __m256i* p0 = b + i;
                    __m256i* p1 = b + i + shalf;
                    for (int j = 0; j < shalf; j++) {
                        __m256i u = p0[j], v = p1[j];
                        __m256i t = mul_shoup(v, _mm256_set1_epi32((int)w[j]), _mm256_set1_epi32((int)ws[j]), vM);
                        __m256i s = _mm256_add_epi32(u, t);
                        s = _mm256_min_epu32(s, _mm256_sub_epi32(s, vM));
                        __m256i dp = _mm256_add_epi32(_mm256_sub_epi32(u, t), vM);
                        p0[j] = s;
                        p1[j] = _mm256_min_epu32(dp, _mm256_sub_epi32(dp, vM));
                    }
                }
            }
        }
        // Remaining outer DIT stages from blk_k + 1 to lg
        for (int k = blk_k + 1; k <= lg; k++) {
            int slen = 1 << k, shalf = slen >> 1;
            const u32* w = inv_w[k].data();
            const u32* ws = inv_ws[k].data();
            for (int i = 0; i < len; i += slen) {
                __m256i* p0 = buf + i;
                __m256i* p1 = buf + i + shalf;
                for (int j = 0; j < shalf; j++) {
                    __m256i u = p0[j], v = p1[j];
                    __m256i t = mul_shoup(v, _mm256_set1_epi32((int)w[j]), _mm256_set1_epi32((int)ws[j]), vM);
                    __m256i s = _mm256_add_epi32(u, t);
                    s = _mm256_min_epu32(s, _mm256_sub_epi32(s, vM));
                    __m256i dp = _mm256_add_epi32(_mm256_sub_epi32(u, t), vM);
                    p0[j] = s;
                    p1[j] = _mm256_min_epu32(dp, _mm256_sub_epi32(dp, vM));
                }
            }
        }
        // Note: we only need indices [half .. len-1] scaled by inv_n[lg]!
        __m256i vin  = _mm256_set1_epi32((int)inv_n[lg]);
        __m256i vins = _mm256_set1_epi32((int)inv_ns[lg]);
        for (int i = half; i < len; i++) {
            buf[i] = mul_shoup(buf[i], vin, vins, vM);
        }
    }
};

struct SharedPrimeData {
    int p, degree, max_len;
    FastMod fm;
    vector<u32> k_pos, inv, f_pos;
    NTT8<M1> ntt1;
    NTT8<M2> ntt2;
    vector<vector<u32>> K1, K1s, K2, K2s;

    void init(int prime, const vector<u32>& k_in, const vector<u32>& inv_in, const vector<u32>& f_in) {
        p = prime;
        degree = p - (p + 1) / 3;
        fm.init(p);
        k_pos = k_in; inv = inv_in; f_pos = f_in;
        max_len = 1;
        while (max_len <= p) max_len <<= 1;
        ntt1.init(max_len);
        ntt2.init(max_len);
        int max_lg = __builtin_ctz(max_len);
        K1.resize(max_lg + 1); K1s.resize(max_lg + 1);
        K2.resize(max_lg + 1); K2s.resize(max_lg + 1);
        for (int lg = 7; lg <= max_lg; lg++) {
            int len = 1 << lg;
            K1[lg].assign(len, 0); K2[lg].assign(len, 0);
            int lim = std::min(len - 1, p);
            for (int d = 1; d <= lim; d++) { K1[lg][d] = k_pos[d]; K2[lg][d] = k_pos[d]; }
            ntt1.ntt_scalar_dif(K1[lg]);
            ntt2.ntt_scalar_dif(K2[lg]);
            K1s[lg].resize(len); K2s[lg].resize(len);
            for (int i = 0; i < len; i++) {
                K1s[lg][i] = NTT8<M1>::shoup(K1[lg][i]);
                K2s[lg][i] = NTT8<M2>::shoup(K2[lg][i]);
            }
        }
    }
};

struct WorkerBuf {
    vector<u32> z_arr;
    vector<u64> c_arr;
    vector<V8> buf;      // SINGLE buffer reused for M1 and M2!
    vector<V8> res1;     // Only half-size to save M1 results!
    int j_vals[8];
    int max_depth;

    static constexpr int BASE = 128;

    void resize(int p, int max_len) {
        z_arr.resize((p + 2) * 8);
        c_arr.resize((p + 2) * 8);
        buf.resize(max_len);
        res1.resize(max_len >> 1);
    }

    void cdq(const SharedPrimeData& S, int l, int r) {
        if (l > max_depth) return;
        int len = r - l;
        if (len <= BASE) {
            int lim = std::min(r - 1, max_depth);
            const u32* kp = S.k_pos.data();
            const u32* fp = S.f_pos.data();
            const u32* invp = S.inv.data();
            const FastMod& fm = S.fm;
            int p = S.p;
            for (int d = l; d <= lim; d++) {
                if (d == 0) {
                    for (int t = 0; t < 8; t++) z_arr[t] = 1;
                    continue;
                }
                u64 s0 = c_arr[d * 8 + 0], s1 = c_arr[d * 8 + 1];
                u64 s2 = c_arr[d * 8 + 2], s3 = c_arr[d * 8 + 3];
                u64 s4 = c_arr[d * 8 + 4], s5 = c_arr[d * 8 + 5];
                u64 s6 = c_arr[d * 8 + 6], s7 = c_arr[d * 8 + 7];
                for (int s = l; s < d; s++) {
                    u64 kv = kp[d - s];
                    const u32* zs = &z_arr[s * 8];
                    s0 += zs[0] * kv; s1 += zs[1] * kv;
                    s2 += zs[2] * kv; s3 += zs[3] * kv;
                    s4 += zs[4] * kv; s5 += zs[5] * kv;
                    s6 += zs[6] * kv; s7 += zs[7] * kv;
                }
                u32 c0 = fm.reduce(s0), c1 = fm.reduce(s1);
                u32 c2 = fm.reduce(s2), c3 = fm.reduce(s3);
                u32 c4 = fm.reduce(s4), c5 = fm.reduce(s5);
                u32 c6 = fm.reduce(s6), c7 = fm.reduce(s7);
                c_arr[d * 8 + 0] = c0; c_arr[d * 8 + 1] = c1;
                c_arr[d * 8 + 2] = c2; c_arr[d * 8 + 3] = c3;
                c_arr[d * 8 + 4] = c4; c_arr[d * 8 + 5] = c5;
                c_arr[d * 8 + 6] = c6; c_arr[d * 8 + 7] = c7;
                if (d < p) {
                    u64 invd = invp[d];
                    u32* zd = &z_arr[d * 8];
                    zd[0] = fm.reduce((u64)c0 * fm.reduce((u64)fp[p + j_vals[0] - d] * invd));
                    zd[1] = fm.reduce((u64)c1 * fm.reduce((u64)fp[p + j_vals[1] - d] * invd));
                    zd[2] = fm.reduce((u64)c2 * fm.reduce((u64)fp[p + j_vals[2] - d] * invd));
                    zd[3] = fm.reduce((u64)c3 * fm.reduce((u64)fp[p + j_vals[3] - d] * invd));
                    zd[4] = fm.reduce((u64)c4 * fm.reduce((u64)fp[p + j_vals[4] - d] * invd));
                    zd[5] = fm.reduce((u64)c5 * fm.reduce((u64)fp[p + j_vals[5] - d] * invd));
                    zd[6] = fm.reduce((u64)c6 * fm.reduce((u64)fp[p + j_vals[6] - d] * invd));
                    zd[7] = fm.reduce((u64)c7 * fm.reduce((u64)fp[p + j_vals[7] - d] * invd));
                }
            }
            return;
        }
        int mid = l + (len >> 1);
        cdq(S, l, mid);
        if (mid > max_depth) return;

        int half = len >> 1;
        int lg = __builtin_ctz(len);
        int r_lim = std::min(r, max_depth + 1);
        int cnt_out = r_lim - mid;

        // Prime 1 completely in buf, save [half .. half + cnt_out - 1] to res1
        S.ntt1.convolve_half(&z_arr[l * 8], &buf[0].v, len, S.K1[lg].data(), S.K1s[lg].data());
        for (int i = 0; i < cnt_out; i++) res1[i].v = buf[half + i].v;

        // Prime 2 completely in the SAME buf!
        S.ntt2.convolve_half(&z_arr[l * 8], &buf[0].v, len, S.K2[lg].data(), S.K2s[lg].data());

        // CRT merge
        const FastMod& fm = S.fm;
        u64 m1p = fm.m1_mod_p;
        alignas(32) u32 r1[8], r2[8];
        for (int i = 0; i < cnt_out; i++) {
            _mm256_store_si256((__m256i*)r1, res1[i].v);
            _mm256_store_si256((__m256i*)r2, buf[half + i].v);
            u64* cd = &c_arr[(mid + i) * 8];
            for (int t = 0; t < 8; t++) {
                u32 a1 = r1[t], a2 = r2[t];
                u32 diff = (a2 >= a1) ? (a2 - a1) : (a2 + M2 - a1);
                u32 k_crt = mod_m2_fast((u64)diff * INV_M1_MOD_M2);
                cd[t] += fm.reduce((u64)a1 + (u64)k_crt * m1p);
            }
        }
        cdq(S, mid, r);
    }
};

bool is_prime(int p) {
    if (p < 2) return false;
    if (p % 2 == 0) return p == 2;
    for (int i = 3; i * i <= p; i += 2) if (p % i == 0) return false;
    return true;
}

std::string solve_prime(int p, bool early_abort_not_good = false) {
    FastMod fm; fm.init(p);
    vector<Z> sq(2 * p + 1), g(p + 1), a(p + 1);
    vector<u32> inv(p);
    inv[1] = 1;
    for (int i = 2; i < p; i++) inv[i] = (u32)(p - (u64)(p / i) * inv[p % i] % p);
    for (int i = 0; i <= 2 * p; i++) sq[i] = Z(i) * i % p;

    a[1] = 1;
    for (int n = 2; n <= p; n++) {
        Z s = 0;
        for (int i = 1; i < n; ++i) {
            Z d = 2 * i - n;
            u32 q = fm.reduce((u64)((Z)i * (n - i) + 2 * d * d));
            s += fm.reduce((u64)a[i] * a[n - i]) * (u64)q;
            if ((i & 31) == 0) s = fm.reduce((u64)s);
        }
        a[n] = (p - (Z)fm.reduce((u64)fm.reduce((u64)(2 * n) * fm.reduce((u64)s)) * inv[n - 1])) % p;
    }
    Z gamma = 0, fac = 1;
    for (int i = 1; i <= p; i++) { g[i] = fac * a[i] % p; fac = fac * i % p; }
    for (int i = 1; i <= p; i++) {
        Z d = 2 * i - p - 1;
        Z q = ((Z)i * (p + 1 - i) + 2 * d * d) % p;
        Z term = g[i] * g[p + 1 - i] % p * q % p;
        gamma += (i % 2 ? term : -term);
    }
    gamma = modp(-2 * (gamma % p), p);

    vector<Z> w(p + 1), w2(p + 2), y(p + 1), b(p + 1), u(p, 0), lam(p, 0);
    vector<u32> k_pos(p + 1, 0), f_pos(2 * p + 1);
    for (int i = 0; i <= 2 * p; i++) f_pos[i] = fm.reduce((u64)(2 * sq[i]) * (i + 1));
    w[1] = 1;
    for (int n = 1; n <= p; n++) {
        Z s = 0;
        for (int i = 1; i < n; i++) { s += w[i] * y[n - i]; if ((i & 31) == 0) s = fm.reduce((u64)s); }
        if (n >= 2) w[n] = fm.reduce((u64)s);
        s = 0;
        for (int i = 1; i <= n; i++) { s += w[i] * w[n + 1 - i]; if ((i & 31) == 0) s = fm.reduce((u64)s); }
        w2[n + 1] = fm.reduce((u64)s);
        b[n] = fm.reduce((u64)fm.reduce((u64)(n + 1) * inv[2]) * w2[n + 1]);
        y[n] = modp((1 - 2 * Z(n)) % p * b[n], p);
        s = 0;
        for (int i = 1; i <= n; i++) { s += w[i] * w2[n + 2 - i]; if ((i & 31) == 0) s = fm.reduce((u64)s); }
        k_pos[n] = fm.reduce((u64)s);
    }
    for (int t = 0; t < 2; t++) {
        for (int n = 1; n <= p; n++) y[n] = fm.reduce((u64)n * b[n]);
        for (int n = 1; n <= p; n++) {
            Z s = 0;
            for (int i = 1; i <= n; i++) { s += w[i] * y[n + 1 - i]; if ((i & 31) == 0) s = fm.reduce((u64)s); }
            b[n] = fm.reduce((u64)s);
        }
    }
    int degree = p - (p + 1) / 3;
    for (int i = 1; i <= p - 2; i++) b[i] = fm.reduce((u64)b[i] * inv[i + 1]);

    SharedPrimeData S;
    S.init(p, k_pos, inv, f_pos);

    int split = p - degree;
    struct Batch { int jb, cnt; bool need_lam; };
    vector<Batch> batches;
    for (int jb = 1; jb < split; jb += 8) batches.push_back({jb, std::min(8, split - jb), false});
    for (int jb = split; jb <= p - 2; jb += 8) batches.push_back({jb, std::min(8, p - 1 - jb), true});

    std::atomic<bool> found_bad(false);
    #pragma omp parallel
    {
        WorkerBuf W;
        W.resize(p, S.max_len);
        #pragma omp for schedule(dynamic, 2)
        for (int bi = 0; bi < (int)batches.size(); bi++) {
            if (early_abort_not_good && found_bad.load(std::memory_order_relaxed)) continue;
            auto bt = batches[bi];
            for (int t = 0; t < 8; t++) W.j_vals[t] = (t < bt.cnt) ? (bt.jb + t) : (bt.jb + bt.cnt - 1);
            W.max_depth = bt.need_lam ? p : std::max(0, bt.jb + bt.cnt - 2);
            std::fill(W.c_arr.begin(), W.c_arr.begin() + (W.max_depth + 1) * 8, 0);
            int run_len = 1;
            while (run_len <= W.max_depth) run_len <<= 1;
            W.cdq(S, 0, run_len);
            for (int t = 0; t < bt.cnt; t++) {
                int j = bt.jb + t;
                u64 val = 0;
                for (int i = 1; i <= j; i++) {
                    val += (u64)W.z_arr[(j - i) * 8 + t] * b[i];
                    if ((i & 31) == 0) val = S.fm.reduce(val);
                }
                u[j] = modp((Z)S.fm.reduce(val) * (j + 1), p);
                if (u[j] == 0 && early_abort_not_good) found_bad.store(true, std::memory_order_relaxed);
                if (bt.need_lam) {
                    u64 cp = S.fm.reduce(W.c_arr[p * 8 + t]);
                    lam[j] = modp(-4 * (Z)f_pos[j] * (Z)cp, p);
                    if (lam[j] == 0 && early_abort_not_good) found_bad.store(true, std::memory_order_relaxed);
                }
            }
        }
    }

    if (early_abort_not_good && found_bad.load()) {
        return "";
    }

    vector<Z> row(degree + 1);
    for (int i = 1; i <= degree; i++) row[i] = lam[p - i];
    Z invfac = 1;
    for (int s = 1; s <= degree; s++) {
        invfac = invfac * inv[s] % p;
        for (int i = 0; i <= degree - s; i++) row[i] = modp(row[i + 1] - row[i], p);
    }
    Z lead = modp((degree % 2 ? -1 : 1) * row[0] * invfac, p);
    assert(lead != 0);
    for (int j = degree + 1; j < p; j++) {
        for (int i = 1; i <= degree; i++) { row[i] += row[i - 1]; if (row[i] >= p) row[i] -= p; }
        lam[p - j] = row[degree];
    }

    if (early_abort_not_good) {
        for (int j = 1; j < p - 1; j++) if (!u[j] || !lam[j]) return "";
    }

    std::ostringstream oss;
    oss << p << " " << gamma << " " << degree << " " << lead;
    for (int j = 1; j < p - 1; j++) if (!u[j]) oss << " " << j;
    oss << " |";
    for (int j = 1; j < p - 1; j++) if (!lam[j]) oss << " " << j;
    return oss.str();
}

int main(int argc, char** argv) {
    int lo = argc > 1 ? std::atoi(argv[1]) : 5;
    int hi = argc > 2 ? std::atoi(argv[2]) : 1000;
    bool good_only = false, twins_only = false;
    std::string out_path;
    for (int a = 3; a < argc; a++) {
        std::string arg = argv[a];
        if (arg == "--good-only") good_only = true;
        else if (arg == "--twins-only") twins_only = true;
        else if (arg == "--out" && a + 1 < argc) out_path = argv[++a];
    }
    std::ofstream ofs;
    std::ostream* os = &std::cout;
    if (!out_path.empty()) {
        ofs.open(out_path, std::ios::app);
        os = &ofs;
    }
    if (twins_only) {
        for (int i = lo; i + 2 <= hi; i++) {
            if (is_prime(i) && is_prime(i + 2)) {
                std::string s1 = solve_prime(i, true);
                if (!s1.empty()) {
                    std::string s2 = solve_prime(i + 2, true);
                    if (!s2.empty()) {
                        (*os) << "TWIN " << s1 << "  &&  " << s2 << "\n" << std::flush;
                    }
                }
            }
        }
    } else {
        for (int i = lo; i <= hi; i++) if (is_prime(i)) {
            std::string s = solve_prime(i, good_only);
            if (!s.empty()) (*os) << s << "\n" << std::flush;
        }
    }
}
