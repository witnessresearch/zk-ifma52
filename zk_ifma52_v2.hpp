#pragma once


#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wuninitialized"
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif


#include <immintrin.h>
#include <cstdint>
#include <cstddef>
#include <cstring>
#include <array>
#include <vector>
#include <memory>
#include <algorithm>
#include <type_traits>


#ifdef _OPENMP
#include <omp.h>
#endif


namespace zk_ifma52 {


static constexpr uint64_t MASK52 = (1ULL << 52) - 1ULL;


// ============================================================================
// 1. FIELD DESCRIPTORS (BLS12-381 8x52-bit, BN254 5x52-bit)
// ============================================================================


struct Bls12_381_Params {
    static constexpr int NLIMBS = 8;
    static constexpr int NWORDS64 = 6;
    static constexpr int SCALAR_BITS = 255;
    static constexpr uint64_t CURVE_B = 4;
    static constexpr uint64_t P0_INV = 0x3fffcfffcfffdULL; // (-p^-1) mod 2^52


    static constexpr std::array<uint64_t, 8> P = {
        0xeffffffffaaabULL, 0xfeb153ffffb9fULL, 0x6b0f6241eabffULL, 0x12bf6730d2a0fULL,
        0x764774b84f385ULL, 0x1ba7b6434bacdULL, 0x1ea397fe69a4bULL, 0x000000001a011ULL
    };
    static constexpr std::array<uint64_t, 8> P2 = {
        0xdffffffff5556ULL, 0xfd62a7ffff73fULL, 0xd61ec483d57ffULL, 0x257ece61a541eULL,
        0xec8ee9709e70aULL, 0x374f6c869759aULL, 0x3d472ffcd3496ULL, 0x0000000034022ULL
    };
    static constexpr std::array<uint64_t, 8> R = {
        0x6480ea8e9b9afULL, 0x65766c8fe444fULL, 0x8b540fea96f7dULL, 0x3b2ee82efd422ULL,
        0xa6723e5f0ade5ULL, 0xff6eb6fdd4230ULL, 0xe06ef23c24a25ULL, 0x0000000014c8eULL
    };
    static constexpr std::array<uint64_t, 8> R2 = {
        0xa5bf4cb89af51ULL, 0x3afbba7ca31a2ULL, 0x2646160ec71f1ULL, 0xa84d710465903ULL,
        0x3480a4a188311ULL, 0x98e5907ad91f5ULL, 0x2075d74507266ULL, 0x0000000008746ULL
    };
    // 6x64-bit representation of P and R2 for ultra-fast Binary Extended GCD
    static constexpr std::array<uint64_t, 6> P_U64 = {
        0xb9feffffffffaaabULL, 0x1eabfffeb153ffffULL, 0x6730d2a0f6b0f624ULL,
        0x64774b84f38512bfULL, 0x4b1ba7b6434bacd7ULL, 0x1a0111ea397fe69aULL
    };
    static constexpr std::array<uint64_t, 6> R2_U64 = {
        0x1a2a5bf4cb89af51ULL, 0x1f13afbba7ca3ULL | (0x2646160ec71f1ULL << 40), // computed cleanly below
        0, 0, 0, 0
    };
    // GLV endomorphism beta^2 in Montgomery form (R = 2^416 mod p): phi(x,y) = (beta^2*x, y) = (-u^2)*P
    static constexpr std::array<uint64_t, 8> GLV_BETA = {
        0xd75aaff33455fULL, 0xd095356b7cbb6ULL, 0x953a2f6fa079fULL, 0x1080cf0a3d697ULL,
        0x3f7de3465fe7cULL, 0x1f71fd6896ecULL,  0xd9dd9cc172747ULL, 0x7d91ULL
    };
    static constexpr bool IS_BLS12_381 = true;


    // Conversion factors to/from blst Montgomery form (R_blst = 2^384 mod p)
    static constexpr std::array<uint64_t, 8> C_FROM_BLST = {
        0x7fde37dba9366ULL, 0x4e27525bc342bULL, 0x1f5b1e9778489ULL, 0xb872b2b91b9dcULL,
        0xb206f497dfcafULL, 0x4137cc89a9b0bULL, 0xd9d20d7e39959ULL, 0x000000000411cULL
    };
    static constexpr std::array<uint64_t, 8> R_BLST = {
        0x900000002fffdULL, 0x0bc40c0002760ULL, 0x3c758baebf400ULL, 0x57455f4898575ULL,
        0xd77ce58537052ULL, 0x071a97a256ec6ULL, 0xec3fa80e4935cULL, 0x0000000015f65ULL
    };
};


struct Bn254_Params {
    static constexpr int NLIMBS = 5;
    static constexpr int NWORDS64 = 4;
    static constexpr int SCALAR_BITS = 254;
    static constexpr uint64_t CURVE_B = 3;
    static constexpr uint64_t P0_INV = 0x20782e4866389ULL; // (-p^-1) mod 2^52


    static constexpr std::array<uint64_t, 5> P = {
        0x08c16d87cfd47ULL, 0x916871ca8d3c2ULL, 0x181585d97816aULL, 0xa029b85045b68ULL,
        0x030644e72e131ULL
    };
    static constexpr std::array<uint64_t, 5> P2 = {
        0x1182db0f9fa8eULL, 0x22d0e3951a784ULL, 0x302b0bb2f02d5ULL, 0x405370a08b6d0ULL,
        0x060c89ce5c263ULL
    };
    static constexpr std::array<uint64_t, 5> R = {
        0x20880f6fce4b4ULL, 0x49baa989a8455ULL, 0x18f014a498908ULL, 0x724f85a9201d8ULL,
        0x01f16424e1bb7ULL
    };
    static constexpr std::array<uint64_t, 5> R2 = {
        0x8a81d1966eb04ULL, 0x6195018016b86ULL, 0xb4f898c98e615ULL, 0x9969bfd531600ULL,
        0x00a8469a30d3aULL
    };
    static constexpr std::array<uint64_t, 4> P_U64 = {
        0x3c208c16d87cfd47ULL, 0x97816a916871ca8dULL, 0xb85045b68181585dULL, 0x30644e72e131a029ULL
    };
    // GLV endomorphism beta in Montgomery form (R = 2^260 mod p): phi(x,y) = (beta*x, y) = lambda*P
    static constexpr std::array<uint64_t, 5> GLV_BETA = {
        0x5f7cf18a4da6cULL, 0xfcd08fecf4638ULL, 0xf454044c2d458ULL, 0xfc115c5806fd4ULL,
        0x237ab40d91cdULL
    };
    static constexpr bool IS_BLS12_381 = false;
};


// ============================================================================
// 2. FAST 64-BIT MULTI-PRECISION HELPERS FOR BINARY EXTENDED GCD INVERSION
// ============================================================================


template <int W>
struct BigUInt {
    uint64_t w[W];


    inline bool is_one() const noexcept {
        uint64_t acc = w[0] ^ 1ULL;
        for (int i = 1; i < W; ++i) acc |= w[i];
        return acc == 0;
    }


    inline bool is_zero() const noexcept {
        uint64_t acc = 0;
        for (int i = 0; i < W; ++i) acc |= w[i];
        return acc == 0;
    }


    inline bool ge(const BigUInt &o) const noexcept {
        for (int i = W - 1; i >= 0; --i) {
            if (w[i] != o.w[i]) return w[i] > o.w[i];
        }
        return true;
    }


    inline void shr1() noexcept {
        for (int i = 0; i < W - 1; ++i) {
            w[i] = (w[i] >> 1) | (w[i + 1] << 63);
        }
        w[W - 1] >>= 1;
    }


    inline uint64_t add_assign(const BigUInt &o) noexcept {
        unsigned char c = 0;
        for (int i = 0; i < W; ++i) {
            unsigned long long res;
            c = _addcarry_u64(c, w[i], o.w[i], &res);
            w[i] = (uint64_t)res;
        }
        return c;
    }


    inline uint64_t sub_assign(const BigUInt &o) noexcept {
        unsigned char b = 0;
        for (int i = 0; i < W; ++i) {
            unsigned long long res;
            b = _subborrow_u64(b, w[i], o.w[i], &res);
            w[i] = (uint64_t)res;
        }
        return b;
    }


    // Divide by 2 mod p (handles carry-out when x + p overflows W words)
    inline void div2_mod(const BigUInt &p) noexcept {
        if (w[0] & 1ULL) {
            uint64_t c = add_assign(p);
            shr1();
            w[W - 1] |= (c << 63);
        } else {
            shr1();
        }
    }
};


// ============================================================================
// 3. SCALAR RADIX-2^52 MONTGOMERY FIELD (Exact Reference & Edge-Case Ops)
// ============================================================================


template <typename Params>
struct Fp {
    static constexpr int N = Params::NLIMBS;
    static constexpr int W = Params::NWORDS64;
    uint64_t l[N];


    static inline Fp zero() noexcept {
        Fp r{};
        for (int i = 0; i < N; ++i) r.l[i] = 0;
        return r;
    }


    static inline Fp one_mont() noexcept {
        Fp r{};
        for (int i = 0; i < N; ++i) r.l[i] = Params::R[i];
        return r;
    }


    inline bool is_zero_canon() const noexcept {
        uint64_t acc = 0;
        for (int i = 0; i < N; ++i) acc |= l[i];
        return acc == 0;
    }


    inline bool operator==(const Fp &o) const noexcept {
        uint64_t diff = 0;
        for (int i = 0; i < N; ++i) diff |= (l[i] ^ o.l[i]);
        return diff == 0;
    }


    inline bool operator!=(const Fp &o) const noexcept {
        return !(*this == o);
    }


    // Reduce from [0, 2p) to [0, p)
    inline void reduce_canon() noexcept {
        uint64_t d[N];
        uint64_t borrow = 0;
        for (int i = 0; i < N; ++i) {
            uint64_t diff = l[i] - Params::P[i] - borrow;
            borrow = diff >> 63;
            d[i] = diff & MASK52;
        }
        uint64_t mask = borrow - 1ULL;
        for (int i = 0; i < N; ++i) {
            l[i] = (d[i] & mask) | (l[i] & ~mask);
        }
    }


    static inline Fp add(const Fp &a, const Fp &b) noexcept {
        Fp r;
        uint64_t carry = 0;
        for (int i = 0; i < N; ++i) {
            uint64_t s = a.l[i] + b.l[i] + carry;
            r.l[i] = s & MASK52;
            carry = s >> 52;
        }
        r.reduce_canon();
        return r;
    }


    static inline Fp sub(const Fp &a, const Fp &b) noexcept {
        Fp r;
        uint64_t borrow = 0;
        for (int i = 0; i < N; ++i) {
            uint64_t diff = a.l[i] - b.l[i] - borrow;
            borrow = diff >> 63;
            r.l[i] = diff & MASK52;
        }
        uint64_t mask = -borrow;
        uint64_t carry = 0;
        for (int i = 0; i < N; ++i) {
            uint64_t s = r.l[i] + (Params::P[i] & mask) + carry;
            r.l[i] = s & MASK52;
            carry = s >> 52;
        }
        return r;
    }


    static inline Fp neg(const Fp &a) noexcept {
        if (a.is_zero_canon()) return a;
        Fp r;
        uint64_t borrow = 0;
        for (int i = 0; i < N; ++i) {
            uint64_t diff = Params::P[i] - a.l[i] - borrow;
            borrow = diff >> 63;
            r.l[i] = diff & MASK52;
        }
        return r;
    }


    static inline Fp mul(const Fp &a, const Fp &b) noexcept {
        uint64_t t[N + 1] = {};
        for (int i = 0; i < N; ++i) {
            uint64_t ai = a.l[i];
            for (int j = 0; j < N; ++j) {
                unsigned __int128 prod = (unsigned __int128)ai * b.l[j];
                t[j]     += (uint64_t)(prod & MASK52);
                t[j + 1] += (uint64_t)(prod >> 52);
            }
            uint64_t m = ((t[0] & MASK52) * Params::P0_INV) & MASK52;
            {
                unsigned __int128 prod = (unsigned __int128)m * Params::P[0];
                uint64_t t0 = t[0] + (uint64_t)(prod & MASK52);
                t[1] += (t0 >> 52) + (uint64_t)(prod >> 52);
            }
            for (int j = 1; j < N; ++j) {
                unsigned __int128 prod = (unsigned __int128)m * Params::P[j];
                t[j]     += (uint64_t)(prod & MASK52);
                t[j + 1] += (uint64_t)(prod >> 52);
            }
            for (int j = 0; j < N; ++j) t[j] = t[j + 1];
            t[N] = 0;
        }
        Fp r;
        uint64_t carry = 0;
        for (int j = 0; j < N; ++j) {
            uint64_t s = t[j] + carry;
            r.l[j] = s & MASK52;
            carry = s >> 52;
        }
        r.reduce_canon();
        return r;
    }


    static inline Fp sqr(const Fp &a) noexcept {
        return mul(a, a);
    }


    static inline Fp to_mont(const Fp &a) noexcept {
        Fp r2;
        for (int i = 0; i < N; ++i) r2.l[i] = Params::R2[i];
        return mul(a, r2);
    }


    static inline Fp from_mont(const Fp &a) noexcept {
        Fp one{};
        one.l[0] = 1;
        return mul(a, one);
    }


    // Ultra-fast Binary Extended GCD Montgomery inversion!
    // Input: a_mont = a * R mod p (in [0, p)). Output: a^-1 * R mod p = a_mont^-1 * R^2 mod p.
    static Fp inv(const Fp &a) noexcept {
        if (a.is_zero_canon()) return zero();


        BigUInt<W> u{}, v{}, x1{}, x2{}, pm{};
        a.to_u64_le(u.w, W);
        for (int i = 0; i < W; ++i) pm.w[i] = Params::P_U64[i];
        v = pm;


        // Initialize x1 = R^2 mod p, x2 = 0
        Fp r2_fp{};
        for (int i = 0; i < N; ++i) r2_fp.l[i] = Params::R2[i];
        r2_fp.to_u64_le(x1.w, W);
        for (int i = 0; i < W; ++i) x2.w[i] = 0;


        while (!u.is_one() && !v.is_one()) {
            while ((u.w[0] & 1ULL) == 0) {
                u.shr1();
                x1.div2_mod(pm);
            }
            while ((v.w[0] & 1ULL) == 0) {
                v.shr1();
                x2.div2_mod(pm);
            }
            if (u.ge(v)) {
                u.sub_assign(v);
                if (x1.sub_assign(x2)) x1.add_assign(pm);
            } else {
                v.sub_assign(u);
                if (x2.sub_assign(x1)) x2.add_assign(pm);
            }
        }
        const BigUInt<W> &res = u.is_one() ? x1 : x2;
        return from_u64_le(res.w, W);
    }


    static inline Fp from_u64_le(const uint64_t *w, int nw) noexcept {
        Fp r{};
        for (int i = 0; i < N; ++i) {
            int bit = i * 52;
            int wi = bit / 64;
            int sh = bit % 64;
            uint64_t lo = (wi < nw) ? (w[wi] >> sh) : 0ULL;
            uint64_t hi = (sh > 12 && (wi + 1) < nw) ? (w[wi + 1] << (64 - sh)) : 0ULL;
            r.l[i] = (lo | hi) & MASK52;
        }
        return r;
    }


    inline void to_u64_le(uint64_t *w, int nw) const noexcept {
        for (int i = 0; i < nw; ++i) w[i] = 0;
        for (int i = 0; i < N; ++i) {
            int bit = i * 52;
            int wi = bit / 64;
            int sh = bit % 64;
            if (wi < nw) w[wi] |= (l[i] << sh);
            if (sh > 12 && (wi + 1) < nw) w[wi + 1] |= (l[i] >> (64 - sh));
        }
    }
};


// ============================================================================
// 4. 8-WIDE AVX-512IFMA-52 VECTORIZED FIELD (Zero-Spill vpmadd52luq/huq)
// ============================================================================


template <typename Params>
struct Fpx8 {
    static constexpr int N = Params::NLIMBS;
    __m512i l[N];


    static inline Fpx8 set1(const Fp<Params> &a) noexcept {
        Fpx8 r;
        for (int i = 0; i < N; ++i) r.l[i] = _mm512_set1_epi64((long long)a.l[i]);
        return r;
    }


    static inline Fpx8 load8(const Fp<Params> *const ptrs[8]) noexcept {
        Fpx8 r;
        alignas(64) uint64_t tmp[8];
        for (int i = 0; i < N; ++i) {
            tmp[0] = ptrs[0]->l[i];
            tmp[1] = ptrs[1]->l[i];
            tmp[2] = ptrs[2]->l[i];
            tmp[3] = ptrs[3]->l[i];
            tmp[4] = ptrs[4]->l[i];
            tmp[5] = ptrs[5]->l[i];
            tmp[6] = ptrs[6]->l[i];
            tmp[7] = ptrs[7]->l[i];
            r.l[i] = _mm512_load_si512(tmp);
        }
        return r;
    }


    static inline Fpx8 load_aos(const Fp<Params> a[8]) noexcept {
        Fpx8 r;
        alignas(64) uint64_t tmp[8];
        for (int i = 0; i < N; ++i) {
            for (int k = 0; k < 8; ++k) tmp[k] = a[k].l[i];
            r.l[i] = _mm512_load_si512(tmp);
        }
        return r;
    }


    inline void store_aos(Fp<Params> a[8]) const noexcept {
        alignas(64) uint64_t tmp[8];
        for (int i = 0; i < N; ++i) {
            _mm512_store_si512(tmp, l[i]);
            for (int k = 0; k < 8; ++k) a[k].l[i] = tmp[k];
        }
    }


    // Branchless conditional subtract of p: [0, 2p) -> [0, p)
    static inline Fpx8 reduce_canon(const Fpx8 &a) noexcept {
        const __m512i mask52 = _mm512_set1_epi64((long long)MASK52);
        const __m512i zero = _mm512_setzero_si512();
        __m512i d[N];
        __m512i borrow = zero;
        for (int i = 0; i < N; ++i) {
            __m512i pi = _mm512_set1_epi64((long long)Params::P[i]);
            __m512i diff = _mm512_sub_epi64(_mm512_sub_epi64(a.l[i], pi), borrow);
            borrow = _mm512_srli_epi64(diff, 63);
            d[i] = _mm512_and_si512(diff, mask52);
        }
        __mmask8 ge_p = _mm512_cmpeq_epu64_mask(borrow, zero);
        Fpx8 r;
        for (int i = 0; i < N; ++i) {
            r.l[i] = _mm512_mask_mov_epi64(a.l[i], ge_p, d[i]);
        }
        return r;
    }


    // 8-wide add in [0, 2p) -> [0, 2p)
    static inline Fpx8 add(const Fpx8 &a, const Fpx8 &b) noexcept {
        const __m512i mask52 = _mm512_set1_epi64((long long)MASK52);
        const __m512i zero = _mm512_setzero_si512();
        __m512i s[N];
        __m512i carry = zero;
        for (int i = 0; i < N; ++i) {
            __m512i sum = _mm512_add_epi64(_mm512_add_epi64(a.l[i], b.l[i]), carry);
            s[i] = _mm512_and_si512(sum, mask52);
            carry = _mm512_srli_epi64(sum, 52);
        }
        __m512i d[N];
        __m512i borrow = zero;
        for (int i = 0; i < N; ++i) {
            __m512i p2i = _mm512_set1_epi64((long long)Params::P2[i]);
            __m512i diff = _mm512_sub_epi64(_mm512_sub_epi64(s[i], p2i), borrow);
            borrow = _mm512_srli_epi64(diff, 63);
            d[i] = _mm512_and_si512(diff, mask52);
        }
        __mmask8 ge_p2 = _mm512_cmpeq_epu64_mask(borrow, zero);
        Fpx8 r;
        for (int i = 0; i < N; ++i) {
            r.l[i] = _mm512_mask_mov_epi64(s[i], ge_p2, d[i]);
        }
        return r;
    }


    // 8-wide sub in [0, 2p) -> [0, 2p)
    static inline Fpx8 sub(const Fpx8 &a, const Fpx8 &b) noexcept {
        const __m512i mask52 = _mm512_set1_epi64((long long)MASK52);
        const __m512i zero = _mm512_setzero_si512();
        __m512i d[N];
        __m512i borrow = zero;
        for (int i = 0; i < N; ++i) {
            __m512i diff = _mm512_sub_epi64(_mm512_sub_epi64(a.l[i], b.l[i]), borrow);
            borrow = _mm512_srli_epi64(diff, 63);
            d[i] = _mm512_and_si512(diff, mask52);
        }
        __mmask8 neg_mask = _mm512_cmpneq_epu64_mask(borrow, zero);
        Fpx8 r;
        __m512i carry = zero;
        for (int i = 0; i < N; ++i) {
            __m512i p2i = _mm512_maskz_set1_epi64(neg_mask, (long long)Params::P2[i]);
            __m512i sum = _mm512_add_epi64(_mm512_add_epi64(d[i], p2i), carry);
            r.l[i] = _mm512_and_si512(sum, mask52);
            carry = _mm512_srli_epi64(sum, 52);
        }
        return r;
    }


    static inline Fpx8 broadcast(const Fp<Params> &x) noexcept {
        Fpx8 r;
        for (int i = 0; i < N; ++i) r.l[i] = _mm512_set1_epi64((long long)x.l[i]);
        return r;
    }


    // Branchless conditional negation on selected lanes (neg_mask bit k = 1 => p - a[k] if a[k] != 0)
    static inline __attribute__((always_inline)) Fpx8 cond_neg(const Fpx8 &a, __mmask8 neg_mask) noexcept {
        if (neg_mask == 0) return a;
        Fpx8 neg_a;
        __m512i borrow = _mm512_setzero_si512();
        const __m512i vmask = _mm512_set1_epi64((long long)MASK52);
        __m512i any_nz = _mm512_setzero_si512();
        for (int i = 0; i < N; ++i) {
            any_nz = _mm512_or_si512(any_nz, a.l[i]);
            __m512i pi = _mm512_set1_epi64((long long)Params::P[i]);
            __m512i diff = _mm512_sub_epi64(_mm512_sub_epi64(pi, a.l[i]), borrow);
            borrow = _mm512_srli_epi64(diff, 63);
            neg_a.l[i] = _mm512_and_si512(diff, vmask);
        }
        __mmask8 nz_mask = _mm512_cmpneq_epi64_mask(any_nz, _mm512_setzero_si512());
        __mmask8 active = neg_mask & nz_mask;
        Fpx8 r;
        for (int i = 0; i < N; ++i) {
            r.l[i] = _mm512_mask_blend_epi64(active, a.l[i], neg_a.l[i]);
        }
        return r;
    }


    // Zero-spill 8-wide AVX-512IFMA-52 CIOS Montgomery multiplication!
    // Uses inline broadcast for Params::P[j] -> keeps register footprint <= 20 ZMMs!
    static __attribute__((noinline)) void mul_out(Fpx8 *__restrict out,
                                                  const Fpx8 *__restrict a,
                                                  const Fpx8 *__restrict b) noexcept {
        const __m512i zero = _mm512_setzero_si512();
        const __m512i mask52 = _mm512_set1_epi64((long long)MASK52);
        const __m512i p0_inv = _mm512_set1_epi64((long long)Params::P0_INV);


        // Keep b[0..N-1] and t[0..N] in ZMM registers; stream a->l[i] and broadcast P[j] inline
        __m512i bv[N];
        #pragma GCC unroll 8
        for (int j = 0; j < N; ++j) bv[j] = b->l[j];


        __m512i t[N + 1];
        #pragma GCC unroll 9
        for (int j = 0; j <= N; ++j) t[j] = zero;


        #pragma GCC unroll 8
        for (int i = 0; i < N; ++i) {
            __m512i ai = a->l[i];
            #pragma GCC unroll 8
            for (int j = 0; j < N; ++j) {
                t[j]     = _mm512_madd52lo_epu64(t[j], ai, bv[j]);
                t[j + 1] = _mm512_madd52hi_epu64(t[j + 1], ai, bv[j]);
            }
            __m512i m = _mm512_madd52lo_epu64(zero, t[0], p0_inv);
            {
                __m512i p0 = _mm512_set1_epi64((long long)Params::P[0]);
                __m512i t0 = _mm512_madd52lo_epu64(t[0], m, p0);
                t[1] = _mm512_add_epi64(t[1], _mm512_srli_epi64(t0, 52));
                t[1] = _mm512_madd52hi_epu64(t[1], m, p0);
            }
            #pragma GCC unroll 8
            for (int j = 1; j < N; ++j) {
                __m512i pj = _mm512_set1_epi64((long long)Params::P[j]);
                t[j]     = _mm512_madd52lo_epu64(t[j], m, pj);
                t[j + 1] = _mm512_madd52hi_epu64(t[j + 1], m, pj);
            }
            #pragma GCC unroll 8
            for (int j = 0; j < N; ++j) t[j] = t[j + 1];
            t[N] = zero;
        }


        __m512i carry = zero;
        #pragma GCC unroll 8
        for (int j = 0; j < N - 1; ++j) {
            __m512i s = _mm512_add_epi64(t[j], carry);
            out->l[j] = _mm512_and_si512(s, mask52);
            carry = _mm512_srli_epi64(s, 52);
        }
        out->l[N - 1] = _mm512_add_epi64(t[N - 1], carry);
    }


    static inline Fpx8 mul(const Fpx8 &a, const Fpx8 &b) noexcept {
        Fpx8 r;
        mul_out(&r, &a, &b);
        return r;
    }


    static inline Fpx8 sqr(const Fpx8 &a) noexcept {
        Fpx8 r;
        mul_out(&r, &a, &a);
        return r;
    }
};


using Fp381   = Fp<Bls12_381_Params>;
using Fp381x8 = Fpx8<Bls12_381_Params>;
using Fp254   = Fp<Bn254_Params>;
using Fp254x8 = Fpx8<Bn254_Params>;


// ============================================================================
// 5. ELLIPTIC CURVE G1 POINTS (y^2 = x^3 + b, a = 0)
// ============================================================================


template <typename Params>
struct AffinePoint {
    Fp<Params> x;
    Fp<Params> y;
    uint64_t is_inf;


    static inline AffinePoint infinity() noexcept {
        AffinePoint p{};
        p.x = Fp<Params>::zero();
        p.y = Fp<Params>::zero();
        p.is_inf = 1;
        return p;
    }


    inline AffinePoint negate() const noexcept {
        if (is_inf) return *this;
        AffinePoint r = *this;
        r.y = Fp<Params>::neg(y);
        return r;
    }
};


template <typename Params>
struct JacobianPoint {
    Fp<Params> x;
    Fp<Params> y;
    Fp<Params> z;


    static inline JacobianPoint infinity() noexcept {
        JacobianPoint p{};
        p.x = Fp<Params>::one_mont();
        p.y = Fp<Params>::one_mont();
        p.z = Fp<Params>::zero();
        return p;
    }


    static inline JacobianPoint from_affine(const AffinePoint<Params> &a) noexcept {
        if (a.is_inf) return infinity();
        JacobianPoint j;
        j.x = a.x;
        j.y = a.y;
        j.z = Fp<Params>::one_mont();
        return j;
    }


    inline bool is_infinity() const noexcept {
        return z.is_zero_canon();
    }


    inline AffinePoint<Params> to_affine() const noexcept {
        if (is_infinity()) return AffinePoint<Params>::infinity();
        Fp<Params> z_inv = Fp<Params>::inv(z);
        Fp<Params> z_inv2 = Fp<Params>::sqr(z_inv);
        Fp<Params> z_inv3 = Fp<Params>::mul(z_inv2, z_inv);
        AffinePoint<Params> a;
        a.x = Fp<Params>::mul(x, z_inv2);
        a.y = Fp<Params>::mul(y, z_inv3);
        a.is_inf = 0;
        return a;
    }


    static inline JacobianPoint dbl(const JacobianPoint &p) noexcept {
        using F = Fp<Params>;
        if (p.is_infinity() || p.y.is_zero_canon()) return infinity();
        F a = F::sqr(p.x);
        F b = F::sqr(p.y);
        F c = F::sqr(b);
        F xb = F::add(p.x, b);
        F d = F::sub(F::sub(F::sqr(xb), a), c);
        d = F::add(d, d);
        F e = F::add(F::add(a, a), a);
        F f = F::sqr(e);
        JacobianPoint r;
        r.x = F::sub(f, F::add(d, d));
        F c8 = F::add(c, c); c8 = F::add(c8, c8); c8 = F::add(c8, c8);
        r.y = F::sub(F::mul(e, F::sub(d, r.x)), c8);
        F yz = F::mul(p.y, p.z);
        r.z = F::add(yz, yz);
        return r;
    }


    static inline JacobianPoint add(const JacobianPoint &p, const JacobianPoint &q) noexcept {
        using F = Fp<Params>;
        if (p.is_infinity()) return q;
        if (q.is_infinity()) return p;
        F z1z1 = F::sqr(p.z);
        F z2z2 = F::sqr(q.z);
        F u1 = F::mul(p.x, z2z2);
        F u2 = F::mul(q.x, z1z1);
        F s1 = F::mul(p.y, F::mul(q.z, z2z2));
        F s2 = F::mul(q.y, F::mul(p.z, z1z1));
        if (u1 == u2) {
            if (s1 == s2) return dbl(p);
            return infinity();
        }
        F h = F::sub(u2, u1);
        F i = F::add(h, h); i = F::sqr(i);
        F j = F::mul(h, i);
        F rr = F::sub(s2, s1); rr = F::add(rr, rr);
        F v = F::mul(u1, i);
        JacobianPoint res;
        res.x = F::sub(F::sub(F::sqr(rr), j), F::add(v, v));
        F s1j = F::mul(s1, j);
        res.y = F::sub(F::mul(rr, F::sub(v, res.x)), F::add(s1j, s1j));
        F z12 = F::add(p.z, q.z);
        res.z = F::mul(F::sub(F::sub(F::sqr(z12), z1z1), z2z2), h);
        return res;
    }


    static inline JacobianPoint add_affine(const JacobianPoint &p, const AffinePoint<Params> &q) noexcept {
        using F = Fp<Params>;
        if (q.is_inf) return p;
        if (p.is_infinity()) return from_affine(q);
        F z1z1 = F::sqr(p.z);
        F u2 = F::mul(q.x, z1z1);
        F s2 = F::mul(q.y, F::mul(p.z, z1z1));
        if (p.x == u2) {
            if (p.y == s2) return dbl(p);
            return infinity();
        }
        F h = F::sub(u2, p.x);
        F hh = F::sqr(h);
        F i = F::add(hh, hh); i = F::add(i, i);
        F j = F::mul(h, i);
        F rr = F::sub(s2, p.y); rr = F::add(rr, rr);
        F v = F::mul(p.x, i);
        JacobianPoint res;
        res.x = F::sub(F::sub(F::sqr(rr), j), F::add(v, v));
        F y1j = F::mul(p.y, j);
        res.y = F::sub(F::mul(rr, F::sub(v, res.x)), F::add(y1j, y1j));
        F z1h = F::add(p.z, h);
        res.z = F::sub(F::sub(F::sqr(z1h), z1z1), hh);
        return res;
    }
};


template <typename Params>
static inline AffinePoint<Params> affine_add_exact(const AffinePoint<Params> &p,
                                                   const AffinePoint<Params> &q) noexcept {
    using F = Fp<Params>;
    if (p.is_inf) return q;
    if (q.is_inf) return p;
    if (p.x == q.x) {
        if (p.y == q.y) {
            if (p.y.is_zero_canon()) return AffinePoint<Params>::infinity();
            F x2 = F::sqr(p.x);
            F num = F::add(F::add(x2, x2), x2);
            F den = F::add(p.y, p.y);
            F lam = F::mul(num, F::inv(den));
            AffinePoint<Params> r;
            r.x = F::sub(F::sqr(lam), F::add(p.x, p.x));
            r.y = F::sub(F::mul(lam, F::sub(p.x, r.x)), p.y);
            r.is_inf = 0;
            return r;
        }
        return AffinePoint<Params>::infinity();
    }
    F dx = F::sub(q.x, p.x);
    F dy = F::sub(q.y, p.y);
    F lam = F::mul(dy, F::inv(dx));
    AffinePoint<Params> r;
    r.x = F::sub(F::sub(F::sqr(lam), p.x), q.x);
    r.y = F::sub(F::mul(lam, F::sub(p.x, r.x)), p.y);
    r.is_inf = 0;
    return r;
}


// ============================================================================
// 6. 8-WIDE MONTGOMERY BATCH AFFINE ADDITION ENGINE (IFMA-52)
// ============================================================================


template <typename Params, int MAX_VECS = 128>
struct BatchAffineAdder {
    using F   = Fp<Params>;
    using Fx8 = Fpx8<Params>;
    using Pt  = AffinePoint<Params>;


    static constexpr int MAX_TASKS = MAX_VECS * 8;


    struct Task {
        Pt *dst;
        const Pt *p2;
        uint8_t neg2;
    };


    Task tasks[MAX_TASKS];
    int count = 0;


    alignas(64) Fx8 x1_v[MAX_VECS];
    alignas(64) Fx8 y1_v[MAX_VECS];
    alignas(64) Fx8 x2_v[MAX_VECS];
    alignas(64) Fx8 y2_v[MAX_VECS];
    alignas(64) Fx8 dx_v[MAX_VECS];
    alignas(64) Fx8 prod_v[MAX_VECS];


    inline void reset() noexcept { count = 0; }
    inline bool full() const noexcept { return count >= MAX_TASKS; }


    inline void push(Pt *dst, const Pt *p2, uint8_t neg2) noexcept {
        tasks[count++] = { dst, p2, neg2 };
    }


    __attribute__((noinline)) void flush() noexcept {
        if (count == 0) return;
        const int nvecs = (count + 7) >> 3;
        const F one_m = F::one_mont();
        const F zero_m = F::zero();


        Pt dummy_p1{ zero_m, zero_m, 0 };
        Pt dummy_p2{ one_m,  zero_m, 0 };


        // 2-chain interleaved forward sweep: even v (0,2,4,...) and odd v (1,3,5,...)
        for (int v = 0; v < nvecs; ++v) {
            const int base = v * 8;
            if (v + 2 < nvecs) {
                const int pbase = (v + 2) * 8;
                for (int k = 0; k < 8 && (pbase + k) < count; ++k) {
                    _mm_prefetch((const char *)tasks[pbase + k].dst, _MM_HINT_T0);
                    _mm_prefetch((const char *)tasks[pbase + k].p2,  _MM_HINT_T0);
                }
            }
            const F *x1_p[8], *y1_p[8], *x2_p[8], *y2_p[8];
            __mmask8 neg_mask = 0;
            for (int k = 0; k < 8; ++k) {
                int idx = base + k;
                if (idx < count) {
                    x1_p[k] = &tasks[idx].dst->x;
                    y1_p[k] = &tasks[idx].dst->y;
                    x2_p[k] = &tasks[idx].p2->x;
                    y2_p[k] = &tasks[idx].p2->y;
                    if (tasks[idx].neg2) neg_mask |= (__mmask8)(1u << k);
                } else {
                    x1_p[k] = &dummy_p1.x;
                    y1_p[k] = &dummy_p1.y;
                    x2_p[k] = &dummy_p2.x;
                    y2_p[k] = &dummy_p2.y;
                }
            }
            x1_v[v] = Fx8::load8(x1_p);
            y1_v[v] = Fx8::load8(y1_p);
            x2_v[v] = Fx8::load8(x2_p);
            Fx8 y2_raw = Fx8::load8(y2_p);
            y2_v[v] = Fx8::cond_neg(y2_raw, neg_mask);
            dx_v[v] = Fx8::sub(x2_v[v], x1_v[v]);
            if (v < 2) {
                prod_v[v] = dx_v[v];
            } else {
                Fx8::mul_out(&prod_v[v], &prod_v[v - 2], &dx_v[v]);
            }
        }


        // Combine the 2 chains (last_even & last_odd) into 1 inversion (1 Binary Extended GCD for up to 1024 adds!)
        const int last_even = ((nvecs - 1) & ~1);
        const int last_odd  = (nvecs >= 2) ? (((nvecs - 1) & 1) ? (nvecs - 1) : (nvecs - 2)) : -1;


        Fx8 combined_prod;
        if (last_odd >= 0) {
            Fx8::mul_out(&combined_prod, &prod_v[last_even], &prod_v[last_odd]);
        } else {
            combined_prod = prod_v[last_even];
        }


        F last_lanes[8];
        Fx8::reduce_canon(combined_prod).store_aos(last_lanes);


        F lane_pref[8];
        lane_pref[0] = last_lanes[0];
        for (int k = 1; k < 8; ++k) lane_pref[k] = F::mul(lane_pref[k - 1], last_lanes[k]);


        F inv_acc_s = F::inv(lane_pref[7]);
        F last_inv[8];
        for (int k = 7; k >= 1; --k) {
            last_inv[k] = F::mul(inv_acc_s, lane_pref[k - 1]);
            inv_acc_s   = F::mul(inv_acc_s, last_lanes[k]);
        }
        last_inv[0] = inv_acc_s;


        Fx8 combined_inv = Fx8::load_aos(last_inv);


        Fx8 inv_acc[2];
        if (last_odd >= 0) {
            Fx8::mul_out(&inv_acc[0], &combined_inv, &prod_v[last_odd]);
            Fx8::mul_out(&inv_acc[1], &combined_inv, &prod_v[last_even]);
        } else {
            inv_acc[0] = combined_inv;
        }


        // 2-chain interleaved backward sweep
        for (int v = nvecs - 1; v >= 0; --v) {
            const int ch = v & 1;
            Fx8 dx_inv;
            if (v >= 2) {
                Fx8::mul_out(&dx_inv, &inv_acc[ch], &prod_v[v - 2]);
                Fx8 next_acc;
                Fx8::mul_out(&next_acc, &inv_acc[ch], &dx_v[v]);
                inv_acc[ch] = next_acc;
            } else {
                dx_inv = inv_acc[ch];
            }


            Fx8 dy = Fx8::sub(y2_v[v], y1_v[v]);
            Fx8 lam, lam2, lx;
            Fx8::mul_out(&lam, &dy, &dx_inv);
            Fx8::mul_out(&lam2, &lam, &lam);
            Fx8 x3 = Fx8::sub(Fx8::sub(lam2, x1_v[v]), x2_v[v]);
            Fx8 x1_m_x3 = Fx8::sub(x1_v[v], x3);
            Fx8::mul_out(&lx, &lam, &x1_m_x3);
            Fx8 y3 = Fx8::sub(lx, y1_v[v]);


            x3 = Fx8::reduce_canon(x3);
            y3 = Fx8::reduce_canon(y3);


            F x3_s[8], y3_s[8];
            x3.store_aos(x3_s);
            y3.store_aos(y3_s);


            const int base = v * 8;
            const int lim = std::min(8, count - base);
            for (int k = 0; k < lim; ++k) {
                tasks[base + k].dst->x = x3_s[k];
                tasks[base + k].dst->y = y3_s[k];
                tasks[base + k].dst->is_inf = 0;
            }
        }
        count = 0;
    }
};


// ============================================================================
// 7. GLV ENDOMORPHISM DECOMPOSITION + SIGNED-DIGIT (BOOTH) PIPPENGER MSM
// ============================================================================


struct GlvSplit {
    uint64_t k1_lo, k1_hi;
    uint64_t k2_lo, k2_hi;
    uint8_t  neg1;
    uint8_t  neg2;
};


static inline void reduce_256_mod_r(uint64_t w[4], const uint64_t r[4]) noexcept {
    for (;;) {
        bool ge = false;
        for (int i = 3; i >= 0; --i) {
            if (w[i] > r[i]) { ge = true; break; }
            if (w[i] < r[i]) { ge = false; break; }
            if (i == 0) ge = true;
        }
        if (!ge) break;
        unsigned __int128 borrow = 0;
        for (int i = 0; i < 4; ++i) {
            unsigned __int128 sub = (unsigned __int128)r[i] + borrow;
            if (w[i] >= sub) {
                w[i] = (uint64_t)(w[i] - sub);
                borrow = 0;
            } else {
                w[i] = (uint64_t)((((unsigned __int128)1 << 64) + w[i]) - sub);
                borrow = 1;
            }
        }
    }
}


static inline void mul_256x192(const uint64_t a[4], const uint64_t b[3], uint64_t out[7]) noexcept {
    for (int i = 0; i < 7; ++i) out[i] = 0;
    for (int i = 0; i < 4; ++i) {
        unsigned __int128 carry = 0;
        for (int j = 0; j < 3; ++j) {
            unsigned __int128 cur = (unsigned __int128)a[i] * b[j] + out[i + j] + carry;
            out[i + j] = (uint64_t)cur;
            carry = cur >> 64;
        }
        out[i + 3] += (uint64_t)carry;
    }
}


// BLS12-381 GLV: phi(P) = (beta^2 * x, y) = (-u^2) * P
static inline GlvSplit glv_decompose_bls12_381(const uint8_t scalar[32]) noexcept {
    static constexpr uint64_t R_BLS[4] = {
        0xffffffff00000001ULL, 0x53bda402fffe5bfeULL,
        0x3339d80809a1d805ULL, 0x73eda753299d7d48ULL
    };
    static constexpr unsigned __int128 M_BLS =
        ((unsigned __int128)0xac45a4010001a402ULL << 64) | 0x0000000100000000ULL;
    static constexpr uint64_t MU_BLS[3] = {
        0x63f6e522f6cfee2eULL, 0x7c6becf1e01faaddULL, 0x1ULL
    };


    uint64_t k[4];
    std::memcpy(k, scalar, 32);
    reduce_256_mod_r(k, R_BLS);


    uint64_t prod[7];
    mul_256x192(k, MU_BLS, prod);
    unsigned __int128 q = ((unsigned __int128)prod[5] << 64) | prod[4];


    uint64_t q0 = (uint64_t)q, q1 = (uint64_t)(q >> 64);
    uint64_t m0 = (uint64_t)M_BLS, m1 = (uint64_t)(M_BLS >> 64);
    unsigned __int128 p00 = (unsigned __int128)q0 * m0;
    unsigned __int128 p01 = (unsigned __int128)q0 * m1;
    unsigned __int128 p10 = (unsigned __int128)q1 * m0;
    unsigned __int128 p11 = (unsigned __int128)q1 * m1;


    uint64_t qm[4];
    qm[0] = (uint64_t)p00;
    unsigned __int128 mid = (p00 >> 64) + (uint64_t)p01 + (uint64_t)p10;
    qm[1] = (uint64_t)mid;
    unsigned __int128 hi = (mid >> 64) + (p01 >> 64) + (p10 >> 64) + (uint64_t)p11;
    qm[2] = (uint64_t)hi;
    qm[3] = (uint64_t)((hi >> 64) + (p11 >> 64));


    uint64_t rem[4];
    unsigned __int128 borrow = 0;
    for (int i = 0; i < 4; ++i) {
        unsigned __int128 sub = (unsigned __int128)qm[i] + borrow;
        if (k[i] >= sub) {
            rem[i] = (uint64_t)(k[i] - sub);
            borrow = 0;
        } else {
            rem[i] = (uint64_t)((((unsigned __int128)1 << 64) + k[i]) - sub);
            borrow = 1;
        }
    }
    while (rem[3] == 0 && (rem[2] != 0 || (((unsigned __int128)rem[1] << 64) | rem[0]) >= M_BLS)) {
        unsigned __int128 b = 0;
        uint64_t mw[4] = { m0, m1, 0, 0 };
        for (int i = 0; i < 4; ++i) {
            unsigned __int128 sub = (unsigned __int128)mw[i] + b;
            if (rem[i] >= sub) {
                rem[i] = (uint64_t)(rem[i] - sub);
                b = 0;
            } else {
                rem[i] = (uint64_t)((((unsigned __int128)1 << 64) + rem[i]) - sub);
                b = 1;
            }
        }
        q += 1;
    }


    GlvSplit out;
    out.k1_lo = rem[0];
    out.k1_hi = rem[1];
    out.k2_lo = (uint64_t)q;
    out.k2_hi = (uint64_t)(q >> 64);
    out.neg1  = 0;
    out.neg2  = 1;
    return out;
}


// BN254 GLV: phi(P) = (beta * x, y) = lambda * P
static inline GlvSplit glv_decompose_bn254(const uint8_t scalar[32]) noexcept {
    static constexpr uint64_t R_BN[4] = {
        0x43e1f593f0000001ULL, 0x2833e84879b97091ULL,
        0xb85045b68181585dULL, 0x30644e72e131a029ULL
    };
    static constexpr unsigned __int128 A1 =
        ((unsigned __int128)0x6f4d8248eeb859fcULL << 64) | 0x8211bbeb7d4f1128ULL;
    static constexpr unsigned __int128 ABS_B1 = 0x89d3256894d213e3ULL;
    static constexpr unsigned __int128 A2     = 0x89d3256894d213e3ULL;
    static constexpr unsigned __int128 B2 =
        ((unsigned __int128)0x6f4d8248eeb859fdULL << 64) | 0x0be4e1541221250bULL;
    static constexpr uint64_t G1[3] = {
        0x5398fd0300ff6565ULL, 0x4ccef014a773d2d2ULL, 0x2ULL
    };
    static constexpr uint64_t G2[3] = {
        0xd91d232ec7e0b3d7ULL, 0x2ULL, 0x0ULL
    };


    uint64_t k[4];
    std::memcpy(k, scalar, 32);
    reduce_256_mod_r(k, R_BN);


    uint64_t p1[7], p2[7];
    mul_256x192(k, G1, p1);
    mul_256x192(k, G2, p2);
    unsigned __int128 c1 = ((unsigned __int128)p1[5] << 64) | p1[4];
    if (p1[3] >> 63) c1 += 1;
    unsigned __int128 c2 = ((unsigned __int128)p2[5] << 64) | p2[4];
    if (p2[3] >> 63) c2 += 1;


    unsigned __int128 k_lo = ((unsigned __int128)k[1] << 64) | k[0];
    __int128 k1_s = (__int128)(k_lo - c1 * A1 - c2 * A2);
    __int128 k2_s = (__int128)(c1 * ABS_B1 - c2 * B2);


    GlvSplit out;
    if (k1_s < 0) {
        unsigned __int128 v = (unsigned __int128)(-k1_s);
        out.k1_lo = (uint64_t)v;
        out.k1_hi = (uint64_t)(v >> 64);
        out.neg1  = 1;
    } else {
        unsigned __int128 v = (unsigned __int128)k1_s;
        out.k1_lo = (uint64_t)v;
        out.k1_hi = (uint64_t)(v >> 64);
        out.neg1  = 0;
    }
    if (k2_s < 0) {
        unsigned __int128 v = (unsigned __int128)(-k2_s);
        out.k2_lo = (uint64_t)v;
        out.k2_hi = (uint64_t)(v >> 64);
        out.neg2  = 1;
    } else {
        unsigned __int128 v = (unsigned __int128)k2_s;
        out.k2_lo = (uint64_t)v;
        out.k2_hi = (uint64_t)(v >> 64);
        out.neg2  = 0;
    }
    return out;
}


template <typename Params>
static inline GlvSplit glv_decompose(const uint8_t scalar[32]) noexcept {
    if constexpr (Params::IS_BLS12_381) {
        return glv_decompose_bls12_381(scalar);
    } else {
        return glv_decompose_bn254(scalar);
    }
}


template <typename Params>
static inline int select_msm_window(size_t npoints) noexcept {
    if (npoints < (1ULL << 10)) return 8;
    if (npoints < (1ULL << 12)) return 10;
    if (npoints < (1ULL << 14)) return 12;
    if (npoints < (1ULL << 16)) return 13;
    if (npoints < (1ULL << 18)) return 14;
    if (npoints < (1ULL << 20)) return 15;
    return 16;
}


template <typename Params>
static inline int select_glv_window(size_t npoints) noexcept {
    if (npoints < (1ULL << 10)) return 9;
    if (npoints < (1ULL << 12)) return 11;
    if (npoints < (1ULL << 14)) return 13;
    if (npoints < (1ULL << 16)) return 14;
    if (npoints < (1ULL << 18)) return 15;
    if (npoints < (1ULL << 20)) return 17;
    return 17;
}


static inline void booth_recode_256(const uint8_t scalar[32], int c, int nwindows, int32_t *digits) noexcept {
    uint64_t w0, w1, w2, w3;
    std::memcpy(&w0, scalar + 0,  8);
    std::memcpy(&w1, scalar + 8,  8);
    std::memcpy(&w2, scalar + 16, 8);
    std::memcpy(&w3, scalar + 24, 8);
    const uint64_t words[4] = { w0, w1, w2, w3 };
    const int32_t half = 1 << (c - 1);
    const int32_t full = 1 << c;
    const uint64_t mask = (uint64_t)(full - 1);


    int32_t carry = 0;
    for (int w = 0; w < nwindows; ++w) {
        int bit = w * c;
        int wi = bit >> 6;
        int sh = bit & 63;
        uint64_t val = 0;
        if (wi < 4) {
            val = words[wi] >> sh;
            if (sh + c > 64 && wi + 1 < 4) {
                val |= words[wi + 1] << (64 - sh);
            }
        }
        int32_t v = (int32_t)(val & mask) + carry;
        if (v >= half) {
            digits[w] = v - full;
            carry = 1;
        } else {
            digits[w] = v;
            carry = 0;
        }
    }
}


static inline void booth_recode_128(uint64_t lo, uint64_t hi, uint8_t negate_all,
                                    int c, int nwindows, int32_t *digits) noexcept {
    const uint64_t words[2] = { lo, hi };
    const int32_t half = 1 << (c - 1);
    const int32_t full = 1 << c;
    const uint64_t mask = (uint64_t)(full - 1);


    int32_t carry = 0;
    for (int w = 0; w < nwindows; ++w) {
        int bit = w * c;
        int wi = bit >> 6;
        int sh = bit & 63;
        uint64_t val = 0;
        if (wi < 2) {
            val = words[wi] >> sh;
            if (sh + c > 64 && wi + 1 < 2) {
                val |= words[wi + 1] << (64 - sh);
            }
        }
        int32_t v = (int32_t)(val & mask) + carry;
        int32_t d;
        if (v >= half) {
            d = v - full;
            carry = 1;
        } else {
            d = v;
            carry = 0;
        }
        digits[w] = negate_all ? -d : d;
    }
}


template <typename Params>
static JacobianPoint<Params> pippenger_from_digits(const AffinePoint<Params> *points,
                                                   const int32_t *win_digits,
                                                   size_t npoints,
                                                   int c,
                                                   int nwindows,
                                                   int nthreads) {
    using Pt  = AffinePoint<Params>;
    using Jac = JacobianPoint<Params>;


#ifndef _OPENMP
    (void)nthreads;
#endif
    const size_t nbuckets = 1ULL << (c - 1);
    std::vector<Jac> win_sums(nwindows, Jac::infinity());


#ifdef _OPENMP
    #pragma omp parallel num_threads(nthreads) if(nthreads > 1 && nwindows > 1)
#endif
    {
        std::vector<Pt> buckets(nbuckets);
        std::vector<uint32_t> stamp(nbuckets, 0);
        uint32_t cur_stamp = 1;


        struct Deferred {
            uint32_t bucket;
            uint32_t pt_idx;
            uint8_t  neg;
        };
        std::vector<Deferred> deferred;
        deferred.reserve(4096);
        std::vector<Deferred> next_deferred;
        next_deferred.reserve(4096);


        auto adder_ptr = std::make_unique<BatchAffineAdder<Params, 128>>(); // 1,024 adds per inversion!
        auto &adder = *adder_ptr;


        auto process_pair = [&](uint32_t bidx, uint32_t pidx, uint8_t neg,
                                std::vector<Deferred> &defer_out) {
            const Pt &pt = points[pidx];
            if (pt.is_inf) return;
            Pt &b = buckets[bidx];
            if (stamp[bidx] == cur_stamp) {
                defer_out.push_back({ bidx, pidx, neg });
                return;
            }
            if (b.is_inf) {
                b = neg ? pt.negate() : pt;
                return;
            }
            if (__builtin_expect(b.x.l[0] == pt.x.l[0], 0)) {
                if (b.x == pt.x) {
                    Pt p_eff = neg ? pt.negate() : pt;
                    b = affine_add_exact(b, p_eff);
                    return;
                }
            }
            stamp[bidx] = cur_stamp;
            adder.push(&b, &pt, neg);
            if (adder.full()) {
                adder.flush();
                cur_stamp++;
                if (cur_stamp == 0) {
                    std::fill(stamp.begin(), stamp.end(), 0);
                    cur_stamp = 1;
                }
            }
        };


#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (int w = 0; w < nwindows; ++w) {
            for (size_t b = 0; b < nbuckets; ++b) buckets[b].is_inf = 1;
            deferred.clear();
            adder.reset();
            cur_stamp++;
            if (cur_stamp == 0) {
                std::fill(stamp.begin(), stamp.end(), 0);
                cur_stamp = 1;
            }


            const int32_t *digits = win_digits + (size_t)w * npoints;


            for (size_t i = 0; i < npoints; ++i) {
                if (i + 16 < npoints) {
                    int32_t pd = digits[i + 16];
                    if (pd != 0) {
                        uint32_t pb = (uint32_t)((pd < 0) ? (-pd - 1) : (pd - 1));
                        _mm_prefetch((const char *)&buckets[pb], _MM_HINT_T0);
                        _mm_prefetch((const char *)&stamp[pb], _MM_HINT_T0);
                    }
                    _mm_prefetch((const char *)&points[i + 16], _MM_HINT_T0);
                }
                int32_t d = digits[i];
                if (d == 0) continue;
                uint8_t neg = (d < 0) ? 1 : 0;
                uint32_t bidx = (uint32_t)(neg ? (-d - 1) : (d - 1));
                process_pair(bidx, (uint32_t)i, neg, deferred);
            }
            adder.flush();


            while (!deferred.empty()) {
                cur_stamp++;
                if (cur_stamp == 0) {
                    std::fill(stamp.begin(), stamp.end(), 0);
                    cur_stamp = 1;
                }
                next_deferred.clear();
                size_t before = deferred.size();
                for (size_t idx = 0; idx < deferred.size(); ++idx) {
                    if (idx + 16 < deferred.size()) {
                        _mm_prefetch((const char *)&buckets[deferred[idx + 16].bucket], _MM_HINT_T0);
                    }
                    const auto &item = deferred[idx];
                    process_pair(item.bucket, item.pt_idx, item.neg, next_deferred);
                }
                adder.flush();
                size_t resolved = before - next_deferred.size();
                deferred.swap(next_deferred);


                // O(M) Pairwise 1,024-wide Batch-Affine Tree Reduction for hot-bucket collisions
                if (!deferred.empty() && deferred.size() >= 64 && (resolved < 32 || (deferred.size() >= 256 && resolved * 4 < deferred.size()))) {
                    std::sort(deferred.begin(), deferred.end(),
                              [](const Deferred &a, const Deferred &b) { return a.bucket < b.bucket; });
                    std::vector<Pt> pool;
                    pool.reserve(deferred.size());
                    struct Seg { uint32_t bidx; size_t start; size_t len; };
                    std::vector<Seg> segs;
                    size_t pos = 0;
                    while (pos < deferred.size()) {
                        uint32_t bidx = deferred[pos].bucket;
                        size_t seg_start = pool.size();
                        while (pos < deferred.size() && deferred[pos].bucket == bidx) {
                            const Pt &pt = points[deferred[pos].pt_idx];
                            if (!pt.is_inf) {
                                pool.push_back(deferred[pos].neg ? pt.negate() : pt);
                            }
                            ++pos;
                        }
                        if (pool.size() > seg_start) {
                            segs.push_back({ bidx, seg_start, pool.size() - seg_start });
                        }
                    }
                    for (;;) {
                        size_t total_pairs = 0;
                        for (const auto &s : segs) total_pairs += (s.len >> 1);
                        if (total_pairs < 16) break;
                        adder.reset();
                        for (auto &s : segs) {
                            size_t pairs = s.len >> 1;
                            for (size_t j = 0; j < pairs; ++j) {
                                Pt &p1 = pool[s.start + j];
                                const Pt &p2 = pool[s.start + j + pairs];
                                if (p2.is_inf) continue;
                                if (p1.is_inf) {
                                    p1 = p2;
                                } else if (__builtin_expect(p1.x.l[0] == p2.x.l[0], 0) && p1.x == p2.x) {
                                    p1 = affine_add_exact(p1, p2);
                                } else {
                                    adder.push(&p1, &p2, 0);
                                    if (adder.full()) adder.flush();
                                }
                            }
                        }
                        adder.flush();
                        for (auto &s : segs) {
                            size_t pairs = s.len >> 1;
                            if (s.len & 1) {
                                pool[s.start + pairs] = pool[s.start + s.len - 1];
                                s.len = pairs + 1;
                            } else {
                                s.len = pairs;
                            }
                        }
                    }
                    for (const auto &s : segs) {
                        for (size_t j = 0; j < s.len; ++j) {
                            buckets[s.bidx] = affine_add_exact(buckets[s.bidx], pool[s.start + j]);
                        }
                    }
                    deferred.clear();
                    break;
                }
            }


            // Segmented Batch-Affine Bucket Reduction (512-way when nbuckets >= 2048, 256-way when >= 1024)
            if (nbuckets >= 1024) {
                const int nseg = (nbuckets >= 2048) ? 512 : 256;
                const size_t seg_len = nbuckets / (size_t)nseg;
                std::vector<Pt> run(nseg);
                std::vector<Pt> sum(nseg);
                for (int s = 0; s < nseg; ++s) {
                    run[s].is_inf = 1;
                    sum[s].is_inf = 1;
                }
                for (size_t t = seg_len; t-- > 0;) {
                    adder.reset();
                    for (int s = 0; s < nseg; ++s) {
                        const Pt &bk = buckets[(size_t)s * seg_len + t];
                        if (bk.is_inf) continue;
                        if (run[s].is_inf) {
                            run[s] = bk;
                        } else if (__builtin_expect(run[s].x.l[0] == bk.x.l[0], 0) && run[s].x == bk.x) {
                            run[s] = affine_add_exact(run[s], bk);
                        } else {
                            adder.push(&run[s], &bk, 0);
                        }
                    }
                    adder.flush();


                    adder.reset();
                    for (int s = 0; s < nseg; ++s) {
                        if (run[s].is_inf) continue;
                        if (sum[s].is_inf) {
                            sum[s] = run[s];
                        } else if (__builtin_expect(sum[s].x.l[0] == run[s].x.l[0], 0) && sum[s].x == run[s].x) {
                            sum[s] = affine_add_exact(sum[s], run[s]);
                        } else {
                            adder.push(&sum[s], &run[s], 0);
                        }
                    }
                    adder.flush();
                }


                Jac total_sum = Jac::infinity();
                for (int s = 0; s < nseg; ++s) total_sum = Jac::add_affine(total_sum, sum[s]);
                Jac run_acc = Jac::infinity();
                Jac weighted_run = Jac::infinity();
                for (int s = nseg - 1; s >= 1; --s) {
                    run_acc = Jac::add_affine(run_acc, run[s]);
                    weighted_run = Jac::add(weighted_run, run_acc);
                }
                for (size_t k = seg_len; k > 1; k >>= 1) weighted_run = Jac::dbl(weighted_run);
                win_sums[w] = Jac::add(total_sum, weighted_run);
            } else {
                Jac running = Jac::infinity();
                Jac total = Jac::infinity();
                for (size_t b = nbuckets; b-- > 0;) {
                    running = Jac::add_affine(running, buckets[b]);
                    total = Jac::add(total, running);
                }
                win_sums[w] = total;
            }
        }
    }


    Jac acc = win_sums[nwindows - 1];
    for (int w = nwindows - 2; w >= 0; --w) {
        for (int b = 0; b < c; ++b) acc = Jac::dbl(acc);
        acc = Jac::add(acc, win_sums[w]);
    }
    return acc;
}


template <typename Params>
JacobianPoint<Params> msm_pippenger_standard(const AffinePoint<Params> *points,
                                             const uint8_t *scalars,
                                             size_t npoints,
                                             int nthreads = 1,
                                             int force_c = 0) {
    using Jac = JacobianPoint<Params>;
    if (npoints == 0) return Jac::infinity();


    const int c = (force_c > 0) ? force_c : select_msm_window<Params>(npoints);
    const int nwindows = (256 + c - 1) / c;


    std::vector<int32_t> win_digits((size_t)nwindows * npoints);


#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nthreads) if(nthreads > 1 && npoints >= 4096)
#endif
    for (size_t i = 0; i < npoints; ++i) {
        int32_t d[36];
        booth_recode_256(scalars + i * 32, c, nwindows, d);
        for (int w = 0; w < nwindows; ++w) {
            win_digits[(size_t)w * npoints + i] = d[w];
        }
    }
    return pippenger_from_digits<Params>(points, win_digits.data(), npoints, c, nwindows, nthreads);
}


template <typename Params>
JacobianPoint<Params> msm_pippenger_glv(const AffinePoint<Params> *points,
                                        const uint8_t *scalars,
                                        size_t npoints,
                                        int nthreads = 1,
                                        int force_c = 0) {
    using F   = Fp<Params>;
    using Fx8 = Fpx8<Params>;
    using Pt  = AffinePoint<Params>;
    using Jac = JacobianPoint<Params>;


    if (npoints == 0) return Jac::infinity();


    const int c = (force_c > 0) ? force_c : select_glv_window<Params>(npoints);
    const int nwindows = (129 + c - 1) / c;
    const size_t n2 = npoints * 2;


    std::vector<Pt> glv_pts(n2);
    std::vector<int32_t> win_digits((size_t)nwindows * n2);


    F beta_s;
    for (int i = 0; i < Params::NLIMBS; ++i) beta_s.l[i] = Params::GLV_BETA[i];
    const Fx8 beta_v = Fx8::broadcast(beta_s);


#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nthreads) if(nthreads > 1 && npoints >= 2048)
#endif
    for (size_t base = 0; base < npoints; base += 8) {
        const size_t lim = std::min((size_t)8, npoints - base);
        const F *x_ptrs[8];
        for (size_t k = 0; k < 8; ++k) {
            x_ptrs[k] = (k < lim) ? &points[base + k].x : &points[base].x;
        }
        Fx8 xv = Fx8::load8(x_ptrs);
        Fx8 bxv;
        Fx8::mul_out(&bxv, &xv, &beta_v);
        F bx_s[8];
        Fx8::reduce_canon(bxv).store_aos(bx_s);


        for (size_t k = 0; k < lim; ++k) {
            const size_t i = base + k;
            const Pt &p = points[i];
            glv_pts[2 * i] = p;
            if (p.is_inf) {
                glv_pts[2 * i + 1] = Pt::infinity();
            } else {
                glv_pts[2 * i + 1].x = bx_s[k];
                glv_pts[2 * i + 1].y = p.y;
                glv_pts[2 * i + 1].is_inf = 0;
            }


            GlvSplit sp = glv_decompose<Params>(scalars + i * 32);
            int32_t d1[24], d2[24];
            booth_recode_128(sp.k1_lo, sp.k1_hi, sp.neg1, c, nwindows, d1);
            booth_recode_128(sp.k2_lo, sp.k2_hi, sp.neg2, c, nwindows, d2);
            for (int w = 0; w < nwindows; ++w) {
                win_digits[(size_t)w * n2 + (2 * i)]     = d1[w];
                win_digits[(size_t)w * n2 + (2 * i + 1)] = d2[w];
            }
        }
    }


    return pippenger_from_digits<Params>(glv_pts.data(), win_digits.data(), n2, c, nwindows, nthreads);
}


template <typename Params>
JacobianPoint<Params> msm_pippenger(const AffinePoint<Params> *points,
                                    const uint8_t *scalars,
                                    size_t npoints,
                                    int nthreads = 1,
                                    int force_c = 0) {
    return msm_pippenger_glv<Params>(points, scalars, npoints, nthreads, force_c);
}


// ============================================================================
// 8. GOLDILOCKS FIELD (p = 2^64 - 2^32 + 1) + CACHE-BLOCKED AVX-512 NTT
// ============================================================================


namespace goldilocks {


static constexpr uint64_t P   = 0xffffffff00000001ULL;
static constexpr uint64_t EPS = 0xffffffffULL;
static constexpr uint64_t W32 = 1753635133440165772ULL;


static inline uint64_t add(uint64_t a, uint64_t b) noexcept {
    unsigned __int128 s = (unsigned __int128)a + b;
    if (s >= P) s -= P;
    return (uint64_t)s;
}


static inline uint64_t sub(uint64_t a, uint64_t b) noexcept {
    return (a >= b) ? (a - b) : (a + (P - b));
}


static inline uint64_t reduce128(unsigned __int128 x) noexcept {
    uint64_t x_lo = (uint64_t)x;
    uint64_t x_hi = (uint64_t)(x >> 64);
    uint64_t x_hi_hi = x_hi >> 32;
    uint64_t x_hi_lo = x_hi & EPS;


    uint64_t t0 = x_lo - x_hi_hi;
    if (x_lo < x_hi_hi) t0 -= EPS;


    uint64_t t1 = x_hi_lo * EPS;


    uint64_t res = t0 + t1;
    if (res < t0) res += EPS;
    if (res >= P) res -= P;
    return res;
}


static inline uint64_t mul(uint64_t a, uint64_t b) noexcept {
    return reduce128((unsigned __int128)a * b);
}


static inline uint64_t pow_mod(uint64_t base, uint64_t exp) noexcept {
    uint64_t res = 1;
    while (exp > 0) {
        if (exp & 1) res = mul(res, base);
        base = mul(base, base);
        exp >>= 1;
    }
    return res;
}


static inline uint64_t inv(uint64_t a) noexcept {
    return pow_mod(a, P - 2);
}


static inline uint64_t root_of_unity(size_t n) noexcept {
    int log_n = __builtin_ctzll(n);
    return pow_mod(W32, 1ULL << (32 - log_n));
}


static inline __attribute__((always_inline)) __m512i add_x8(__m512i a, __m512i b) noexcept {
    const __m512i vp = _mm512_set1_epi64((long long)P);
    const __m512i veps = _mm512_set1_epi64((long long)EPS);
    __m512i s = _mm512_add_epi64(a, b);
    __mmask8 carry = _mm512_cmplt_epu64_mask(s, a);
    s = _mm512_mask_add_epi64(s, carry, s, veps);
    __mmask8 ge_p = _mm512_cmpge_epu64_mask(s, vp);
    return _mm512_mask_sub_epi64(s, ge_p, s, vp);
}


static inline __attribute__((always_inline)) __m512i sub_x8(__m512i a, __m512i b) noexcept {
    const __m512i veps = _mm512_set1_epi64((long long)EPS);
    __mmask8 borrow = _mm512_cmplt_epu64_mask(a, b);
    __m512i d = _mm512_sub_epi64(a, b);
    return _mm512_mask_sub_epi64(d, borrow, d, veps);
}


static inline __attribute__((always_inline)) __m512i mul_x8(__m512i a, __m512i b) noexcept {
    const __m512i mask32 = _mm512_set1_epi64(0xffffffffLL);
    const __m512i vp     = _mm512_set1_epi64((long long)P);


    __m512i a_hi = _mm512_srli_epi64(a, 32);
    __m512i b_hi = _mm512_srli_epi64(b, 32);


    __m512i ll = _mm512_mul_epu32(a, b);
    __m512i lh = _mm512_mul_epu32(a, b_hi);
    __m512i hl = _mm512_mul_epu32(a_hi, b);
    __m512i hh = _mm512_mul_epu32(a_hi, b_hi);


    __m512i mid = _mm512_add_epi64(_mm512_srli_epi64(ll, 32), _mm512_and_si512(lh, mask32));
    mid = _mm512_add_epi64(mid, _mm512_and_si512(hl, mask32));


    __m512i x_lo = _mm512_or_si512(_mm512_and_si512(ll, mask32), _mm512_slli_epi64(mid, 32));
    __m512i x_hi = _mm512_add_epi64(hh, _mm512_srli_epi64(lh, 32));
    x_hi = _mm512_add_epi64(x_hi, _mm512_srli_epi64(hl, 32));
    x_hi = _mm512_add_epi64(x_hi, _mm512_srli_epi64(mid, 32));


    __m512i x_hi_hi = _mm512_srli_epi64(x_hi, 32);
    __m512i x_hi_lo = _mm512_and_si512(x_hi, mask32);


    __mmask8 borrow = _mm512_cmplt_epu64_mask(x_lo, x_hi_hi);
    __m512i t0 = _mm512_sub_epi64(x_lo, x_hi_hi);
    t0 = _mm512_mask_sub_epi64(t0, borrow, t0, mask32);


    __m512i t1 = _mm512_sub_epi64(_mm512_slli_epi64(x_hi_lo, 32), x_hi_lo);


    __m512i res = _mm512_add_epi64(t0, t1);
    __mmask8 carry = _mm512_cmplt_epu64_mask(res, t0);
    res = _mm512_mask_add_epi64(res, carry, res, mask32);


    __mmask8 ge_p = _mm512_cmpge_epu64_mask(res, vp);
    return _mm512_mask_sub_epi64(res, ge_p, res, vp);
}


static inline void ntt_scalar_ref(uint64_t *a, size_t n, bool inverse = false) {
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    uint64_t w_n = root_of_unity(n);
    if (inverse) w_n = inv(w_n);


    for (size_t len = 2; len <= n; len <<= 1) {
        uint64_t w_len = pow_mod(w_n, n / len);
        size_t half = len >> 1;
        for (size_t i = 0; i < n; i += len) {
            uint64_t w = 1;
            for (size_t j = 0; j < half; ++j) {
                uint64_t u = a[i + j];
                uint64_t v = mul(a[i + j + half], w);
                a[i + j]        = add(u, v);
                a[i + j + half] = sub(u, v);
                w = mul(w, w_len);
            }
        }
    }
    if (inverse) {
        uint64_t n_inv = inv(n);
        for (size_t i = 0; i < n; ++i) a[i] = mul(a[i], n_inv);
    }
}


struct SubNttPlan {
    size_t n = 0;
    std::vector<uint32_t> bitrev;
    std::vector<uint64_t> twiddles;


    void init(size_t n_, bool inverse = false) {
        n = n_;
        int log_n = __builtin_ctzll(n);
        bitrev.resize(n);
        for (size_t i = 0; i < n; ++i) {
            uint32_t r = 0;
            for (int b = 0; b < log_n; ++b) {
                if ((i >> b) & 1) r |= (1U << (log_n - 1 - b));
            }
            bitrev[i] = r;
        }
        twiddles.resize(n);
        uint64_t w_n = root_of_unity(n);
        if (inverse) w_n = inv(w_n);
        for (size_t half = 1; half < n; half <<= 1) {
            uint64_t w_len = pow_mod(w_n, n / (half << 1));
            uint64_t w = 1;
            for (size_t j = 0; j < half; ++j) {
                twiddles[half + j] = w;
                w = mul(w, w_len);
            }
        }
    }


    inline void exec(uint64_t *a) const noexcept {
        for (size_t i = 0; i < n; ++i) {
            uint32_t j = bitrev[i];
            if (i < j) std::swap(a[i], a[j]);
        }
        for (size_t i = 0; i < n; i += 2) {
            uint64_t u = a[i], v = a[i + 1];
            a[i]     = add(u, v);
            a[i + 1] = sub(u, v);
        }
        if (n >= 4) {
            const uint64_t w1 = twiddles[2 + 1];
            for (size_t i = 0; i < n; i += 4) {
                uint64_t u0 = a[i],     v0 = a[i + 2];
                uint64_t u1 = a[i + 1], v1 = mul(a[i + 3], w1);
                a[i]     = add(u0, v0); a[i + 2] = sub(u0, v0);
                a[i + 1] = add(u1, v1); a[i + 3] = sub(u1, v1);
            }
        }
        if (n >= 8) {
            const uint64_t *tw = &twiddles[4];
            for (size_t i = 0; i < n; i += 8) {
                uint64_t u0 = a[i],     v0 = a[i + 4];
                uint64_t u1 = a[i + 1], v1 = mul(a[i + 5], tw[1]);
                uint64_t u2 = a[i + 2], v2 = mul(a[i + 6], tw[2]);
                uint64_t u3 = a[i + 3], v3 = mul(a[i + 7], tw[3]);
                a[i]     = add(u0, v0); a[i + 4] = sub(u0, v0);
                a[i + 1] = add(u1, v1); a[i + 5] = sub(u1, v1);
                a[i + 2] = add(u2, v2); a[i + 6] = sub(u2, v2);
                a[i + 3] = add(u3, v3); a[i + 7] = sub(u3, v3);
            }
        }
        for (size_t half = 8; half < n; half <<= 1) {
            const size_t len = half << 1;
            const uint64_t *tw = &twiddles[half];
            for (size_t i = 0; i < n; i += len) {
                uint64_t *p0 = a + i;
                uint64_t *p1 = a + i + half;
                for (size_t j = 0; j < half; j += 8) {
                    __m512i u = _mm512_loadu_si512(p0 + j);
                    __m512i v = _mm512_loadu_si512(p1 + j);
                    __m512i w = _mm512_loadu_si512(tw + j);
                    __m512i vw = mul_x8(v, w);
                    _mm512_storeu_si512(p0 + j, add_x8(u, vw));
                    _mm512_storeu_si512(p1 + j, sub_x8(u, vw));
                }
            }
        }
    }
};


static inline void transpose_blocked(const uint64_t *src, uint64_t *dst,
                              size_t R, size_t C, int nthreads) {
    (void)nthreads;
    constexpr size_t BLK = 32;
#ifdef _OPENMP
    #pragma omp parallel for collapse(2) schedule(static) num_threads(nthreads) if(nthreads > 1 && R * C >= 262144)
#endif
    for (size_t r0 = 0; r0 < R; r0 += BLK) {
        for (size_t c0 = 0; c0 < C; c0 += BLK) {
            size_t rmax = std::min(r0 + BLK, R);
            size_t cmax = std::min(c0 + BLK, C);
            for (size_t r = r0; r < rmax; ++r) {
                for (size_t c = c0; c < cmax; ++c) {
                    dst[c * R + r] = src[r * C + c];
                }
            }
        }
    }
}


struct FourStepNttPlan {
    size_t n = 0, n1 = 0, n2 = 0;
    bool inverse = false;
    SubNttPlan plan1, plan2;
    std::vector<uint64_t> step_twiddles;
    std::vector<uint64_t> scratch;


    void init(size_t n_, bool inv_ = false) {
        n = n_;
        inverse = inv_;
        int log_n = __builtin_ctzll(n);
        int log_n1 = log_n / 2;
        int log_n2 = log_n - log_n1;
        n1 = 1ULL << log_n1;
        n2 = 1ULL << log_n2;
        plan1.init(n1, inverse);
        plan2.init(n2, inverse);


        step_twiddles.resize(n);
        uint64_t w_n = root_of_unity(n);
        if (inverse) w_n = inv(w_n);
        for (size_t r = 0; r < n1; ++r) {
            uint64_t wr = pow_mod(w_n, r);
            uint64_t cur = 1;
            for (size_t c = 0; c < n2; ++c) {
                step_twiddles[r * n2 + c] = cur;
                cur = mul(cur, wr);
            }
        }
        scratch.resize(n);
    }


    void exec(uint64_t *a, int nthreads = 1) {
        if (n <= 1024) {
            SubNttPlan p;
            p.init(n, inverse);
            p.exec(a);
            if (inverse) {
                uint64_t n_inv = inv(n);
                for (size_t i = 0; i < n; ++i) a[i] = mul(a[i], n_inv);
            }
            return;
        }
        const bool use_mt = (nthreads > 1 && n >= 131072);
        transpose_blocked(a, scratch.data(), n1, n2, use_mt ? nthreads : 1);


#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(nthreads) if(use_mt)
#endif
        for (size_t c = 0; c < n2; ++c) {
            plan1.exec(scratch.data() + c * n1);
        }


        transpose_blocked(scratch.data(), a, n2, n1, use_mt ? nthreads : 1);


#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(nthreads) if(use_mt)
#endif
        for (size_t r = 0; r < n1; ++r) {
            uint64_t *row = a + r * n2;
            const uint64_t *tw = step_twiddles.data() + r * n2;
            for (size_t c = 0; c < n2; c += 8) {
                __m512i v = _mm512_loadu_si512(row + c);
                __m512i w = _mm512_loadu_si512(tw + c);
                _mm512_storeu_si512(row + c, mul_x8(v, w));
            }
            plan2.exec(row);
        }


        transpose_blocked(a, scratch.data(), n1, n2, use_mt ? nthreads : 1);
        if (inverse) {
            const __m512i vn_inv = _mm512_set1_epi64((long long)inv(n));
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(nthreads) if(use_mt)
#endif
            for (size_t i = 0; i < n; i += 8) {
                __m512i v = _mm512_loadu_si512(scratch.data() + i);
                _mm512_storeu_si512(a + i, mul_x8(v, vn_inv));
            }
        } else {
            std::memcpy(a, scratch.data(), n * sizeof(uint64_t));
        }
    }
};


} // namespace goldilocks
} // namespace zk_ifma52


#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif