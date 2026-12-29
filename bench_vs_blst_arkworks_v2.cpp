#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <chrono>
#include <x86intrin.h>
#include <omp.h>


#include "zk_ifma52.hpp"
#include "blst.h"


using namespace zk_ifma52;


static uint64_t splitmix64(uint64_t &x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}


// Convert blst_fp (6x64-bit, R_blst = 2^384 mod p) -> Fp381 (8x52-bit, R = 2^416 mod p)
static inline Fp381 fp381_from_blst(const blst_fp &src) {
    Fp381 raw = Fp381::from_u64_le(src.l, 6);
    Fp381 c;
    for (int i = 0; i < 8; ++i) c.l[i] = Bls12_381_Params::C_FROM_BLST[i];
    return Fp381::mul(raw, c);
}


// Convert Fp381 (8x52-bit, R = 2^416 mod p) -> blst_fp (6x64-bit, R_blst = 2^384 mod p)
static inline blst_fp fp381_to_blst(const Fp381 &src) {
    Fp381 r_blst;
    for (int i = 0; i < 8; ++i) r_blst.l[i] = Bls12_381_Params::R_BLST[i];
    Fp381 conv = Fp381::mul(src, r_blst);
    blst_fp dst{};
    conv.to_u64_le(dst.l, 6);
    return dst;
}


static inline AffinePoint<Bls12_381_Params> pt_from_blst(const blst_p1_affine &p) {
    AffinePoint<Bls12_381_Params> r;
    if (blst_p1_affine_is_inf(&p)) return AffinePoint<Bls12_381_Params>::infinity();
    r.x = fp381_from_blst(p.x);
    r.y = fp381_from_blst(p.y);
    r.is_inf = 0;
    return r;
}


static inline blst_p1_affine pt_to_blst_affine(const AffinePoint<Bls12_381_Params> &p) {
    blst_p1_affine r{};
    if (p.is_inf) return r;
    r.x = fp381_to_blst(p.x);
    r.y = fp381_to_blst(p.y);
    return r;
}


static size_t blst_window_size(size_t npoints) {
    size_t wbits = 0;
    for (size_t n = npoints; n >>= 1; wbits++) {}
    if (wbits > 13) return wbits - 4;
    if (wbits > 5)  return wbits - 3;
    return 4;
}


static void blst_msm_mt(blst_p1 *ret, const blst_p1_affine *pts, const uint8_t *scalars,
                        size_t npoints, int nthreads) {
    const blst_p1_affine *pt_arr[2] = { pts, nullptr };
    const byte *sc_arr[2] = { scalars, nullptr };
    if (nthreads <= 1) {
        size_t scratch_sz = blst_p1s_mult_pippenger_scratch_sizeof(npoints);
        std::vector<limb_t> scratch((scratch_sz + sizeof(limb_t) - 1) / sizeof(limb_t));
        blst_p1s_mult_pippenger(ret, pt_arr, npoints, sc_arr, 255, scratch.data());
        return;
    }
    size_t window = blst_window_size(npoints);
    size_t nwindows = (255 + window - 1) / window;
    std::vector<blst_p1> tiles(nwindows);
    #pragma omp parallel num_threads(nthreads)
    {
        size_t scratch_sz = blst_p1s_mult_pippenger_scratch_sizeof(npoints);
        std::vector<limb_t> scratch((scratch_sz + sizeof(limb_t) - 1) / sizeof(limb_t));
        #pragma omp for schedule(dynamic, 1)
        for (size_t w = 0; w < nwindows; ++w) {
            size_t bit0 = w * window;
            size_t wlen = (bit0 + window > 255) ? (255 - bit0) : window;
            blst_p1s_tile_pippenger(&tiles[w], pt_arr, npoints, sc_arr, 255, scratch.data(), bit0, wlen);
        }
    }
    blst_p1 acc = tiles[nwindows - 1];
    for (size_t w = nwindows - 1; w-- > 0;) {
        size_t bit0 = w * window;
        size_t wlen = (bit0 + window > 255) ? (255 - bit0) : window;
        for (size_t b = 0; b < wlen; ++b) blst_p1_double(&acc, &acc);
        blst_p1_add_or_double(&acc, &acc, &tiles[w]);
    }
    *ret = acc;
}


int main() {
    const size_t max_n = 1ULL << 20;
    const int max_threads = omp_get_max_threads();
    printf("==============================================================================================\n");
    printf("  ZK-IFMA52 v2 (GLV + 1024-Wide Batch Affine + Prefetch) vs Live Upstream supranational/blst\n");
    printf("  Hardware threads: %d (Sapphire Rapids AVX-512IFMA)\n", max_threads);
    printf("==============================================================================================\n");


    std::vector<blst_p1_affine> blst_pts(max_n);
    std::vector<AffinePoint<Bls12_381_Params>> ifma_pts(max_n);
    std::vector<uint8_t> scalars(max_n * 32);


    {
        blst_p1 gen = *blst_p1_generator();
        std::vector<blst_p1> jac(max_n);
        jac[0] = gen;
        for (size_t i = 1; i < max_n; ++i) {
            blst_p1_add_or_double(&jac[i], &jac[i - 1], &gen);
        }
        const blst_p1 *jac_ptrs[2] = { jac.data(), nullptr };
        blst_p1s_to_affine(blst_pts.data(), jac_ptrs, max_n);


        auto tc0 = std::chrono::steady_clock::now();
        #pragma omp parallel for schedule(static) num_threads(max_threads)
        for (size_t i = 0; i < max_n; ++i) {
            ifma_pts[i] = pt_from_blst(blst_pts[i]);
        }
        auto tc1 = std::chrono::steady_clock::now();
        double conv_ms = std::chrono::duration<double, std::milli>(tc1 - tc0).count();
        printf("[Info] One-time Montgomery conversion (2^20 blst_p1_affine -> Fp381, %dT): %.2f ms (%.1f ns/pt)\n",
               max_threads, conv_ms, (conv_ms * 1e6) / (double)max_n);


        uint64_t rng = 0x123456789abcdef0ULL;
        for (size_t i = 0; i < max_n; ++i) {
            for (int k = 0; k < 4; ++k) {
                uint64_t v = splitmix64(rng);
                if (k == 3) v &= ((1ULL << 62) - 1);
                std::memcpy(&scalars[i * 32 + k * 8], &v, 8);
            }
        }
    }


    // 1. BLS12-381 MSM Head-to-Head vs Live blst
    printf("\n[1] BLS12-381 G1 MSM: Live Upstream blst vs zk_ifma52 v2 (Standard & GLV)\n");
    printf("%-6s %-3s | %-10s %-10s | %-10s %-8s | %-10s %-8s | %-10s\n",
           "N", "Thr", "blst(ms)", "blst c/pt", "Std(ms)", "vs blst", "GLV(ms)", "vs blst", "Match");
    printf("----------------------------------------------------------------------------------------------\n");


    const size_t msm_sizes[] = { 1ULL << 14, 1ULL << 16, 1ULL << 18, 1ULL << 20 };
    for (size_t n : msm_sizes) {
        for (int nt : {1, max_threads}) {
            blst_p1 b_res{};
            auto tb0 = std::chrono::steady_clock::now();
            uint64_t cb0 = __rdtsc();
            blst_msm_mt(&b_res, blst_pts.data(), scalars.data(), n, nt);
            uint64_t cb1 = __rdtsc();
            auto tb1 = std::chrono::steady_clock::now();
            double b_ms = std::chrono::duration<double, std::milli>(tb1 - tb0).count();
            double b_cyc = (double)(cb1 - cb0) / (double)n;


            auto ts0 = std::chrono::steady_clock::now();
            auto s_jac = msm_pippenger_standard<Bls12_381_Params>(ifma_pts.data(), scalars.data(), n, nt);
            auto ts1 = std::chrono::steady_clock::now();
            double s_ms = std::chrono::duration<double, std::milli>(ts1 - ts0).count();


            auto tg0 = std::chrono::steady_clock::now();
            auto g_jac = msm_pippenger_glv<Bls12_381_Params>(ifma_pts.data(), scalars.data(), n, nt);
            auto tg1 = std::chrono::steady_clock::now();
            double g_ms = std::chrono::duration<double, std::milli>(tg1 - tg0).count();


            uint8_t b_comp[48], s_comp[48], g_comp[48];
            blst_p1_compress(b_comp, &b_res);
            blst_p1_affine s_aff = pt_to_blst_affine(s_jac.to_affine());
            blst_p1_affine_compress(s_comp, &s_aff);
            blst_p1_affine g_aff = pt_to_blst_affine(g_jac.to_affine());
            blst_p1_affine_compress(g_comp, &g_aff);


            bool ok_s = (std::memcmp(b_comp, s_comp, 48) == 0);
            bool ok_g = (std::memcmp(b_comp, g_comp, 48) == 0);


            printf("2^%-4d %-3d | %-10.2f %-10.1f | %-10.2f %6.2fx  | %-10.2f %6.2fx  | %s/%s\n",
                   __builtin_ctzll(n), nt, b_ms, b_cyc,
                   s_ms, b_ms / s_ms, g_ms, b_ms / g_ms,
                   ok_s ? "EXACT" : "FAIL", ok_g ? "EXACT" : "FAIL");
            fflush(stdout);
            if (!ok_s || !ok_g) return 1;
        }
    }


    // 2. BN254 G1 MSM Benchmark (5x52-bit IFMA-52: Standard vs GLV)
    printf("\n[2] BN254 G1 MSM (5x52-bit AVX-512IFMA-52: Standard vs GLV)\n");
    {
        AffinePoint<Bn254_Params> gen_bn;
        gen_bn.x = Fp254::one_mont();
        gen_bn.y = Fp254::add(Fp254::one_mont(), Fp254::one_mont());
        gen_bn.is_inf = 0;


        std::vector<AffinePoint<Bn254_Params>> bn_pts(max_n);
        bn_pts[0] = gen_bn;
        auto cur = JacobianPoint<Bn254_Params>::from_affine(gen_bn);
        const size_t base_k = 4096;
        for (size_t i = 1; i < base_k; ++i) {
            cur = JacobianPoint<Bn254_Params>::add_affine(cur, gen_bn);
            bn_pts[i] = cur.to_affine();
        }
        for (size_t i = base_k; i < max_n; ++i) bn_pts[i] = bn_pts[i % base_k];


        printf("%-6s %-3s | %-10s %-10s | %-10s %-10s | %-8s | %-6s\n",
               "N", "Thr", "Std(ms)", "Std c/pt", "GLV(ms)", "GLV c/pt", "GLV/Std", "Match");
        printf("--------------------------------------------------------------------------------\n");
        for (size_t n : msm_sizes) {
            for (int nt : {1, max_threads}) {
                auto t0 = std::chrono::steady_clock::now();
                uint64_t c0 = __rdtsc();
                auto rs = msm_pippenger_standard<Bn254_Params>(bn_pts.data(), scalars.data(), n, nt);
                uint64_t c1 = __rdtsc();
                auto t1 = std::chrono::steady_clock::now();
                double s_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
                double s_cyc = (double)(c1 - c0) / (double)n;


                auto tg0 = std::chrono::steady_clock::now();
                uint64_t cg0 = __rdtsc();
                auto rg = msm_pippenger_glv<Bn254_Params>(bn_pts.data(), scalars.data(), n, nt);
                uint64_t cg1 = __rdtsc();
                auto tg1 = std::chrono::steady_clock::now();
                double g_ms = std::chrono::duration<double, std::milli>(tg1 - tg0).count();
                double g_cyc = (double)(cg1 - cg0) / (double)n;


                auto as = rs.to_affine();
                auto ag = rg.to_affine();
                bool ok = (as.is_inf == ag.is_inf) && (as.is_inf || (as.x == ag.x && as.y == ag.y));
                printf("2^%-4d %-3d | %-10.2f %-10.1f | %-10.2f %-10.1f | %6.2fx  | %s\n",
                       __builtin_ctzll(n), nt, s_ms, s_cyc, g_ms, g_cyc, s_ms / g_ms,
                       ok ? "EXACT" : "FAIL!");
                fflush(stdout);
                if (!ok) return 1;
            }
        }
    }


    // 3. Goldilocks NTT Benchmark (vs Local Scalar Cooley-Tukey Ref — NOT Plonky3; rustc/cargo unavailable on VM)
    printf("\n[3] Goldilocks (p = 2^64 - 2^32 + 1) NTT: Local Scalar Ref (NOT Plonky3) vs 4-Step AVX-512\n");
    printf("%-6s %-3s | %-10s %-10s | %-10s %-10s | %-8s | %-6s\n",
           "N", "Thr", "Ref(ms)", "Ref ns/el", "AVX512(ms)", "AVX ns/el", "Speedup", "Match");
    printf("--------------------------------------------------------------------------------\n");


    const size_t ntt_sizes[] = { 1ULL << 16, 1ULL << 18, 1ULL << 20, 1ULL << 22 };
    for (size_t n : ntt_sizes) {
        std::vector<uint64_t> orig(n);
        uint64_t rng = 0xdeadbeefcafe0000ULL ^ n;
        for (size_t i = 0; i < n; ++i) orig[i] = splitmix64(rng) % goldilocks::P;


        std::vector<uint64_t> ref = orig;
        auto tr0 = std::chrono::steady_clock::now();
        goldilocks::ntt_scalar_ref(ref.data(), n, false);
        auto tr1 = std::chrono::steady_clock::now();
        double ref_ms = std::chrono::duration<double, std::milli>(tr1 - tr0).count();


        goldilocks::FourStepNttPlan plan;
        plan.init(n, false);


        for (int nt : {1, max_threads}) {
            std::vector<uint64_t> out = orig;
            plan.exec(out.data(), nt);
            out = orig;


            auto ta0 = std::chrono::steady_clock::now();
            plan.exec(out.data(), nt);
            auto ta1 = std::chrono::steady_clock::now();
            double avx_ms = std::chrono::duration<double, std::milli>(ta1 - ta0).count();


            bool exact = (out == ref);
            printf("2^%-4d %-3d | %-10.2f %-10.2f | %-10.2f %-10.2f | %6.2fx  | %s\n",
                   __builtin_ctzll(n), nt, ref_ms, (ref_ms * 1e6) / n,
                   avx_ms, (avx_ms * 1e6) / n, ref_ms / avx_ms,
                   exact ? "EXACT" : "FAIL!");
            fflush(stdout);
            if (!exact) return 1;
        }
    }


    return 0;
}