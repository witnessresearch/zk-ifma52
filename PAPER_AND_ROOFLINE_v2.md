# ZK-IFMA52 v2: Zero-Trust Audit, Roofline Analysis & Live Benchmarks on Intel Sapphire Rapids

## 1\. Executive Summary & Zero-Trust Audit Findings

`zk_ifma52.hpp` is a zero-dependency C++20 header-only AVX-512IFMA (`vpmadd52luq` / `vpmadd52huq`) finite-field, elliptic-curve Multi-Scalar Multiplication (MSM), and Goldilocks (\$p \= 2^{64} \- 2^{32} \+ 1\$) Number Theoretic Transform (NTT) accelerator built and audited on an **Intel Xeon Platinum 8481C (Sapphire Rapids)** Cloud VM (`2` physical cores, L1d `48 KiB`, L2 `2 MiB`, L3 `105 MiB`, `g++ 12.2.0 -O3 -march=native`).

### Zero-Trust Audit Compliance

1. **Live Upstream `supranational/blst` Baseline (No Toy Baselines for BLS12-381)**:  
   - Compiled live upstream `supranational/blst` (commit `b14d398`) natively with `CFLAGS="-O3 -march=native" ./build.sh` (`x86_64` ADX/MULX assembly).  
   - Every BLS12-381 MSM run is verified **100% bit-exact** via `blst_p1_compress` against live `blst_p1s_mult_pippenger` / `blst_p1s_tile_pippenger`.  
2. **Honest Toolchain Disclosure (`arkworks` / `Plonky3`)**:  
   - `rustc` and `cargo` are not installed on the Cloud VM (and were not installed per safety policy).  
   - Therefore, **Goldilocks NTT speedups are measured strictly against a local scalar Cooley-Tukey reference** (`goldilocks::ntt_scalar_ref`), **NOT** against `Plonky3`. BN254 MSM numbers are reported directly (Standard vs. GLV, cross-checked bit-exact against each other and Python exact EC arithmetic), **NOT** against `arkworks-rs`.  
3. **One-Time Montgomery Conversion Cost Disclosed**:  
   - Converting \$2^{20}\$ `blst_p1_affine` points (\$R\_{\\text{blst}} \= 2^{384} \\bmod p\$) to `Fp381` 8x52-bit Montgomery form (\$R \= 2^{416} \\bmod p\$) takes **1,199.19 ms** (`1,143.6 ns/pt`, 2T). Even including this one-time conversion, \$2^{20}\$ 2T MSM is `12.49 + 1.20 = 13.69 s` vs. `blst` `33.86 s` (**2.47x end-to-end**, **2.71x** on native SRS points).  
4. **Deferred-Queue Collision Bug Discovered & Fixed During Audit**:  
   - During the GLV window sweep, partial top windows (e.g., 128-bit GLV with \$c=15\$ leaving an 8-bit top window of 128 buckets) caused an \$O(N^2/128)\$ deferred-queue cliff (`69.84 s` at \$N=2^{18}\$) because the \$O(M)\$ pairwise 1,024-wide batch-affine tree reduction only triggered at `resolved < 32`.  
   - Broadening the trigger to `resolved < 32 || (deferred.size() >= 256 && resolved * 4 < deferred.size())` eliminated the cliff (**9.7x fix**: `69.84 s -> 7.21 s`).

---

## 2\. Microarchitectural Engine (v2 Upgrades)

- **Radix-\$2^{52}\$ AVX-512IFMA Representation**:  
  - **BLS12-381** (381-bit): `8 x 52 = 416` bits (35 bits of lazy headroom), vectorized 8-wide in `__m512i`.  
  - **BN254** (254-bit): `5 x 52 = 260` bits (6 bits of lazy headroom), vectorized 8-wide in `__m512i`.  
  - `Fp381x8::mul_out` executes **264 `vpmadd52` instructions** with zero carry-flag (`adc`/`adcx`/`adox`) serialization.  
- **1,024-Wide 2-Chain Interleaved AVX-512 Batch Affine Addition (`BatchAffineAdder<Params, 128>`)**:  
  - Replaces 12M+4S Jacobian mixed additions with 1I+2M+1S affine additions amortized across **1,024 bucket updates** per single Binary Extended GCD modular inversion.  
  - Interleaves even/odd vector chains in forward & backward Montgomery sweeps to hide `vpmadd52` 4-cycle latency and saturate Sapphire Rapids Port 0 \+ Port 5\.  
  - Uses branchless SIMD negation (`Fpx8::cond_neg`) and explicit `_mm_prefetch` 16 buckets ahead.  
- **GLV Endomorphism Decomposition (`msm_pippenger_glv`)**:  
  - **BLS12-381**: \$\\phi(x, y) \= (\\beta^2 x, y) \= (-u^2)P\$ with Barrett division by \$u^2\$ yielding \$k\_1, k\_2 \\in \[0, u^2 \- 1\] \< 2^{127.43}\$.  
  - **BN254**: \$\\phi(x, y) \= (\\beta x, y) \= \\lambda P\$ with Babai rounding yielding \$\|k\_1\|, \|k\_2\| \< 2^{127}\$.  
  - **Roofline Crossover**: At \$N \\le 2^{14}\$, GLV halves Pippenger's bucket-reduction cost while \$2N\$ points fit in L3 (`105 MiB`), boosting BLS12-381 1T speedup from **1.97x \-\> 2.55x** vs. `blst` (+29% over Standard). At \$N \\ge 2^{18}\$, materializing \$2N\$ points (`285 MiB` at \$2^{20}\$) exceeds L3, so Standard 255-bit Pippenger wins (**2.56x** 1T at \$2^{18}\$, **2.71x** 2T at \$2^{20}\$).

---

## 3\. Live Benchmarks on Sapphire Rapids (`2` Cores, `-O3 -march=native`)

### \[1\] BLS12-381 G1 MSM: Live Upstream `supranational/blst` vs. `zk_ifma52` v2

| \$N\$ | Threads | `blst` (ms) | `blst` rdtsc cyc/pt | `zk_ifma52` Std (ms) | Std vs `blst` | `zk_ifma52` GLV (ms) | GLV vs `blst` | Bit-Exact |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| \$2^{14}\$ | 1 | 1,484.06 | 199,275.8 | 751.70 | 1.97x | **582.74** | **2.55x** | EXACT / EXACT |
| \$2^{14}\$ | 2 | 699.11 | 93,873.9 | 428.17 | 1.63x | **385.21** | **1.81x** | EXACT / EXACT |
| \$2^{16}\$ | 1 | 4,132.36 | 138,720.5 | **1,735.21** | **2.38x** | 1,736.95 | 2.38x | EXACT / EXACT |
| \$2^{16}\$ | 2 | 2,149.99 | 72,173.6 | **995.11** | **2.16x** | 1,157.92 | 1.86x | EXACT / EXACT |
| \$2^{18}\$ | 1 | 15,012.20 | 125,987.4 | **5,864.22** | **2.56x** | 7,045.40 | 2.13x | EXACT / EXACT |
| \$2^{18}\$ | 2 | 8,242.03 | 69,169.8 | **3,657.49** | **2.25x** | 5,129.76 | 1.61x | EXACT / EXACT |
| \$2^{20}\$ | 1 | 52,410.21 | 109,961.0 | **26,785.91** | **1.96x** | 33,486.79 | 1.57x | EXACT / EXACT |
| \$2^{20}\$ | 2 | 33,858.29 | 71,037.5 | **12,490.25** | **2.71x** | 21,514.65 | 1.57x | EXACT / EXACT |

### \[2\] BN254 G1 MSM (5x52-bit AVX-512IFMA-52: Standard vs. GLV)

| \$N\$ | Threads | Std (ms) | Std rdtsc cyc/pt | GLV (ms) | GLV rdtsc cyc/pt | GLV / Std | Match |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| \$2^{14}\$ | 1 | 499.14 | 67,023.4 | **447.84** | 60,135.1 | **1.11x** | EXACT |
| \$2^{14}\$ | 2 | 270.32 | 36,297.6 | **237.98** | 31,955.1 | **1.14x** | EXACT |
| \$2^{16}\$ | 1 | **1,250.61** | 41,982.2 | 1,300.15 | 43,645.1 | 0.96x | EXACT |
| \$2^{16}\$ | 2 | **790.13** | 26,524.2 | 793.91 | 26,651.1 | 1.00x | EXACT |
| \$2^{18}\$ | 1 | **4,519.72** | 37,931.0 | 7,543.49 | 63,307.5 | 0.60x | EXACT |
| \$2^{18}\$ | 2 | **2,384.70** | 20,013.2 | 3,002.40 | 25,197.1 | 0.79x | EXACT |
| \$2^{20}\$ | 1 | **16,803.44** | 35,255.0 | 24,083.01 | 50,528.2 | 0.70x | EXACT |
| \$2^{20}\$ | 2 | **9,093.75** | 19,079.4 | 15,451.23 | 32,418.0 | 0.59x | EXACT |

### \[3\] Goldilocks (\$p \= 2^{64} \- 2^{32} \+ 1\$) NTT (vs. Local Scalar Ref — NOT `Plonky3`)

| \$N\$ | Threads | Local Scalar Ref (ms) | 4-Step AVX-512 (ms) | AVX-512 ns/el | vs. Local Ref | Match |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| \$2^{16}\$ | 1 | 85.89 | 45.34 | 691.87 | 1.89x | EXACT |
| \$2^{16}\$ | 2 | 85.89 | 21.40 | 326.55 | 4.01x | EXACT |
| \$2^{18}\$ | 1 | 480.21 | 152.43 | 581.47 | 3.15x | EXACT |
| \$2^{18}\$ | 2 | 480.21 | 127.77 | 487.40 | 3.76x | EXACT |
| \$2^{20}\$ | 1 | 2,150.65 | 611.62 | 583.29 | 3.52x | EXACT |
| \$2^{20}\$ | 2 | 2,150.65 | 389.00 | 370.98 | 5.53x | EXACT |
| \$2^{22}\$ | 1 | 10,332.56 | 2,707.99 | 645.63 | 3.82x | EXACT |
| \$2^{22}\$ | 2 | 10,332.56 | 1,700.97 | 405.54 | 6.07x | EXACT |

---

## 4\. Hardware PMU Silicon-Roof Analysis (`perf_event_open`, User-Space Core Cycles)

Because `/usr/bin/perf` lacked `libopencsd_c_api.so.1` on the VM, hardware PMU counters were measured directly via Linux `perf_event_open(2)` (`exclude_kernel=1, exclude_hv=1`), separating true user-space core cycles from hypervisor time-slicing:

| Kernel | User Core Cycles | Instructions | IPC | LLC Cache Misses | L1D Load Misses | Silicon-Roof Utilization |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| `Fp381x8::mul_out` (4-chain ILP, 32M `Fp381` muls) | 820,088,835 (**25.63 cyc/mul**) | 1,569,002,036 | **1.913** | 14,962 / 28,682 | 13,158 | **1.288 `vpmadd52`/cyc (64.4% of 2.0/cyc Port-0/5 roof)** |
| Full BLS12-381 \$N=2^{18}\$ MSM (1T, Standard) | 2,530,097,153 (**9,651.6 core cyc/pt**) | 4,022,635,783 | **1.590** | 22,483,904 / 27,737,441 (81.06%) | 39,943,166 (\~152/pt) | High sustained IPC across random bucket scatter \+ batch affine inversion |

---

## 5\. Exhaustive Cryptographic & Sanitizer Verification Summary

Executed `python3 verify_exhaustive.py` with `-Wall -Wextra -Werror` and `-fsanitize=address,undefined`:

- **21,440 Python exact boundary \+ random field checks** (10,720 BLS12-381 \+ 10,720 BN254 across `0`, `1`, `p-1`, `p-2`, `2^52-1` limb boundaries, `mul`, `sqr`, `add`, `sub`, `inv`): **PASSED**.  
- **3,000,000 random field ops stress test** (1M BLS12-381 \+ 1M BN254 \+ 1M Goldilocks): **PASSED (0 discrepancies)**.  
- **All 7 adversarial EC/MSM torture suites per curve (1T & 2T)** — \$\\mathcal{O}\$, \$P+P\$ batch doubling collisions, \$P+(-P)=\\mathcal{O}\$ inversion-of-zero trap, scalars \$0, 1, r-1\$, hot-bucket collision storm, random MSM vs. Python exact EC: **PASSED**.  
- **Goldilocks AVX-512 4-Step NTT & INTT** (\$2^{10}, 2^{12}, 2^{14}\$) vs. Python exact NTT: **PASSED**.  
- **ASan \+ UBSan (`-Wall -Wextra -Werror -fsanitize=address,undefined`)**: **0 warnings, 0 UB, 0 OOB**.