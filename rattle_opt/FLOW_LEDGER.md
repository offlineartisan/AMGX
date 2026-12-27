# Flow Ledger — NVIDIA/AMGX (`checkSymmetry`)

## Environment & Baseline
- Base commit: `upstream/main` `91a8413`
- License: `BSD-3-Clause` (root `LICENSES/BSD-3-Clause.txt` + `src/matrix_analysis.cu` + `include/matrix_analysis.h`)
- CPU: AMD Ryzen 9 7900X3D 12-Core Processor (x86-64 Linux)
- GPU: NVIDIA GeForce RTX 2080 Ti (`sm_75`, 11 GiB)
- Compilers: `nvcc` 13.5.37 (`sm_75`, C++17), `g++` 16.2.1

## Pre-existing Defects Noted (out of scope for this perf PR per `BACKPORT.md` §3)
- `src/matrix_analysis.cu:262-269`: inverted verbose diagnostic print (`if (symmetric)` prints `"non-symmetric"`, `else` prints `"symmetric"`), and device path falls through when `!structuralSymmetric`.
- `src/matrix_analysis.cu:161,233`: block-matrix comparison omits block transpose and skips diagonal blocks (`i == j`).

## Rattle Proofs (`rattle_opt/`, `#![total]`, `proved = True`, 0 axioms, 0 `unsafe`)
- Reused `@rattle_dsp_proofs//dsp_core`: `valid_csr`, `u32_at` (`Rattle.dsp_core.specs.Csr`).
- `dup_scan.py --min 2 --extra rattle_opt`: **0** duplicates of `dsp_core`.
- Proved crates:
  - `//base:amgx_base`: `find_col_linear`, `csr_struct_sym_base` — PASSED (`bazel test --nocache_test_results`, 0 axioms).
  - `//opt:amgx_opt`: `find_col_bsearch`, `csr_struct_sym_opt` (O(nnz) two-pointer sorted-cursor algorithm) — PASSED (`bazel test --nocache_test_results`, 0 axioms).
  - `//:amgx_bridge` + `//:libamgx_rattle.so`: exported C ABI `amgx_rattle_csr_struct_sym_base`, `amgx_rattle_csr_struct_sym_opt` — built cleanly (2 `ud2` only in cold `_overflow`/`_panic` stubs, 0 in hot loops).
- Rattle planted-bug check: flipped `if c != i {` -> `if c == i {` in `opt/src/lib.rt` -> `bazel test //opt:amgx_opt_test` exited `1` (3 errors). Restored -> PASSED.

## Native Backport Design (`perf/fast-check-symmetry`)
- Target: `src/matrix_analysis.cu` (`MatrixAnalysis<T_Config>::checkSymmetry`, host path).
- One-pass hybrid sorted-cursor fast path:
  - Row-0 pre-check avoids allocating `cursor` on early structural failure.
  - Maintains `cursor[j]` starting at `row_offsets[j]`, verifying strict ascending column order (`j > prev`) on the fly (no separate prescan pass).
  - Fast-path `O(1)` lookup on `col_indices[cursor[j]] == i` (skipping diagonal `col_indices[cur] == j` once).
  - On miss, checks row `j` for `i`: returns immediately if absent; otherwise switches to exact linear-scan fallback (preserving exact behavior for unsorted rows and duplicate columns).
  - Compares values only once per off-diagonal pair (`j > i`), stops comparing once `!symmetric`, and specializes scalar (`blocksize == 1`) path.
  - Adds bounds guard `j < 0 || j >= num_rows` to prevent out-of-bounds read on `row_offsets[j]`.

## Pinned CPU-0 Benchmarks (`taskset -c 0`, AMD Ryzen 9 7900X3D, `g++ -O3 -std=c++17`)
### Hybrid backport (`check_sym_hybrid`) vs unmodified upstream host path (`check_sym_upstream`)
- Rounds: 25 (<=40k rows), 21 (>40k rows / band), after 5 warmup iterations.

| Workload | Rows | NNZ | Upstream (µs) | Hybrid (µs) | Speedup |
|---|---:|---:|---:|---:|---:|
| `poisson2d_5pt_200x200` | 40,000 | 199,200 | 598.9 | 551.7 | 1.09× |
| `poisson3d_27pt_32x32x32` | 32,768 | 830,584 | 6,026.7 | 2,395.3 | 2.52× |
| `poisson3d_27pt_50x50x50` | 125,000 | 3,241,792 | 16,404.0 | 5,787.8 | 2.83× |
| `poisson3d_27pt_50_val_asym_last` | 125,000 | 3,241,792 | 15,847.1 | 5,549.5 | 2.86× |
| `poisson3d_27pt_50_struct_asym_last` | 125,000 | 3,241,785 | 15,364.0 | 5,151.7 | 2.98× |
| `poisson3d_27pt_50_struct_asym_row0` | 125,000 | 3,241,785 | 0.1 | 9.2 | 0.01× |
| `band_n20000_deg129` | 20,000 | 2,575,840 | 46,624.0 | 4,820.1 | 9.67× |
| `band_n20000_deg129_val_asym_row0` | 20,000 | 2,575,840 | 46,842.7 | 3,731.2 | 12.55× |

Note: `poisson3d_27pt_50_struct_asym_row0` drops row 0's off-diagonal entries, so row 0 has only its diagonal and fails on row 1 after allocating `cursor` (~9 µs).

### Separate Rattle FFI structural-only comparison (`libamgx_rattle.so`, no value checks)
| Workload | `rattle_base` (µs) | `rattle_opt` (µs) | Speedup |
|---|---:|---:|---:|
| `poisson2d_5pt_200x200` | 404.5 | 143.0 | 2.83× |
| `poisson3d_27pt_32x32x32` | 13,564.1 | 647.6 | 20.94× |
| `poisson3d_27pt_50x50x50` | 70,097.5 | 10,653.4 | 6.58× |
| `band_n20000_deg129` | 150,032.0 | 15,710.5 | 9.55× |

## Verification Matrix
- Parity: 100% match across edge cases (`empty_0x0`, `one_1x1`, `sym_4x4`, `struct_sym_val_asym_4x4`, `unsorted_sym_row0`, `unsorted_sym_row2`, `asym_4x4`, `unsorted_hidden_asym`, `dup_col_2x2`, `empty_interior_row`, `block_2x2_match`, `block_2x2_diff`) + 200 randomized sparse matrices (sorted & unsorted) + all 8 large workloads + direct FFI parity vs `libamgx_rattle.so` on sorted cases.
- ASan + UBSan (`-O1 -g -fsanitize=address,undefined`): 0 errors, 0 leaks, 0 UB across all parity tests and all 8 workloads.
- Native planted-bug checks: `val_check_off` caught (`exit=1`, `PARITY FAIL [struct_sym_val_asym_4x4]`).
- Build check: pending on topic branch `perf/fast-check-symmetry`.
