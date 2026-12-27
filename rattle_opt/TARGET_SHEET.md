# Target Sheet — NVIDIA/AMGX

- **Upstream repo:** `https://github.com/NVIDIA/AMGX`
- **Base branch:** `main` (commit `91a8413`)
- **Scratchpad checkout:** `/home/offlineartisan/code/rattle-scratchpad/AMGX`
- **Local proof branch:** `rattle-opt`
- **Effective license:** `BSD-3-Clause` (`LICENSES/BSD-3-Clause.txt`; `src/matrix_analysis.cu` and `include/matrix_analysis.h` both carry `SPDX-License-Identifier: BSD-3-Clause`; `NOTICES` covers third-party Apache-2.0 Cusb)
- **CLA / DCO / AI policy:** No `CONTRIBUTING.md`, `AGENTS.md`, `CLAUDE.md`, or `.github/PULL_REQUEST_TEMPLATE*` in repo. No AI ban or DCO requirement found.
- **Line endings:** `src/matrix_analysis.cu` and `include/matrix_analysis.h` use CRLF (`\r\n`) — preserve CRLF on touched lines to avoid noisy diffs.
- **Open PRs checked (16):** #308, #312, #370, #372, #375, #378, #382, #386, #387, #388, #394, #397, #399, #400, #401, #402 — none touch `src/matrix_analysis.cu` or `include/matrix_analysis.h`.

## Target Function & Callers

- **File:** `src/matrix_analysis.cu:106-272`
- **Symbol:** `MatrixAnalysis<T_Config>::checkSymmetry(bool &structuralSymmetric, bool &symmetric, bool &verbose)`
- **Shipped callers:**
  1. `AMGX_matrix_check_symmetry` C API (`src/amgx_c.cu:5253-5304`, line 5287) — dispatched for all host and device modes (`AMGX_FORALL_BUILDS`, `AMGX_FORCOMPLEX_BUILDS`)
  2. `src/tests/matrix_coloring_test.cu:343` — constructs `MatrixAnalysis<TConfig_h>(&A_h, &b_h)` (host path) even when testing device matrices (`AMGX_mode_dDDI`)
- **Numerical contract:** **Regime B** (exact structural boolean and exact `|a - b| > eps` comparison with `eps = 1e-12` for double/other, `eps = 1e-7` for float; no floating-point arithmetic reordering, no FMA contraction difference since only subtraction + abs + compare).
- **Pre-existing defects noted (out of scope for this perf PR per `BACKPORT.md` §3):**
  - `src/matrix_analysis.cu:262-269`: inverted verbose diagnostic print (`if (symmetric)` prints `"non-symmetric"`, `else` prints `"symmetric"`), and device path falls through when `!structuralSymmetric`.
  - `src/matrix_analysis.cu:161,233`: block matrices (`bx > 1 || by > 1`) compare `values[jj*bs + m]` vs `values[kk*bs + m]` without transposing the block index, and skip diagonal blocks (`i == j`).

## Execution Targets & Environment

- **Host CPU:** AMD Ryzen 9 7900X3D 12-Core Processor (x86-64 Linux)
- **GPU:** NVIDIA GeForce RTX 2080 Ti (sm_75, 11 GiB)
- **Compilers:** CUDA `nvcc` 13.5.37 (`sm_75`, C++17), GCC 16.2.1
- **Build command:** `cmake -S . -B build-base -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=75 -DCMAKE_NO_MPI=ON`
- **Verification matrix:**
  - Exact parity against unmodified `upstream/main` host `checkSymmetry` across scalar/block, float/double/complex, symmetric/structurally-symmetric/asymmetric, sorted/unsorted, duplicate-column, empty-row, diagonal-only, 1x1, 0x0, and large stencil matrices
  - ASan + UBSan (`-fsanitize=address,undefined`) on standalone C++ driver
  - `-fstack-usage` frame comparison
  - Native planted-bug checks
  - Pinned CPU-0 interleaved benchmark (`taskset -c 0`, >= 20 rounds after warmup)
  - Separate Rattle `#![total]`, `proved = True`, 0-axiom proof in `rattle_opt/` reusing `@rattle_dsp_proofs//dsp_core` (`valid_csr`, `u32_at`)
