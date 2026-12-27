#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <random>
#include <vector>

#ifdef USE_RATTLE_FFI
#include "amgx_rattle.h"
#endif

struct CsrMat {
    int num_rows = 0;
    int num_cols = 0;
    int bx = 1;
    int by = 1;
    std::vector<int> row_offsets;
    std::vector<int> col_indices;
    std::vector<double> values;
};

static inline double now_ns() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1e9 + ts.tv_nsec;
}

// Verbatim mirror of unmodified upstream src/matrix_analysis.cu:183-259 (host path, double).
static void check_sym_upstream(const CsrMat &A, bool &structuralSymmetric, bool &symmetric) {
    structuralSymmetric = true;
    symmetric = true;
    const double eps = 1e-12;
    const int bx = A.bx;
    const int by = A.by;
    const int blocksize = bx * by;

    for (int i = 0; i < A.num_rows; i++) {
        for (int jj = A.row_offsets[i]; jj < A.row_offsets[i + 1]; jj++) {
            int j = A.col_indices[jj];
            if (i == j) { continue; }
            bool found_on_row = false;
            for (int kk = A.row_offsets[j]; kk < A.row_offsets[j + 1]; kk++) {
                int k = A.col_indices[kk];
                if (k == i) {
                    found_on_row = true;
                    for (int m = 0; m < bx * by; m++) {
                        if (std::abs(A.values[jj * blocksize + m] - A.values[kk * blocksize + m]) > eps) {
                            symmetric = false;
                        }
                    }
                    break;
                }
            }
            if (!found_on_row) {
                structuralSymmetric = false;
                symmetric = false;
            }
        }
        if (!structuralSymmetric) {
            return;
        }
    }
}

static void check_sym_fallback(const CsrMat &A, bool &structuralSymmetric, bool &symmetric) {
    structuralSymmetric = true;
    symmetric = true;
    const double eps = 1e-12;
    const int num_rows = A.num_rows;
    const int blocksize = A.bx * A.by;
    const int *row_offsets = A.row_offsets.data();
    const int *col_indices = A.col_indices.data();
    const double *values = A.values.data();

    for (int i = 0; i < num_rows; i++) {
        const int row_end = row_offsets[i + 1];
        for (int jj = row_offsets[i]; jj < row_end; jj++) {
            const int j = col_indices[jj];
            if (i == j) { continue; }
            if (j < 0 || j >= num_rows) {
                structuralSymmetric = false;
                symmetric = false;
                return;
            }
            bool found_on_row = false;
            const int j_end = row_offsets[j + 1];
            for (int kk = row_offsets[j]; kk < j_end; kk++) {
                if (col_indices[kk] == i) {
                    found_on_row = true;
                    if (symmetric) {
                        const int j_base = jj * blocksize;
                        const int k_base = kk * blocksize;
                        for (int m = 0; m < blocksize; m++) {
                            if (std::abs(values[j_base + m] - values[k_base + m]) > eps) {
                                symmetric = false;
                                break;
                            }
                        }
                    }
                    break;
                }
            }
            if (!found_on_row) {
                structuralSymmetric = false;
                symmetric = false;
                return;
            }
        }
    }
}

// Mirrors the native backport in src/matrix_analysis.cu (host path).
static void check_sym_hybrid(const CsrMat &A, bool &structuralSymmetric, bool &symmetric) {
    structuralSymmetric = true;
    symmetric = true;
    const int num_rows = A.num_rows;
    if (num_rows <= 0) { return; }

    const double eps = 1e-12;
    const int blocksize = A.bx * A.by;
    const int *row_offsets = A.row_offsets.data();
    const int *col_indices = A.col_indices.data();
    const double *values = A.values.data();

    // Check row 0 before allocating cursor so early mismatches avoid allocation.
    const int r0_end = row_offsets[1];
    for (int jj = row_offsets[0]; jj < r0_end; jj++) {
        const int j = col_indices[jj];
        if (j == 0) { continue; }
        if (j < 0 || j >= num_rows) {
            structuralSymmetric = false;
            symmetric = false;
            return;
        }
        bool found = false;
        const int j_end = row_offsets[j + 1];
        for (int kk = row_offsets[j]; kk < j_end; kk++) {
            if (col_indices[kk] == 0) { found = true; break; }
        }
        if (!found) {
            structuralSymmetric = false;
            symmetric = false;
            return;
        }
    }

    std::vector<int> cursor(row_offsets, row_offsets + num_rows);
    for (int i = 0; i < num_rows; i++) {
        const int row_end = row_offsets[i + 1];
        int prev = -1;
        for (int jj = row_offsets[i]; jj < row_end; jj++) {
            const int j = col_indices[jj];
            if (j < 0 || j >= num_rows) {
                structuralSymmetric = false;
                symmetric = false;
                return;
            }
            if (j <= prev) {
                check_sym_fallback(A, structuralSymmetric, symmetric);
                return;
            }
            prev = j;
            if (i == j) { continue; }

            int cur = cursor[j];
            const int j_end = row_offsets[j + 1];
            if (cur < j_end && col_indices[cur] == j) { cur++; }
            if (cur >= j_end || col_indices[cur] != i) {
                bool found = false;
                for (int kk = row_offsets[j]; kk < j_end; kk++) {
                    if (col_indices[kk] == i) { found = true; break; }
                }
                if (!found) {
                    structuralSymmetric = false;
                    symmetric = false;
                    return;
                }
                check_sym_fallback(A, structuralSymmetric, symmetric);
                return;
            }
            cursor[j] = cur + 1;

            if (symmetric && j > i) {
                if (blocksize == 1) {
                    if (std::abs(values[jj] - values[cur]) > eps) {
                        symmetric = false;
                    }
                } else {
                    const int j_base = jj * blocksize;
                    const int k_base = cur * blocksize;
                    for (int m = 0; m < blocksize; m++) {
                        if (std::abs(values[j_base + m] - values[k_base + m]) > eps) {
                            symmetric = false;
                            break;
                        }
                    }
                }
            }
        }
    }
}

static CsrMat make_poisson2d_5pt(int n) {
    CsrMat A;
    A.num_rows = n * n;
    A.num_cols = A.num_rows;
    A.row_offsets.push_back(0);
    for (int y = 0; y < n; y++) {
        for (int x = 0; x < n; x++) {
            int row = y * n + x;
            if (y > 0) { A.col_indices.push_back(row - n); A.values.push_back(-1.0); }
            if (x > 0) { A.col_indices.push_back(row - 1); A.values.push_back(-1.0); }
            A.col_indices.push_back(row); A.values.push_back(4.0);
            if (x + 1 < n) { A.col_indices.push_back(row + 1); A.values.push_back(-1.0); }
            if (y + 1 < n) { A.col_indices.push_back(row + n); A.values.push_back(-1.0); }
            A.row_offsets.push_back(static_cast<int>(A.col_indices.size()));
        }
    }
    return A;
}

static CsrMat make_poisson3d_27pt(int n, bool sym_values = true, bool drop_last_edge = false, bool drop_row0 = false) {
    CsrMat A;
    A.num_rows = n * n * n;
    A.num_cols = A.num_rows;
    A.row_offsets.reserve(A.num_rows + 1);
    A.row_offsets.push_back(0);
    for (int z = 0; z < n; z++) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {
                int row = (z * n + y) * n + x;
                for (int dz = -1; dz <= 1; dz++) {
                    int nz = z + dz;
                    if (nz < 0 || nz >= n) continue;
                    for (int dy = -1; dy <= 1; dy++) {
                        int ny = y + dy;
                        if (ny < 0 || ny >= n) continue;
                        for (int dx = -1; dx <= 1; dx++) {
                            int nx = x + dx;
                            if (nx < 0 || nx >= n) continue;
                            int col = (nz * n + ny) * n + nx;
                            if (drop_last_edge && row == A.num_rows - 1 && col != row) continue;
                            if (drop_row0 && row == 0 && col != row) continue;
                            A.col_indices.push_back(col);
                            double v = (row == col) ? 26.0 : -1.0;
                            if (!sym_values && row == A.num_rows - 1 && col != row) v = -2.0;
                            A.values.push_back(v);
                        }
                    }
                }
                A.row_offsets.push_back(static_cast<int>(A.col_indices.size()));
            }
        }
    }
    return A;
}

static CsrMat make_dense_band(int n, int half_bw, bool sym_values = true) {
    CsrMat A;
    A.num_rows = n;
    A.num_cols = n;
    A.row_offsets.reserve(n + 1);
    A.row_offsets.push_back(0);
    for (int i = 0; i < n; i++) {
        int lo = std::max(0, i - half_bw);
        int hi = std::min(n - 1, i + half_bw);
        for (int j = lo; j <= hi; j++) {
            A.col_indices.push_back(j);
            double v = (i == j) ? (2.0 * half_bw + 1.0) : -1.0;
            if (!sym_values && i == 0 && j == 1) v = -1.5;
            A.values.push_back(v);
        }
        A.row_offsets.push_back(static_cast<int>(A.col_indices.size()));
    }
    return A;
}

static double median(std::vector<double> &v) {
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static void assert_parity(const char *name, const CsrMat &A, bool check_rattle) {
    bool su = false, vu = false, sh = false, vh = false;
    check_sym_upstream(A, su, vu);
    check_sym_hybrid(A, sh, vh);
    if (su != sh || vu != vh) {
        fprintf(stderr, "PARITY FAIL [%s]: up=(%d,%d) hyb=(%d,%d)\n", name, su, vu, sh, vh);
        exit(1);
    }
#ifdef USE_RATTLE_FFI
    if (check_rattle) {
        std::vector<uint32_t> ro(A.row_offsets.begin(), A.row_offsets.end());
        std::vector<uint32_t> ci(A.col_indices.begin(), A.col_indices.end());
        std::vector<uint32_t> cur(A.num_rows > 0 ? A.num_rows : 1, 0);
        uint32_t rb = amgx_rattle_csr_struct_sym_base(
            ro.data(), ro.size(), ci.data(), ci.size(), static_cast<size_t>(A.num_rows));
        uint32_t rO = amgx_rattle_csr_struct_sym_opt(
            ro.data(), ro.size(), ci.data(), ci.size(), static_cast<size_t>(A.num_rows),
            cur.data(), cur.size());
        if ((rb != 0) != su || (rO != 0) != su) {
            fprintf(stderr, "RATTLE FFI PARITY FAIL [%s]: up=%d rb=%u rO=%u\n", name, su, rb, rO);
            exit(1);
        }
    }
#else
    (void)check_rattle;
#endif
}

int main() {
    // Edge cases
    {
        CsrMat empty; empty.num_rows = 0; empty.num_cols = 0; empty.row_offsets = {0};
        assert_parity("empty_0x0", empty, true);

        CsrMat one; one.num_rows = 1; one.num_cols = 1;
        one.row_offsets = {0, 1}; one.col_indices = {0}; one.values = {5.0};
        assert_parity("one_1x1", one, true);

        CsrMat s4; s4.num_rows = 4; s4.num_cols = 4;
        s4.row_offsets = {0, 3, 6, 9, 12};
        s4.col_indices = {0, 1, 3, 0, 1, 2, 1, 2, 3, 0, 2, 3};
        s4.values = {4, -1, -2, -1, 4, -3, -3, 4, -1, -2, -1, 4};
        assert_parity("sym_4x4", s4, true);

        CsrMat s4_val = s4; s4_val.values[2] = -2.1;
        assert_parity("struct_sym_val_asym_4x4", s4_val, true);

        CsrMat s4_unsorted = s4;
        std::swap(s4_unsorted.col_indices[0], s4_unsorted.col_indices[2]);
        std::swap(s4_unsorted.values[0], s4_unsorted.values[2]);
        assert_parity("unsorted_sym_row0", s4_unsorted, false);

        CsrMat s4_unsorted_r2 = s4;
        std::swap(s4_unsorted_r2.col_indices[6], s4_unsorted_r2.col_indices[8]);
        std::swap(s4_unsorted_r2.values[6], s4_unsorted_r2.values[8]);
        assert_parity("unsorted_sym_row2", s4_unsorted_r2, false);

        CsrMat s4_asym; s4_asym.num_rows = 4; s4_asym.num_cols = 4;
        s4_asym.row_offsets = {0, 3, 6, 9, 11};
        s4_asym.col_indices = {0, 1, 3, 0, 1, 2, 1, 2, 3, 2, 3};
        s4_asym.values.assign(11, 1.0);
        assert_parity("asym_4x4", s4_asym, true);

        // Unsorted row 2 containing a hidden unmatched edge (2, 1) while (0, 2) matches (2, 0)
        CsrMat tricky; tricky.num_rows = 3; tricky.num_cols = 3;
        tricky.row_offsets = {0, 1, 1, 3};
        tricky.col_indices = {2, 1, 0};
        tricky.values.assign(3, 1.0);
        assert_parity("unsorted_hidden_asym", tricky, false);

        // Duplicate column index
        CsrMat dup; dup.num_rows = 2; dup.num_cols = 2;
        dup.row_offsets = {0, 2, 3};
        dup.col_indices = {1, 1, 0};
        dup.values = {1.0, 2.0, 1.0};
        assert_parity("dup_col_2x2", dup, false);

        // Empty interior row
        CsrMat eir; eir.num_rows = 3; eir.num_cols = 3;
        eir.row_offsets = {0, 1, 1, 2};
        eir.col_indices = {2, 0};
        eir.values = {1.0, 1.0};
        assert_parity("empty_interior_row", eir, true);

        // Block 2x2
        CsrMat blk; blk.num_rows = 2; blk.num_cols = 2; blk.bx = 2; blk.by = 2;
        blk.row_offsets = {0, 2, 4};
        blk.col_indices = {0, 1, 0, 1};
        blk.values = {1, 0, 0, 1,  2, 3, 4, 5,  2, 3, 4, 5,  6, 0, 0, 6};
        assert_parity("block_2x2_match", blk, true);
        CsrMat blk_diff = blk; blk_diff.values[11] = 5.1;
        assert_parity("block_2x2_diff", blk_diff, true);
    }

    // Randomized fuzz: sorted + unsorted + duplicate-free + asymmetric
    std::mt19937 rng(2026);
    for (int trial = 0; trial < 200; trial++) {
        int n = 2 + (rng() % 35);
        std::vector<std::vector<int>> adj(n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if ((rng() % 7) == 0) {
                    adj[i].push_back(j);
                    if ((trial % 3 == 0) && i != j) adj[j].push_back(i);
                }
            }
        }
        CsrMat A; A.num_rows = n; A.num_cols = n; A.row_offsets.push_back(0);
        for (int i = 0; i < n; i++) {
            std::sort(adj[i].begin(), adj[i].end());
            adj[i].erase(std::unique(adj[i].begin(), adj[i].end()), adj[i].end());
            if (trial % 4 == 1) {
                std::shuffle(adj[i].begin(), adj[i].end(), rng);
            }
            for (int j : adj[i]) {
                A.col_indices.push_back(j);
                A.values.push_back((trial % 5 == 0) ? static_cast<double>((i + j) % 7) : 1.0);
            }
            A.row_offsets.push_back(static_cast<int>(A.col_indices.size()));
        }
        assert_parity("fuzz", A, trial % 4 != 1);
    }
    printf("All parity tests (edges + 200 randomized matrices) PASSED.\n\n");

    struct Workload { const char *name; CsrMat mat; int rounds; };
    std::vector<Workload> wls;
    wls.push_back({"poisson2d_5pt_200x200", make_poisson2d_5pt(200), 25});
    wls.push_back({"poisson3d_27pt_32x32x32", make_poisson3d_27pt(32), 25});
    wls.push_back({"poisson3d_27pt_50x50x50", make_poisson3d_27pt(50), 21});
    wls.push_back({"poisson3d_27pt_50_val_asym_last", make_poisson3d_27pt(50, false, false, false), 21});
    wls.push_back({"poisson3d_27pt_50_struct_asym_last", make_poisson3d_27pt(50, true, true, false), 21});
    wls.push_back({"poisson3d_27pt_50_struct_asym_row0", make_poisson3d_27pt(50, true, false, true), 21});
    wls.push_back({"band_n20000_deg129", make_dense_band(20000, 64, true), 21});
    wls.push_back({"band_n20000_deg129_val_asym_row0", make_dense_band(20000, 64, false), 21});

    printf("%-38s %8s %9s %10s %10s %8s\n", "workload", "rows", "nnz", "up_us", "hyb_us", "speedup");
    for (const auto &w : wls) {
        assert_parity(w.name, w.mat, false);
        volatile bool sink = false;
        for (int wm = 0; wm < 5; wm++) {
            bool s1 = false, v1 = false, s2 = false, v2 = false;
            check_sym_upstream(w.mat, s1, v1);
            check_sym_hybrid(w.mat, s2, v2);
            sink = sink ^ s1 ^ v1 ^ s2 ^ v2;
        }
        std::vector<double> tu, th;
        for (int r = 0; r < w.rounds; r++) {
            bool s1 = false, v1 = false, s2 = false, v2 = false;
            double t0 = now_ns();
            check_sym_upstream(w.mat, s1, v1);
            double t1 = now_ns();
            double t2 = now_ns();
            check_sym_hybrid(w.mat, s2, v2);
            double t3 = now_ns();
            sink = sink ^ s1 ^ v1 ^ s2 ^ v2;
            tu.push_back((t1 - t0) * 1e-3);
            th.push_back((t3 - t2) * 1e-3);
        }
        (void)sink;
        double mu = median(tu), mh = median(th);
        printf("%-38s %8d %9zu %10.1f %10.1f %8.2fx\n",
               w.name, w.mat.num_rows, w.mat.col_indices.size(), mu, mh, mu / mh);
    }
    return 0;
}
