#pragma once

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Proved CSR structural symmetry checker (baseline O(nnz * avg_deg) linear scan).
 *
 * Preconditions:
 *   - row_offsets_ptr != NULL, row_offsets_len == nrows + 1
 *   - col_indices_ptr != NULL (when col_indices_len > 0)
 *   - valid_csr(row_offsets, col_indices, col_indices_len, nrows, nrows)
 *   - nrows < 2^32
 *
 * Returns 1 iff every off-diagonal nonzero (i, j) has a matching (j, i), else 0.
 */
uint32_t amgx_rattle_csr_struct_sym_base(
    const uint32_t *row_offsets_ptr,
    size_t row_offsets_len,
    const uint32_t *col_indices_ptr,
    size_t col_indices_len,
    size_t nrows);

/*
 * Proved CSR structural symmetry checker (O(nnz) two-pointer sorted-cursor scan).
 *
 * Preconditions:
 *   - Same as amgx_rattle_csr_struct_sym_base, plus:
 *   - Every row 0..nrows-1 has strictly ascending column indices
 *   - cursor_ptr != NULL (when nrows > 0), cursor_len >= nrows, non-aliasing
 *
 * Returns 1 iff every off-diagonal nonzero (i, j) has a matching (j, i), else 0.
 */
uint32_t amgx_rattle_csr_struct_sym_opt(
    const uint32_t *row_offsets_ptr,
    size_t row_offsets_len,
    const uint32_t *col_indices_ptr,
    size_t col_indices_len,
    size_t nrows,
    uint32_t *cursor_ptr,
    size_t cursor_len);

#ifdef __cplusplus
}
#endif
