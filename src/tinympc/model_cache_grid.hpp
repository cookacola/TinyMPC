#pragma once
#include "types.hpp"
#include <stddef.h>

// Immutable ROM descriptor. All arrays use tinytype and row-major layout.
// Q_work/R_work are the already augmented workspace diagonals. This preserves
// the native setup/precompute convention (including its second rho addition).
// Each anchor stores Kinf(nu*nx), Pinf(nx*nx), Quu_inv(nu*nu), in that order.
// scalar_count is the TOTAL number of scalars in EACH of values/derivatives.
// derivatives are with respect to the normalized positive mass parameter.
struct TinyModelCacheGrid {
    int nx, nu, anchor_count;
    tinytype mass_min, mass_step, rho;
    const tinytype *A_rowmajor, *B_fixed_rowmajor, *B_scale_rowmajor;
    const tinytype *Q_work, *R_work, *f;
    const tinytype *values, *derivatives;
    size_t scalar_count;
};

enum TinyModelCacheGridStatus {
    TINY_MODEL_GRID_OK = 0,
    TINY_MODEL_GRID_INVALID_ARGUMENT = 1,
    TINY_MODEL_GRID_INVALID_BANK = 2,
    TINY_MODEL_GRID_OUT_OF_RANGE = 3,
    TINY_MODEL_GRID_MODEL_MISMATCH = 4,
    TINY_MODEL_GRID_ADAPTIVE_RHO = 5,
    TINY_MODEL_GRID_INVALID_STORAGE = 6,
    TINY_MODEL_GRID_NONFINITE = 7
};

// No allocations/resizes. Caller must initialize solver/cache via native setup.
// Nearest-anchor first-order interpolation is an approximation, with no generic
// accuracy/positive-definiteness guarantee. Adaptive rho must remain disabled
// while using this bank. Calls must be serialized with solves/model mutation.
// Nonzero f requires an independent nx-element scratch_pf buffer; zero f allows
// nullptr. Scratch must not alias the solver or immutable bank. Domain, metadata,
// selected coefficient finiteness and storage failures leave the solver intact.
int tiny_model_cache_grid_apply(TinySolver *solver, const TinyModelCacheGrid *bank,
                               tinytype mass, tinytype *scratch_pf = nullptr,
                               size_t scratch_length = 0);
