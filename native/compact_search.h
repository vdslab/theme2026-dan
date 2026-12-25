#ifndef COMPACT_SEARCH_H
#define COMPACT_SEARCH_H

#include <cstdint>

#if defined(_WIN32)
#define COMPACT_EXPORT __declspec(dllexport)
#else
#define COMPACT_EXPORT
#endif

// Read-only arrays owned by the caller. CSR offsets include the terminal offset.
// Move IDs are 0: move, 1: Kempe, 2: swap, 3: shift.
// Flags: 1 enables pillar costs, 2 enables exact free-coordinate refinement.
// Negative remaining time is unlimited.
struct SearchInput {
    std::int32_t n, cap, budget, flags;
    double quadratic_factor, reg, degree_factor, remaining_seconds;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t* moves;
    std::int32_t component_count;
    const std::int32_t *component_offsets, *free_edges;
    std::uint32_t (*randbelow)(std::uint32_t);
    double (*random)();
    // Iteration and elapsed seconds are relative to this stage.
    void (*record)(std::int32_t iteration, std::int32_t layers,
                   double value, double elapsed_seconds);
};

struct SearchOutput {
    std::int32_t* layers;
    std::int32_t iterations, updates, timed_out;
    double value;
    // Caller allocates 4 slots for each move counter.
    std::int32_t *attempted, *evaluated, *accepted;
};

struct SearchInputV2 {
    std::int32_t n, cap, budget, flags;
    double quadratic_factor, reg, degree_factor, gamma, remaining_seconds;
    double target_acceptance, initial_temperature, warm_start_reheat_ratio;
    std::int32_t temperature_samples, free_update_interval, is_warm_start;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t *moves, *move_weights;
    std::int32_t component_count;
    const std::int32_t *component_offsets, *free_edges;
    std::int32_t pen_vertex_count;
    const std::int32_t *pen_inc_offsets, *pen_inc_edges, *pen_nm_offsets, *pen_nm_edges;
    std::uint32_t (*randbelow)(std::uint32_t);
    double (*random)();
    void (*record)(std::int32_t iteration, std::int32_t layers,
                   double value, double elapsed_seconds);
};

struct SearchInputV3 {
    std::int32_t n, cap, budget, flags;
    double quadratic_factor, reg, degree_factor, gamma, remaining_seconds;
    double target_acceptance, initial_temperature, warm_start_reheat_ratio;
    std::int32_t temperature_samples, free_update_interval, is_warm_start;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t *moves, *move_weights;
    std::int32_t component_count;
    const std::int32_t *component_offsets, *free_edges;
    std::int32_t pen_vertex_count;
    const std::int32_t *pen_inc_offsets, *pen_inc_edges, *pen_nm_offsets, *pen_nm_edges;
    std::int32_t penetration_mode;
    double proj_weight;
    std::int32_t proj_mode, proj_stride, proj_offset, proj_pair_count;
    const std::int32_t *proj_adj_offsets, *proj_adj_neighbors, *proj_adj_row, *proj_adj_is_left;
    const std::int32_t *proj_table;
    std::uint32_t (*randbelow)(std::uint32_t);
    double (*random)();
    void (*record)(std::int32_t iteration, std::int32_t layers,
                   double value, double elapsed_seconds);
};

// V4 extends V3 with Canopy-Free asymmetric coverage (Omega_asym) and
// Visual-Defect-Driven Guided SA (Canopy-Flip / Hub-Squeeze / Piercing-Escape).
// guided_ops_mask bits: 1 = Canopy-Flip, 2 = Hub-Squeeze, 4 = Piercing-Escape.
struct SearchInputV4 {
    std::int32_t n, cap, budget, flags;
    double quadratic_factor, reg, degree_factor, gamma, remaining_seconds;
    double target_acceptance, initial_temperature, warm_start_reheat_ratio;
    std::int32_t temperature_samples, free_update_interval, is_warm_start;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t *moves, *move_weights;
    std::int32_t component_count;
    const std::int32_t *component_offsets, *free_edges;
    std::int32_t pen_vertex_count;
    const std::int32_t *pen_inc_offsets, *pen_inc_edges, *pen_nm_offsets, *pen_nm_edges;
    std::int32_t penetration_mode;
    double proj_weight;
    std::int32_t proj_mode, proj_stride, proj_offset, proj_pair_count;
    const std::int32_t *proj_adj_offsets, *proj_adj_neighbors, *proj_adj_row, *proj_adj_is_left;
    const std::int32_t *proj_table;
    // Asymmetric canopy coverage Omega_asym
    double canopy_weight;
    double canopy_eta;
    std::int32_t canopy_stride, canopy_pair_count;
    const std::int32_t *canopy_adj_offsets, *canopy_adj_neighbors, *canopy_adj_row, *canopy_adj_is_left;
    const double *canopy_w_pos, *canopy_w_neg, *edge_inv_proj_area;
    const double *canopy_table;
    // Visual-Defect-Driven Guided SA
    double guided_prob;
    std::int32_t guided_ops_mask;
    std::int32_t guided_refresh_accepts, guided_refresh_iters, guided_top_m;
    std::uint32_t (*randbelow)(std::uint32_t);
    double (*random)();
    void (*record)(std::int32_t iteration, std::int32_t layers,
                   double value, double elapsed_seconds);
};

struct SearchOutputV2 {
    std::int32_t* layers;
    std::int32_t iterations, updates, timed_out;
    double value, start_temperature;
    std::int32_t *attempted, *evaluated, *accepted;
};

struct SearchOutputV4 {
    std::int32_t* layers;
    std::int32_t iterations, updates, timed_out;
    double value, start_temperature;
    // Caller allocates 4 slots for standard moves and 3 slots (nullable) for guided ops:
    // 0: canopy_flip, 1: hub_squeeze, 2: piercing_escape.
    std::int32_t *attempted, *evaluated, *accepted;
    std::int32_t *guided_attempted, *guided_evaluated, *guided_accepted;
};

// Exact objective term decomposition for V5:
// total = t_pillar + t_degree_span + t_quad + t_pen + t_canopy_prim + t_canopy_sec + t_xing.
struct DecompositionTerms {
    double t_pillar;
    double t_quad;
    double t_degree_span;
    double t_pen;
    double t_canopy_prim;
    double t_canopy_sec;
    double t_xing;
    double total;
    double raw_b_int;
    double raw_quad_energy;
    std::int64_t raw_pen;
    double raw_omega_prim;
    double raw_omega_sec;
    std::int64_t raw_xing;
};

// V5 extends V4 with:
// - pillar_scale (s > 0 multiplying integer pillar span term B_int)
// - strict_fixed_k (maintains incremental layer_counts; rejects moves emptying any layer in O(1))
// - optional secondary canopy CSR table (e.g. 18-deg elevation for two-elevation 0.5/0.5 avg)
// - floating-point move_weights
// - internal deterministic xoshiro256++ RNG (use_internal_rng=1, rng_seed)
// - adaptive_t0 (0: heuristic sampling at init, 1: short random walk)
// - internal trajectory & curve buffers eliminating per-event Python ctypes callbacks
// - eval_only=1 to evaluate initial decomposition without running SA
struct SearchInputV5 {
    std::int32_t n, cap, budget, flags;
    double pillar_scale;
    double quadratic_factor, reg, degree_factor, gamma, remaining_seconds;
    double target_acceptance, initial_temperature, warm_start_reheat_ratio;
    std::int32_t temperature_samples, temperature_walk_samples;
    std::int32_t free_update_interval, is_warm_start;
    std::int32_t strict_fixed_k, adaptive_t0;
    std::int32_t use_internal_rng, eval_only;
    std::uint64_t rng_seed;
    std::int32_t verify_drift_interval;
    std::int32_t record_capacity, curve_sample_every, curve_capacity;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t* moves;
    const double* move_weights;
    std::int32_t component_count;
    const std::int32_t *component_offsets, *free_edges;
    std::int32_t pen_vertex_count;
    const std::int32_t *pen_inc_offsets, *pen_inc_edges, *pen_nm_offsets, *pen_nm_edges;
    std::int32_t penetration_mode;
    double proj_weight;
    std::int32_t proj_mode, proj_stride, proj_offset, proj_pair_count;
    const std::int32_t *proj_adj_offsets, *proj_adj_neighbors, *proj_adj_row, *proj_adj_is_left;
    const std::int32_t *proj_table;
    // Primary asymmetric canopy coverage (e.g. 35 deg)
    double canopy_weight;
    double canopy_eta;
    std::int32_t canopy_stride, canopy_pair_count;
    const std::int32_t *canopy_adj_offsets, *canopy_adj_neighbors, *canopy_adj_row, *canopy_adj_is_left;
    const double *canopy_w_pos, *canopy_w_neg, *edge_inv_proj_area;
    const double *canopy_table;
    // Secondary asymmetric canopy coverage (e.g. 18 deg for two-elevation)
    double sec_canopy_weight;
    double sec_canopy_eta;
    std::int32_t sec_canopy_stride, sec_canopy_pair_count;
    const std::int32_t *sec_canopy_adj_offsets, *sec_canopy_adj_neighbors, *sec_canopy_adj_row, *sec_canopy_adj_is_left;
    const double *sec_canopy_w_pos, *sec_canopy_w_neg, *sec_edge_inv_proj_area;
    const double *sec_canopy_table;
    // Visual-Defect-Driven Guided SA
    double guided_prob;
    std::int32_t guided_ops_mask;
    std::int32_t guided_refresh_accepts, guided_refresh_iters, guided_top_m;
    // Optional callbacks (nullable when use_internal_rng=1 / internal buffers used)
    std::uint32_t (*randbelow)(std::uint32_t);
    double (*random)();
    void (*record)(std::int32_t iteration, std::int32_t layers,
                   double value, double elapsed_seconds);
};

struct SearchOutputV5 {
    std::int32_t* layers;
    std::int32_t iterations, updates, timed_out;
    double value, init_value, start_temperature;
    std::int32_t empty_layer_rejects;
    // Caller allocates 4 slots for standard moves (empty_rejects/improvements nullable).
    std::int32_t *attempted, *evaluated, *accepted, *empty_rejects, *improvements;
    // Caller allocates 3 slots (nullable) for guided ops: 0: canopy_flip, 1: hub_squeeze, 2: piercing_escape.
    std::int32_t *guided_attempted, *guided_evaluated, *guided_accepted;
    std::int32_t *guided_empty_rejects, *guided_improvements;
    // Exact decomposition for initial and best states.
    DecompositionTerms init_terms;
    DecompositionTerms best_terms;
    // Internal improvement trajectory buffer (length record_capacity, nullable).
    std::int32_t traj_count;
    std::int32_t *traj_iter, *traj_layers;
    double *traj_value, *traj_elapsed;
    // Internal SA curve buffer (length curve_capacity, nullable).
    std::int32_t curve_count;
    std::int32_t *curve_iter;
    double *curve_current_value, *curve_best_value, *curve_temperature, *curve_elapsed;
    std::int32_t *curve_w_attempted, *curve_w_evaluated, *curve_w_accepted;
    std::int32_t *curve_w_uphill_eval, *curve_w_uphill_acc, *curve_w_improvements;
};

// Returns zero on success, 1 for invalid parameters, 2 for an internal failure.
extern "C" COMPACT_EXPORT int compact_search(const SearchInput*, SearchOutput*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v2(const SearchInputV2*, SearchOutputV2*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v3(const SearchInputV3*, SearchOutputV2*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v4(const SearchInputV4*, SearchOutputV4*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v5(const SearchInputV5*, SearchOutputV5*) noexcept;
extern "C" COMPACT_EXPORT int compact_eval_v5(const SearchInputV5*, DecompositionTerms*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_abi_version() noexcept;
extern "C" COMPACT_EXPORT int compact_search_v5_abi_version() noexcept;

extern "C" COMPACT_EXPORT int compute_oblique_table(
    std::int32_t poly_count,
    const std::int32_t* poly_offsets,
    const double* poly_x,
    const double* poly_y,
    const double* bounds,
    std::int32_t pair_count,
    const std::int32_t* cand_left,
    const std::int32_t* cand_right,
    std::int32_t cap,
    double z_step_norm,
    double area_eps,
    std::int32_t* out_table
) noexcept;

// Computes 2-axis 180-deg folded 4-azimuth mean intersection area table bar_I_ij[d]
// for d in [0, cap - 1] (length cap per pair). Entries < 0.0 mark uncertain cells
// requiring exact Shapely fallback.
extern "C" COMPACT_EXPORT int compute_oblique_area_table(
    std::int32_t poly_count,
    const std::int32_t* poly_offsets0,
    const double* poly_x0,
    const double* poly_y0,
    const double* bounds0,
    const std::int32_t* poly_offsets1,
    const double* poly_x1,
    const double* poly_y1,
    const double* bounds1,
    std::int32_t pair_count,
    const std::int32_t* cand_left,
    const std::int32_t* cand_right,
    std::int32_t cap,
    double z_step_norm,
    double area_eps,
    double* out_table
) noexcept;

#endif
