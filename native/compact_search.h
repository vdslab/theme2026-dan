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

// Returns zero on success, 1 for invalid parameters, 2 for an internal failure.
extern "C" COMPACT_EXPORT int compact_search(const SearchInput*, SearchOutput*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v2(const SearchInputV2*, SearchOutputV2*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v3(const SearchInputV3*, SearchOutputV2*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_v4(const SearchInputV4*, SearchOutputV4*) noexcept;
extern "C" COMPACT_EXPORT int compact_search_abi_version() noexcept;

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
