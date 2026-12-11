#ifndef COOPT_25D_KERNEL_H
#define COOPT_25D_KERNEL_H

#include <cstdint>

#if defined(_WIN32)
#define COOPT_EXPORT __declspec(dllexport)
#else
#define COOPT_EXPORT
#endif

// Option flags for CooptParams::flags
constexpr std::int32_t COOPT_FLAG_STARRIZE = 1 << 0;
constexpr std::int32_t COOPT_FLAG_STRICT_STARRIZE_IMPROVE = 1 << 1;
constexpr std::int32_t COOPT_FLAG_2OPT_BOUNDARY = 1 << 2;
constexpr std::int32_t COOPT_FLAG_FINAL_REPAIR = 1 << 3;
constexpr std::int32_t COOPT_FLAG_ENFORCE_MAX_DISP = 1 << 4;
constexpr std::int32_t COOPT_FLAG_INITIAL_REPAIR = 1 << 5;
constexpr std::int32_t COOPT_FLAG_MONOTONE_GUARD = 1 << 6;

// Optimizer modes for CooptParams::optimizer_mode
constexpr std::int32_t COOPT_OPT_LBFGS = 0;
constexpr std::int32_t COOPT_OPT_BB_JACOBI = 1;
constexpr std::int32_t COOPT_OPT_ADAM = 2;

// Scale-fair modes for CooptParams::scale_fair_mode
constexpr std::int32_t COOPT_SCALE_LEGACY = 0;
constexpr std::int32_t COOPT_SCALE_FAIR = 1;

struct CooptParams {
    double mu;
    std::int32_t free_init;
    std::int32_t inner_steps;
    std::int32_t refresh_interval;

    double w_pr;
    double w_pa;
    double w_conv;
    double w_area_floor;
    double w_sep;
    double w_fi;
    double fi_pillar_boost;
    double w_coh;
    double w_proj;
    double w_scale;
    double w_edge2;

    double sep_margin_frac;
    double pen_margin_frac;
    double proj_margin_frac;
    double lse_tau_frac;

    double step_scale;
    double max_step_frac;
    double max_disp_frac; // Negative disables max_disp clamping

    double med_edge_ref;
    double rms_ref;
    double d_min_norm;
    double cycle_decay;
    double time_budget;   // <= 0.0 means unlimited

    std::int32_t optimizer_mode;
    std::int32_t flags;

    // v3 scale-fair extensions (all default-disabled: 0.0 / 0)
    double w_area_log;            // Symmetric log-area preservation weight (default 0.0)
    double w_area_barrier;        // Strict minimum visible area one-sided barrier weight (default 0.0)
    double area_barrier_frac;     // Minimum visible area fraction of target A_e* (default 0.25)
    double fill_target_lo;        // Optional smooth fill lower bound in scale_fair_mode (default 0.0 = off)
    double fill_target_hi;        // Optional smooth fill upper bound in scale_fair_mode (default 0.0 = off)
    std::int32_t scale_fair_mode; // 0 = legacy v2 E_scale, 1 = symmetric scale-fair E_scale
    std::int32_t _pad_v3;         // Explicit alignment padding (0)
};

using Coopt25DParams = CooptParams;

struct CooptEvalInput {
    std::int32_t n_nodes;
    std::int32_t m_faces;
    std::int32_t m_edges2;

    const double* x;
    const double* y;
    const double* x0;
    const double* y0;

    // CSR face topology: face_offsets has length m_faces + 1
    const std::int32_t* face_offsets;
    const std::int32_t* face_nodes;
    const std::int32_t* face_layers;
    const double* min_face_areas;

    // Binary hyperedges (length == 2)
    const std::int32_t* e2_u;
    const std::int32_t* e2_v;
    const double* e2_target;

    // Per-node Z pillar span (disabled when node_z_lo[v] > node_z_hi[v])
    const std::int32_t* node_z_lo;
    const std::int32_t* node_z_hi;

    CooptParams params;
    std::int32_t compute_grad;

    // Nullable per-face target area A_e* (length m_faces).
    // When NULL, auto-derived from initial (x0, y0) face areas (clamped by min_face_areas).
    const double* area_target_per_face;
};

struct CooptEvalOutput {
    double total_energy;
    double e_shape;
    double e_sep;
    double e_fi;
    double e_coh;
    double e_proj;
    double e_scale;
    double e_edge2;
    double e_anchor;

    double* grad_x;
    double* grad_y;

    std::int32_t invalid_faces;
    std::int32_t degenerate_faces;
    std::int32_t active_sep_pairs;
    std::int32_t active_pen_pairs;
    std::int32_t active_proj_pairs;

    // v3 area preservation breakdown (0.0 when disabled)
    double e_area_log;
    double e_area_barrier;
};

struct CooptXYInput {
    std::int32_t n_nodes;
    std::int32_t m_faces;
    std::int32_t m_edges2;

    const double* x_init;
    const double* y_init;
    const double* x0;
    const double* y0;

    const std::int32_t* face_offsets;
    const std::int32_t* face_nodes;
    const std::int32_t* face_layers;
    const double* min_face_areas;

    const std::int32_t* e2_u;
    const std::int32_t* e2_v;
    const double* e2_target;

    const std::int32_t* node_z_lo;
    const std::int32_t* node_z_hi;

    CooptParams params;

    // Nullable per-face target area A_e* (length m_faces).
    // When NULL, auto-derived from initial (x0, y0) face areas (clamped by min_face_areas).
    const double* area_target_per_face;
};

struct CooptXYOutput {
    double* out_x;
    double* out_y;
    std::int32_t* out_face_nodes;

    double energy_before;
    double energy_after;
    std::int32_t steps_completed;
    std::int32_t line_search_accepted;
    std::int32_t line_search_backtracks;
    std::int32_t starrize_applied;
    std::int32_t two_opt_swaps;
    std::int32_t invalid_faces_after;
    std::int32_t degenerate_faces_after;
    std::int32_t active_sep_pairs;
    std::int32_t active_pen_pairs;
    std::int32_t active_proj_pairs;
    std::int32_t invalid_faces_before;
    std::int32_t reverted_to_initial;
    double elapsed_seconds;
};

// Returns ABI version (2).
extern "C" COOPT_EXPORT std::int32_t coopt_25d_abi_version() noexcept;

// Evaluate Phase-1 2.5D XY objective & exact gradient with spatial-hash active set.
// Returns 0 on success, 1 on invalid arguments, 2 on internal error.
extern "C" COOPT_EXPORT std::int32_t coopt_25d_eval_xy(
    const CooptEvalInput* in,
    CooptEvalOutput* out
) noexcept;

// Run Phase-1/2 native XY co-optimization step (L-BFGS / BB / Adam + strict non-crossing line search).
// Returns 0 on success, 1 on invalid arguments, 2 on internal error.
extern "C" COOPT_EXPORT std::int32_t coopt_25d_optimize_xy(
    const CooptXYInput* in,
    CooptXYOutput* out
) noexcept;

// Fast C++17 exact polygon overlap extraction (sweep-and-prune + triangulation + Sutherland-Hodgman).
// Returns 0 on success, 1 on invalid args, 2 on internal error, 3 if output buffers need resizing
// (required counts are always written to *out_pair_count and *out_unc_count).
extern "C" COOPT_EXPORT std::int32_t coopt_25d_extract_overlaps(
    std::int32_t n_nodes,
    std::int32_t m_faces,
    const double* x,
    const double* y,
    const std::int32_t* face_offsets,
    const std::int32_t* face_nodes,
    const std::int32_t* face_edge_ids,
    double area_tol,
    std::int32_t max_pairs,
    std::int32_t* out_a,
    std::int32_t* out_b,
    std::int32_t* out_pair_count,
    std::int32_t max_unc,
    std::int32_t* unc_a,
    std::int32_t* unc_b,
    std::int32_t* out_unc_count
) noexcept;

// Fast C++17 4-dir / single oblique projection overlap table builder.
// proj_mode: 0 = "4dir" (folded width = cap), 1 = "single" (width = 2*cap - 1).
// Returns 0 on success, 1 on invalid args, 2 on internal error, 3 if buffers need resizing.
// Uncertain (face_a, face_b, az_idx, dz) entries are emitted for exact Shapely fallback.
extern "C" COOPT_EXPORT std::int32_t coopt_25d_build_projection_tables(
    std::int32_t n_nodes,
    std::int32_t m_faces,
    const double* x,
    const double* y,
    const std::int32_t* face_offsets,
    const std::int32_t* face_nodes,
    const std::int32_t* face_edge_ids,
    std::int32_t cap,
    std::int32_t proj_mode,
    double area_eps,
    std::int32_t max_pairs,
    std::int32_t* out_proj_a,
    std::int32_t* out_proj_b,
    std::int32_t* out_proj_table,
    std::int32_t* out_pair_count,
    std::int32_t max_unc,
    std::int32_t* out_unc_az,
    std::int32_t* out_unc_fa,
    std::int32_t* out_unc_fb,
    std::int32_t* out_unc_dz,
    std::int32_t* out_unc_count
) noexcept;

// Build CSR projection adjacency arrays from (proj_a, proj_b) in C++17.
// Returns 0 on success, 1 on invalid args.
extern "C" COOPT_EXPORT std::int32_t coopt_25d_build_proj_csr(
    std::int32_t n_edges,
    std::int32_t n_pairs,
    const std::int32_t* proj_a,
    const std::int32_t* proj_b,
    std::int32_t* out_offsets,    // length n_edges + 1
    std::int32_t* out_neighbors,  // length 2 * n_pairs
    std::int32_t* out_rows,       // length 2 * n_pairs
    std::int32_t* out_is_left     // length 2 * n_pairs
) noexcept;

// Fast C++17 false-inclusion + nonmember face incidence N(v) + face areas extractor.
// Computes:
//   - out_face_areas[a] for each face a in [0, m_faces)
//   - strict nonmember pairs (node_idx, face_idx) where point is strictly inside face
//   - cover-only (boundary) nonmember pairs count
//   - uncertain (node_idx, face_idx) pairs near boundary or on non-simple faces
// Returns 0 on success, 1 on invalid args, 2 on internal error, 3 if buffers need resizing.
extern "C" COOPT_EXPORT std::int32_t coopt_25d_point_in_faces(
    std::int32_t n_nodes,
    std::int32_t m_faces,
    const double* x,
    const double* y,
    const std::int32_t* face_offsets,
    const std::int32_t* face_nodes,
    double area_tol,
    double* out_face_areas,
    std::int32_t max_strict,
    std::int32_t* out_strict_node,
    std::int32_t* out_strict_face,
    std::int32_t* out_strict_count,
    std::int32_t* out_cover_only_count,
    std::int32_t max_unc,
    std::int32_t* out_unc_node,
    std::int32_t* out_unc_face,
    std::int32_t* out_unc_count
) noexcept;

// Fast C++17 exact DSatur graph coloring matching solve_layers.dsatur_coloring tie-breaking.
// Returns 0 on success, 1 on invalid args, 2 on internal error.
extern "C" COOPT_EXPORT std::int32_t coopt_25d_dsatur_coloring(
    std::int32_t n_vertices,
    std::int32_t n_edges,
    const std::int32_t* edge_u,
    const std::int32_t* edge_v,
    std::int32_t* out_colors
) noexcept;

#endif
