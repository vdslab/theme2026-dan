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
};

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

// Returns ABI version (1).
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

#endif
