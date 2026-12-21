#ifndef CO_UNFOLD_KERNEL_H
#define CO_UNFOLD_KERNEL_H

#include <cstdint>

#if defined(_WIN32)
#define CO_UNFOLD_EXPORT __declspec(dllexport)
#else
#define CO_UNFOLD_EXPORT
#endif

#ifdef __cplusplus
extern "C" {
#endif

// Evaluation parameters for Layer-Pressure-Driven Global XY-Z Co-Unfolding.
// All arrays are caller-owned read-only buffers.
// Output terms (length 8, weighted contributions summing to total energy):
//   0: Term (1)  dynamic sparse active-pair 64-dir support separation
//   1: Term (2a) symmetry-breaking void target guidance (vertex arithmetic mean)
//   2: Term (2b) symmetry-breaking void smoothed density grid (bilinear)
//   3: Term (3)  4-azimuth oblique-projection shifted 16-dir support separation
//   4: Term (4a) quality-adaptive ARAP + regular-polygon shape energy
//   5: Term (4b) parameterized soft fairness barrier (area/flip/edge/proximity)
//   6: Term (5)  fixed canvas box barrier D_pad (normalized by S_ref^2)
//   7: Term (6)  unfolding freedom anchor to ref_xy (normalized by S_ref^2)
struct CoUnfoldEvalInput {
    const double* xy;                 // [2 * n_nodes]

    // Term (1): Sparse active-pair layer-pressure-weighted support separation
    std::int32_t pair_count;
    const std::int32_t* pair_a;       // [pair_count]
    const std::int32_t* pair_b;       // [pair_count]
    const double* pair_weight;        // [pair_count]
    const double* pair_margin;        // [pair_count], nullable -> 0.0
    double w_sep;

    // Term (2): Symmetry-breaking void potential (vertex arithmetic mean)
    double w_void;
    double w_tgt;
    double w_grid;
    const double* face_pressure;      // [n_faces], nullable -> 1.0
    const double* face_target_xy;     // [2 * n_faces], nullable
    const std::uint8_t* has_target;   // [n_faces], nullable
    std::int32_t grid_res;            // G >= 2 enables density grid
    double grid_xmin, grid_xmax, grid_ymin, grid_ymax;
    const double* rho_grid;           // [grid_res * grid_res], row-major [iy * G + ix], nullable

    // Term (3): 4-azimuth oblique-projection shifted 16-dir support separation
    double w_can;
    double delta_vis;                 // canonical_z_step(K_ref)
    double elevation_deg;             // default 35.0
    const double* face_z;             // [n_faces], layer or continuous height h_{z_f}
    std::int32_t can_pair_count;
    const std::int32_t* can_u;        // [can_pair_count]
    const std::int32_t* can_v;        // [can_pair_count]
    const double* can_weight;         // [can_pair_count]

    // Term (4a): Quality-adaptive ARAP + regular-polygon blend
    double w_rigid;
    const double* reg_blend;          // [n_faces] in [0, 1], nullable -> 0.0
    const double* face_target_area;   // [n_faces], nullable -> ref_abs_area[f]

    // Term (4b): Parameterized soft fairness barrier (no hardcoded walls)
    double w_guard;
    double w_flip_mult;               // orientation-flip multiplier (e.g. 10.0)
    double min_edge_len;              // 0 disables edge-length barrier
    const double* face_area_min;      // [n_faces], nullable -> 0.55 * ref_abs_area[f]
    const double* face_area_max;      // [n_faces], nullable -> 1.55 * ref_abs_area[f]
    std::int32_t prox_pair_count;
    const std::int32_t* prox_a;       // [prox_pair_count], nullable
    const std::int32_t* prox_b;       // [prox_pair_count], nullable
    double min_vertex_dist;           // 0 disables vertex proximity barrier

    // Term (5): Fixed canvas box barrier D_pad
    double w_box;
    double box_xmin, box_xmax, box_ymin, box_ymax;

    // Term (6): Unfolding freedom anchor to ref_xy
    double w_anc;
};

CO_UNFOLD_EXPORT int co_unfold_abi_version() noexcept;

// Create reusable solver context for a fixed hypergraph topology and reference XY.
// frozen_mask (nullable, length n_nodes): nonzero entries have strictly zero gradient.
CO_UNFOLD_EXPORT void* co_unfold_create(
    std::int32_t n_nodes,
    std::int32_t n_faces,
    const std::int32_t* face_offsets,
    const std::int32_t* face_nodes,
    const double* ref_xy,
    const std::uint8_t* frozen_mask,
    double s_ref,
    std::int32_t n_dirs_2d,
    std::int32_t n_dirs_proj
) noexcept;

CO_UNFOLD_EXPORT void co_unfold_destroy(void* handle) noexcept;

// Evaluate total energy and exact analytic piecewise gradient.
// Returns 0 on success, 1 on invalid parameters, 2 on internal failure.
CO_UNFOLD_EXPORT int co_unfold_evaluate(
    void* handle,
    const CoUnfoldEvalInput* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept;

#ifdef __cplusplus
}
#endif

#endif
