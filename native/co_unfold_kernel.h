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

// Extended ABI v2 input for Layer-Conditioned Goldilocks Co-Unfolding.
// Embeds CoUnfoldEvalInput as first member for full backward compatibility.
// Output terms (length 11, weighted contributions summing to total energy):
//   0..7: Identical to ABI v1 (scaled by target radius / r_base when use_target_scale_norm != 0)
//   8: Term (8)  Goldilocks band-tolerance distance potential psi_GL (goldi_stress)
//   9: Term (9)  Shared-vertex wedge + dihedral edge flip + target fan (hinge_wedge_dih_fan)
//  10: Term (10) 4-azimuth oblique-projection centroid staggering (canopy_stagger)
struct CoUnfoldEvalInputV2 {
    CoUnfoldEvalInput base;

    // Target-scale normalization switch (0 = legacy ABI v1 scaling, 1 = target-scale norm)
    std::int32_t use_target_scale_norm;
    double r_base;                    // canvas-relative baseline radius for Term 1/2/6/7 balancing

    // Term (8): Goldilocks band-tolerance bilateral distance potential psi_GL
    std::int32_t goldi_pair_count;
    const std::int32_t* goldi_u;      // [goldi_pair_count]
    const std::int32_t* goldi_v;      // [goldi_pair_count]
    const double* goldi_dlo;          // [goldi_pair_count]
    const double* goldi_dhi;          // [goldi_pair_count]
    const double* goldi_w;            // [goldi_pair_count], nullable -> 1.0
    double w_goldi;

    // Term (9a): Shared-1-vertex angular wedge fan repulsion
    std::int32_t wedge_count;
    const std::int32_t* wedge_v;      // [wedge_count]
    const std::int32_t* wedge_fa;     // [wedge_count]
    const std::int32_t* wedge_fb;     // [wedge_count]
    const double* wedge_cos_thr;      // [wedge_count], cos(alpha_ab)
    const double* wedge_w;            // [wedge_count], nullable -> 1.0
    double w_wedge;

    // Term (9b): Shared-edge dihedral reflection energy (full quotient-rule gradient)
    std::int32_t dih_count;
    const std::int32_t* dih_u;        // [dih_count]
    const std::int32_t* dih_w;        // [dih_count]
    const std::int32_t* dih_fa;       // [dih_count]
    const std::int32_t* dih_fb;       // [dih_count]
    const double* dih_sign;           // [dih_count], s_ab^* in {+1, -1}, nullable -> +1.0
    double dih_eps_h;                 // default 0.25
    double w_dih;

    // Term (9c): Move H2-A target angular wedge guidance E_fan
    std::int32_t fan_count;
    const std::int32_t* fan_f;        // [fan_count]
    const std::int32_t* fan_v;        // [fan_count]
    const double* fan_ex;             // [fan_count]
    const double* fan_ey;             // [fan_count]
    double fan_cos_tol;               // cos(Delta_tol)
    double w_fan;

    // Term (10): 4-azimuth oblique-projection centroid staggering (M_theta^T gradient)
    std::int32_t stag_count;
    const std::int32_t* stag_u;       // [stag_count]
    const std::int32_t* stag_v;       // [stag_count]
    const double* stag_rmin;          // [stag_count], nullable -> min(r_u, r_v)
    double stag_sigma;                // default 0.45
    double w_stag;
};

// Extended ABI v3 input for Selective Oblique-Pillar Layered Co-Unfolding.
// Embeds CoUnfoldEvalInputV2 as first member for full backward compatibility.
// Output terms (length 15, weighted contributions summing to total energy):
//   0..10: Identical to ABI v2
//   11: Term (11) Oblique pillar Charbonnier verticality sparsity + soft/hard tilt barrier
//   12: Term (12) Unequal-Z harmonic-scaled 3-point pillar smoothness
//   13: Term (13) Degree-normalized cluster parallel oblique pillar coherence
//   14: Term (14) Strict (t in (0,1)) & Boundary (t in {0,1}) 3D pillar-face piercing avoidance
struct CoUnfoldEvalInputV3 {
    CoUnfoldEvalInputV2 v2;

    // Term (11): Oblique tilt & verticality sparsity (r_base shared from v2.r_base)
    std::int32_t seg_count;
    const std::int32_t* seg_a;        // [seg_count] lower layer instance id
    const std::int32_t* seg_b;        // [seg_count] upper layer instance id
    const double* seg_dz;             // [seg_count] physical Delta Z_s > 0
    const double* seg_w_vert;         // [seg_count], nullable -> w_vert_default
    double w_vert_default;            // default Charbonnier sparsity weight
    double eps_sparsity;              // <= 0 -> 0.02 * r_base
    double tan_alpha_soft;            // e.g. tan(22 deg)
    double tan_alpha_cap;             // e.g. tan(35 deg)
    double w_tilt_soft;
    double w_tilt_hard;

    // Term (12): Unequal-Z 3-point pillar smoothness
    std::int32_t smooth_count;
    const std::int32_t* smooth_a;     // [smooth_count]
    const std::int32_t* smooth_b;     // [smooth_count]
    const std::int32_t* smooth_c;     // [smooth_count]
    const double* smooth_lam;         // [smooth_count] lambda_r in (0, 1)
    const double* smooth_coeff;       // [smooth_count] precomputed c_abc / w_smooth, nullable -> 1.0
    double w_smooth;

    // Term (13): Cluster parallel oblique pillar coherence
    std::int32_t coh_count;
    const std::int32_t* coh_a1;       // [coh_count]
    const std::int32_t* coh_b1;       // [coh_count]
    const double* coh_dz1;            // [coh_count] Delta Z_1 > 0
    const std::int32_t* coh_a2;       // [coh_count]
    const std::int32_t* coh_b2;       // [coh_count]
    const double* coh_dz2;            // [coh_count] Delta Z_2 > 0
    const double* coh_coeff;          // [coh_count] precomputed C_12 / w_cohere, nullable -> 1.0
    double w_cohere;

    // Term (14): Strict & Boundary 3D oblique pillar-face piercing avoidance (32-dir shared axes)
    std::int32_t pierce_count;
    const std::int32_t* pierce_a;     // [pierce_count] segment lower instance id
    const std::int32_t* pierce_b;     // [pierce_count] segment upper instance id
    const double* pierce_t;           // [pierce_count] t in [0, 1] (0 or 1 for boundary piercing)
    const std::int32_t* pierce_face;  // [pierce_count] non-member face id f
    const double* pierce_margin;      // [pierce_count], nullable -> 0.08 * r_f*
    double w_pierce;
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

// Evaluate total energy and exact analytic piecewise gradient (ABI v1, 8 terms).
// Returns 0 on success, 1 on invalid parameters, 2 on internal failure.
CO_UNFOLD_EXPORT int co_unfold_evaluate(
    void* handle,
    const CoUnfoldEvalInput* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept;

// Update per-face cyclic vertex rings and target areas without reallocating context (ABI v2).
// Synchronizes 5 invariants in O(sum k_f): face_nodes, init_sign (+1 CCW), unit_reg_y (+sin),
// target_area/target_radius/face_tau_target, and face_lse_pad_target.
// Returns 0 on success, 1 on invalid parameters, 2 on internal failure.
CO_UNFOLD_EXPORT int co_unfold_update_rings(
    void* handle,
    const std::int32_t* new_face_nodes,   // [total_inc], CCW order after starrize (nullable)
    const double* face_target_area        // [n_faces], canvas-relative A_f* (nullable)
) noexcept;

// Evaluate extended 11-term energy and exact analytic gradient (ABI v2).
// out_terms (nullable): length 11. Zero heap allocations during evaluation.
// Returns 0 on success, 1 on invalid parameters, 2 on internal failure.
CO_UNFOLD_EXPORT int co_unfold_evaluate_v2(
    void* handle,
    const CoUnfoldEvalInputV2* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept;

// Evaluate extended 15-term energy and exact analytic gradient (ABI v3).
// out_terms (nullable): length 15. Zero heap allocations during evaluation.
// Returns 0 on success, 1 on invalid parameters, 2 on internal failure.
CO_UNFOLD_EXPORT int co_unfold_evaluate_v3(
    void* handle,
    const CoUnfoldEvalInputV3* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept;

#ifdef __cplusplus
}
#endif

#endif
