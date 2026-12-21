#include "co_unfold_kernel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kRegEpsSq = 1e-12; // (1e-6)^2 regularization for smooth distance/norm
constexpr std::array<double, 4> kAzimuthsDeg = {45.0, 135.0, 225.0, 315.0};

struct Vec2 {
    double x = 0.0;
    double y = 0.0;
    Vec2 operator+(Vec2 b) const noexcept { return {x + b.x, y + b.y}; }
    Vec2 operator-(Vec2 b) const noexcept { return {x - b.x, y - b.y}; }
    Vec2 operator*(double s) const noexcept { return {x * s, y * s}; }
    Vec2& operator+=(Vec2 b) noexcept { x += b.x; y += b.y; return *this; }
};

inline double dot2(Vec2 a, Vec2 b) noexcept { return a.x * b.x + a.y * b.y; }
inline double cross2(Vec2 a, Vec2 b) noexcept { return a.x * b.y - a.y * b.x; }
inline Vec2 cw2(Vec2 a) noexcept { return {a.y, -a.x}; }
inline Vec2 get_pt(const double* xy, int idx) noexcept { return {xy[2 * idx], xy[2 * idx + 1]}; }
inline void add_grad(double* grad, int idx, Vec2 v) noexcept {
    grad[2 * idx] += v.x;
    grad[2 * idx + 1] += v.y;
}

struct CoUnfoldContext {
    int n_nodes = 0;
    int n_faces = 0;
    int n_axes_2d = 32;
    int n_axes_proj = 8;
    int n_axes_pierce = 16;
    bool has_y_axis_2d = true;
    int total_inc = 0;
    int max_face_deg = 0;
    double s_ref = 1.0;
    double inv_s_ref_sq = 1.0;

    std::vector<int> face_offsets;
    std::vector<int> face_nodes;
    std::vector<double> ref_xy;
    std::vector<std::uint8_t> frozen_mask;

    // Per-face precomputed reference geometry
    std::vector<double> ref_cx;        // [total_inc] centered ref x
    std::vector<double> ref_cy;        // [total_inc] centered ref y
    std::vector<double> unit_reg_x;    // [total_inc] unit regular k-gon x
    std::vector<double> unit_reg_y;    // [total_inc] unit regular k-gon y (oriented by init_sign)
    std::vector<double> ref_scale;     // [n_faces]
    std::vector<double> ref_radius;    // [n_faces]
    std::vector<double> face_tau;      // [n_faces]
    std::vector<double> face_lse_pad;  // [n_faces] tau * log(k) exact outward LSE bound
    std::vector<double> ref_abs_area;  // [n_faces]
    std::vector<double> init_sign;     // [n_faces] +1.0 or -1.0
    std::vector<double> reg_sin_factor;// [n_faces] k * sin(2*pi/k)

    // ABI v2 target-scale geometry cache (synchronized by co_unfold_update_rings)
    std::vector<double> target_area;         // [n_faces] A_f*
    std::vector<double> target_radius;       // [n_faces] r_f* = sqrt(A_f* / pi)
    std::vector<double> face_tau_target;     // [n_faces] max(0.01 * r_f*, 1e-9)
    std::vector<double> face_lse_pad_target; // [n_faces] tau_f* * log(k_f)

    // Precomputed unit direction axes on [0, pi) (each axis covers +u and -u -> 2 * n_axes directions)
    std::vector<Vec2> axes_2d;
    std::vector<Vec2> axes_proj;
    std::vector<int> pierce_axis_idx; // indices into axes_2d (16 evenly-spaced axes -> 32 dirs)

    // Reusable evaluation scratch buffers (zero heap allocations in hot path)
    std::vector<double> eval_t_area;
    std::vector<double> eval_t_rad;
    std::vector<double> eval_t_tau;
    std::vector<double> eval_t_pad;
    std::vector<double> face_mean_x;
    std::vector<double> face_mean_y;
    std::vector<double> face_mean_gx;
    std::vector<double> face_mean_gy;

    std::vector<std::uint8_t> aabb_mark_2d;
    std::vector<int> aabb_faces_2d;
    std::vector<double> f_xmin, f_xmax, f_ymin, f_ymax;
    std::vector<int> cand_pairs_2d;

    std::vector<std::uint8_t> active_mark_2d;
    std::vector<int> active_faces_2d;
    std::vector<double> low_2d, high_2d, low_grad_2d, high_grad_2d;
    std::vector<double> low_w_2d, high_w_2d;

    std::vector<std::uint8_t> active_mark_can;
    std::vector<int> active_faces_can;
    std::vector<double> low_proj, high_proj, low_grad_proj, high_grad_proj;
    std::vector<double> low_w_proj, high_w_proj;
    std::vector<double> ux_eff, uy_eff, z_shift_k;

    // ABI v3 Term (14) 3D piercing face-support cache buffers (zero heap allocation in hot path)
    std::vector<std::uint8_t> active_mark_pierce;
    std::vector<int> active_faces_pierce;
    std::vector<double> low_pierce, high_pierce, low_grad_pierce, high_grad_pierce;
    std::vector<double> low_w_pierce, high_w_pierce;

    std::vector<double> tmp_fx, tmp_fy, tmp_proj;
    std::vector<double> tmp_gaps, tmp_gap_w;

    CoUnfoldContext(
        int n_nodes_, int n_faces_,
        const std::int32_t* offsets_, const std::int32_t* nodes_,
        const double* ref_xy_, const std::uint8_t* frozen_,
        double s_ref_, int dirs_2d_, int dirs_proj_
    )
        : n_nodes(n_nodes_),
          n_faces(n_faces_),
          n_axes_2d(std::max(2, (dirs_2d_ + 1) / 2)),
          n_axes_proj(std::max(2, (dirs_proj_ + 1) / 2)),
          n_axes_pierce(std::min(16, std::max(2, (dirs_2d_ + 1) / 2))),
          has_y_axis_2d((n_axes_2d % 2) == 0),
          total_inc(offsets_[n_faces_]),
          s_ref(s_ref_),
          inv_s_ref_sq(1.0 / (s_ref_ * s_ref_)),
          face_offsets(offsets_, offsets_ + n_faces_ + 1),
          face_nodes(nodes_, nodes_ + offsets_[n_faces_]),
          ref_xy(ref_xy_, ref_xy_ + 2 * n_nodes_),
          frozen_mask(n_nodes_, 0),
          ref_cx(total_inc, 0.0),
          ref_cy(total_inc, 0.0),
          unit_reg_x(total_inc, 0.0),
          unit_reg_y(total_inc, 0.0),
          ref_scale(n_faces_, 1.0),
          ref_radius(n_faces_, 1.0),
          face_tau(n_faces_, 1e-6),
          face_lse_pad(n_faces_, 0.0),
          ref_abs_area(n_faces_, 0.0),
          init_sign(n_faces_, 1.0),
          reg_sin_factor(n_faces_, 1.0),
          target_area(n_faces_, 0.0),
          target_radius(n_faces_, 1.0),
          face_tau_target(n_faces_, 1e-6),
          face_lse_pad_target(n_faces_, 0.0),
          eval_t_area(n_faces_, 0.0),
          eval_t_rad(n_faces_, 1.0),
          eval_t_tau(n_faces_, 1e-6),
          eval_t_pad(n_faces_, 0.0),
          face_mean_x(n_faces_, 0.0),
          face_mean_y(n_faces_, 0.0),
          face_mean_gx(n_faces_, 0.0),
          face_mean_gy(n_faces_, 0.0),
          aabb_mark_2d(n_faces_, 0),
          f_xmin(n_faces_, 0.0),
          f_xmax(n_faces_, 0.0),
          f_ymin(n_faces_, 0.0),
          f_ymax(n_faces_, 0.0),
          active_mark_2d(n_faces_, 0),
          active_mark_can(n_faces_, 0),
          active_mark_pierce(n_faces_, 0) {
        if (frozen_) {
            for (int v = 0; v < n_nodes; ++v) {
                frozen_mask[v] = frozen_[v] ? 1 : 0;
            }
        }

        axes_2d.resize(n_axes_2d);
        for (int k = 0; k < n_axes_2d; ++k) {
            const double ang = kPi * static_cast<double>(k) / static_cast<double>(n_axes_2d);
            axes_2d[k] = {std::cos(ang), std::sin(ang)};
        }
        axes_2d[0] = {1.0, 0.0};
        if (has_y_axis_2d) {
            axes_2d[n_axes_2d / 2] = {0.0, 1.0};
        }

        axes_proj.resize(n_axes_proj);
        for (int k = 0; k < n_axes_proj; ++k) {
            const double ang = kPi * static_cast<double>(k) / static_cast<double>(n_axes_proj);
            axes_proj[k] = {std::cos(ang), std::sin(ang)};
        }
        axes_proj[0] = {1.0, 0.0};
        if ((n_axes_proj % 2) == 0) {
            axes_proj[n_axes_proj / 2] = {0.0, 1.0};
        }

        // Reuse 16 evenly-spaced axes from axes_2d for Term (14) 32-direction 3D piercing.
        pierce_axis_idx.resize(n_axes_pierce);
        for (int m = 0; m < n_axes_pierce; ++m) {
            pierce_axis_idx[m] = (m * n_axes_2d) / n_axes_pierce;
        }

        for (int f = 0; f < n_faces; ++f) {
            const int start = face_offsets[f];
            const int stop = face_offsets[f + 1];
            const int k = stop - start;
            if (k > max_face_deg) max_face_deg = k;
            if (k < 2) continue;

            Vec2 mean{};
            for (int i = 0; i < k; ++i) {
                mean += get_pt(ref_xy.data(), face_nodes[start + i]);
            }
            mean = mean * (1.0 / static_cast<double>(k));

            double scale = 0.0;
            for (int i = 0; i < k; ++i) {
                const Vec2 d = get_pt(ref_xy.data(), face_nodes[start + i]) - mean;
                ref_cx[start + i] = d.x;
                ref_cy[start + i] = d.y;
                scale += dot2(d, d);
            }
            ref_scale[f] = std::max(scale, 1e-12);
            const double rad = std::max(std::sqrt(ref_scale[f] / static_cast<double>(k)), 1e-6 * s_ref);
            ref_radius[f] = rad;
            face_tau[f] = std::max(0.01 * rad, 1e-9);
            face_lse_pad[f] = face_tau[f] * std::log(static_cast<double>(k));

            if (k >= 3) {
                double twice_area = 0.0;
                for (int i = 0; i < k; ++i) {
                    const Vec2 p = get_pt(ref_xy.data(), face_nodes[start + i]);
                    const Vec2 q = get_pt(ref_xy.data(), face_nodes[start + ((i + 1) % k)]);
                    twice_area += cross2(p, q);
                }
                const double signed_area = 0.5 * twice_area;
                init_sign[f] = (signed_area >= 0.0) ? 1.0 : -1.0;
                ref_abs_area[f] = std::fabs(signed_area);
                reg_sin_factor[f] = static_cast<double>(k) * std::sin(2.0 * kPi / static_cast<double>(k));
                for (int i = 0; i < k; ++i) {
                    const double ang = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(k);
                    unit_reg_x[start + i] = std::cos(ang);
                    unit_reg_y[start + i] = init_sign[f] * std::sin(ang);
                }
            }

            // Initialize target-scale geometry cache from reference area (fallback to ref_radius)
            const double init_ta = (ref_abs_area[f] > 1e-12)
                ? ref_abs_area[f]
                : (kPi * rad * rad);
            target_area[f] = init_ta;
            const double init_tr = std::max(std::sqrt(init_ta / kPi), 1e-6 * s_ref);
            target_radius[f] = init_tr;
            face_tau_target[f] = std::max(0.01 * init_tr, 1e-9);
            face_lse_pad_target[f] = face_tau_target[f] * std::log(static_cast<double>(k));
        }

        const std::size_t f2d = static_cast<std::size_t>(n_faces) * static_cast<std::size_t>(n_axes_2d);
        const std::size_t w2d = static_cast<std::size_t>(total_inc) * static_cast<std::size_t>(n_axes_2d);
        low_2d.assign(f2d, 0.0);
        high_2d.assign(f2d, 0.0);
        low_grad_2d.assign(f2d, 0.0);
        high_grad_2d.assign(f2d, 0.0);
        low_w_2d.assign(w2d, 0.0);
        high_w_2d.assign(w2d, 0.0);

        const std::size_t fp = static_cast<std::size_t>(n_faces) * static_cast<std::size_t>(n_axes_proj);
        const std::size_t wp = static_cast<std::size_t>(total_inc) * static_cast<std::size_t>(n_axes_proj);
        low_proj.assign(fp, 0.0);
        high_proj.assign(fp, 0.0);
        low_grad_proj.assign(fp, 0.0);
        high_grad_proj.assign(fp, 0.0);
        low_w_proj.assign(wp, 0.0);
        high_w_proj.assign(wp, 0.0);
        ux_eff.assign(n_axes_proj, 0.0);
        uy_eff.assign(n_axes_proj, 0.0);
        z_shift_k.assign(n_axes_proj, 0.0);

        const std::size_t f_prc = static_cast<std::size_t>(n_faces) * static_cast<std::size_t>(n_axes_pierce);
        const std::size_t w_prc = static_cast<std::size_t>(total_inc) * static_cast<std::size_t>(n_axes_pierce);
        low_pierce.assign(f_prc, 0.0);
        high_pierce.assign(f_prc, 0.0);
        low_grad_pierce.assign(f_prc, 0.0);
        high_grad_pierce.assign(f_prc, 0.0);
        low_w_pierce.assign(w_prc, 0.0);
        high_w_pierce.assign(w_prc, 0.0);

        aabb_faces_2d.reserve(n_faces);
        active_faces_2d.reserve(n_faces);
        active_faces_can.reserve(n_faces);
        active_faces_pierce.reserve(n_faces);

        tmp_fx.assign(max_face_deg, 0.0);
        tmp_fy.assign(max_face_deg, 0.0);
        tmp_proj.assign(max_face_deg, 0.0);
        const int max_dirs = 2 * std::max(n_axes_2d, std::max(n_axes_proj, n_axes_pierce));
        tmp_gaps.assign(max_dirs, 0.0);
        tmp_gap_w.assign(max_dirs, 0.0);
    }

    int update_rings(
        const std::int32_t* new_face_nodes,
        const double* face_target_area
    ) {
        // Validate all inputs before mutating state (atomic on error).
        if (new_face_nodes) {
            for (int i = 0; i < total_inc; ++i) {
                if (new_face_nodes[i] < 0 || new_face_nodes[i] >= n_nodes) {
                    return 1;
                }
            }
        }
        if (face_target_area) {
            for (int f = 0; f < n_faces; ++f) {
                const double ta = face_target_area[f];
                if (!std::isfinite(ta) || ta < 0.0) {
                    return 1;
                }
            }
        }

        // Invariant (i): overwrite cyclic face_nodes
        if (new_face_nodes) {
            for (int i = 0; i < total_inc; ++i) {
                face_nodes[i] = new_face_nodes[i];
            }
        }

        // Invariants (ii)-(v): synchronize init_sign (+1 CCW), unit_reg_y (+sin),
        // ref_cx/ref_cy (so ARAP stays vertex-aligned when reg_blend < 1),
        // target_area / target_radius / face_tau_target, and face_lse_pad_target.
        for (int f = 0; f < n_faces; ++f) {
            const int start = face_offsets[f];
            const int k = face_offsets[f + 1] - start;
            if (new_face_nodes && k >= 2) {
                Vec2 mean{};
                for (int i = 0; i < k; ++i) {
                    mean += get_pt(ref_xy.data(), face_nodes[start + i]);
                }
                mean = mean * (1.0 / static_cast<double>(k));
                double scale = 0.0;
                for (int i = 0; i < k; ++i) {
                    const Vec2 d = get_pt(ref_xy.data(), face_nodes[start + i]) - mean;
                    ref_cx[start + i] = d.x;
                    ref_cy[start + i] = d.y;
                    scale += dot2(d, d);
                }
                ref_scale[f] = std::max(scale, 1e-12);
                if (k >= 3) {
                    init_sign[f] = 1.0;
                    for (int i = 0; i < k; ++i) {
                        const double ang = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(k);
                        unit_reg_x[start + i] = std::cos(ang);
                        unit_reg_y[start + i] = std::sin(ang);
                    }
                }
            }
            if (face_target_area && face_target_area[f] > 0.0) {
                target_area[f] = face_target_area[f];
            }
            if (k >= 2) {
                const double ta = target_area[f];
                const double tr = (ta > 0.0)
                    ? std::max(std::sqrt(ta / kPi), 1e-6 * s_ref)
                    : std::max(ref_radius[f], 1e-6 * s_ref);
                target_radius[f] = tr;
                face_tau_target[f] = std::max(0.01 * tr, 1e-9);
                face_lse_pad_target[f] = face_tau_target[f] * std::log(static_cast<double>(k));
            } else {
                face_lse_pad_target[f] = 0.0;
            }
        }
        return 0;
    }

    int evaluate(
        const CoUnfoldEvalInput& in,
        double* out_energy,
        double* out_grad,
        double* out_terms
    ) {
        return evaluate_core(in, nullptr, nullptr, out_energy, out_grad, out_terms);
    }

    int evaluate_v2(
        const CoUnfoldEvalInputV2& in_v2,
        double* out_energy,
        double* out_grad,
        double* out_terms
    ) {
        return evaluate_core(in_v2.base, &in_v2, nullptr, out_energy, out_grad, out_terms);
    }

    int evaluate_v3(
        const CoUnfoldEvalInputV3& in_v3,
        double* out_energy,
        double* out_grad,
        double* out_terms
    ) {
        return evaluate_core(in_v3.v2.base, &in_v3.v2, &in_v3, out_energy, out_grad, out_terms);
    }

    int evaluate_core(
        const CoUnfoldEvalInput& in,
        const CoUnfoldEvalInputV2* v2,
        const CoUnfoldEvalInputV3* v3,
        double* out_energy,
        double* out_grad,
        double* out_terms
    ) {
        if (!in.xy) return 1;
        if (in.pair_count < 0 || in.can_pair_count < 0 || in.prox_pair_count < 0) return 1;
        if (in.pair_count > 0 && (!in.pair_a || !in.pair_b || !in.pair_weight)) return 1;
        if (in.can_pair_count > 0 && in.w_can > 0.0 &&
            (!in.can_u || !in.can_v || !in.can_weight || !in.face_z)) {
            return 1;
        }
        if (in.prox_pair_count > 0 && in.w_guard > 0.0 && in.min_vertex_dist > 0.0 &&
            (!in.prox_a || !in.prox_b)) {
            return 1;
        }
        if (v2) {
            if (v2->goldi_pair_count < 0 || v2->wedge_count < 0 ||
                v2->dih_count < 0 || v2->fan_count < 0 || v2->stag_count < 0) {
                return 1;
            }
            if (v2->goldi_pair_count > 0 && v2->w_goldi > 0.0 &&
                (!v2->goldi_u || !v2->goldi_v || !v2->goldi_dlo || !v2->goldi_dhi)) {
                return 1;
            }
            if (v2->wedge_count > 0 && v2->w_wedge > 0.0 &&
                (!v2->wedge_v || !v2->wedge_fa || !v2->wedge_fb || !v2->wedge_cos_thr)) {
                return 1;
            }
            if (v2->dih_count > 0 && v2->w_dih > 0.0 &&
                (!v2->dih_u || !v2->dih_w || !v2->dih_fa || !v2->dih_fb)) {
                return 1;
            }
            if (v2->fan_count > 0 && v2->w_fan > 0.0 &&
                (!v2->fan_f || !v2->fan_v || !v2->fan_ex || !v2->fan_ey)) {
                return 1;
            }
            if (v2->stag_count > 0 && v2->w_stag > 0.0 &&
                (!v2->stag_u || !v2->stag_v || !in.face_z)) {
                return 1;
            }
        }
        if (v3) {
            if (v3->seg_count < 0 || v3->smooth_count < 0 ||
                v3->coh_count < 0 || v3->pierce_count < 0) {
                return 1;
            }
            const bool need_seg_input = (
                v3->seg_count > 0 && (
                    v3->w_vert_default > 0.0 || v3->seg_w_vert != nullptr ||
                    v3->w_tilt_soft > 0.0 || v3->w_tilt_hard > 0.0
                )
            );
            if (need_seg_input && (!v3->seg_a || !v3->seg_b || !v3->seg_dz)) {
                return 1;
            }
            if (v3->smooth_count > 0 && v3->w_smooth > 0.0 &&
                (!v3->smooth_a || !v3->smooth_b || !v3->smooth_c || !v3->smooth_lam)) {
                return 1;
            }
            if (v3->coh_count > 0 && v3->w_cohere > 0.0 &&
                (!v3->coh_a1 || !v3->coh_b1 || !v3->coh_dz1 ||
                 !v3->coh_a2 || !v3->coh_b2 || !v3->coh_dz2)) {
                return 1;
            }
            if (v3->pierce_count > 0 && v3->w_pierce > 0.0 &&
                (!v3->pierce_a || !v3->pierce_b || !v3->pierce_t || !v3->pierce_face)) {
                return 1;
            }
        }

        if (out_grad) {
            std::fill(out_grad, out_grad + 2 * n_nodes, 0.0);
        }
        std::array<double, 15> terms = {
            0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0
        };
        const double* xy = in.xy;
        const bool need_grad = (out_grad != nullptr);

        // Select scale-normalization tables (ABI v1 ref-scale vs ABI v2 target-scale).
        const bool use_ts = (v2 != nullptr && v2->use_target_scale_norm != 0);
        const double* rad_arr = ref_radius.data();
        const double* tau_arr = face_tau.data();
        const double* pad_arr = face_lse_pad.data();
        const double* area_arr = ref_abs_area.data();
        if (use_ts) {
            if (in.face_target_area) {
                for (int f = 0; f < n_faces; ++f) {
                    const int k = face_offsets[f + 1] - face_offsets[f];
                    const double ta = (in.face_target_area[f] > 0.0)
                        ? in.face_target_area[f]
                        : target_area[f];
                    eval_t_area[f] = ta;
                    const double tr = (ta > 0.0)
                        ? std::max(std::sqrt(ta / kPi), 1e-6 * s_ref)
                        : target_radius[f];
                    eval_t_rad[f] = tr;
                    const double tt = std::max(0.01 * tr, 1e-9);
                    eval_t_tau[f] = tt;
                    eval_t_pad[f] = (k >= 2) ? (tt * std::log(static_cast<double>(k))) : 0.0;
                }
                rad_arr = eval_t_rad.data();
                tau_arr = eval_t_tau.data();
                pad_arr = eval_t_pad.data();
                area_arr = eval_t_area.data();
            } else {
                rad_arr = target_radius.data();
                tau_arr = face_tau_target.data();
                pad_arr = face_lse_pad_target.data();
                area_arr = target_area.data();
            }
        }
        const double r_base_eff = (use_ts && v2->r_base > 0.0) ? v2->r_base : s_ref;
        const double inv_r_base = 1.0 / r_base_eff;
        const double inv_r_base_sq = inv_r_base * inv_r_base;

        // ------------------------------------------------------------------
        // Term (1): Dynamic sparse active-pair 64-dir support separation
        //           (32 axes x 2 signs, exact AABB early-exit, C^1 smooth-max)
        // ------------------------------------------------------------------
        if (in.w_sep > 0.0 && in.pair_count > 0) {
            aabb_faces_2d.clear();
            for (int p = 0; p < in.pair_count; ++p) {
                const int a = in.pair_a[p];
                const int b = in.pair_b[p];
                if (a < 0 || a >= n_faces || b < 0 || b >= n_faces) {
                    for (int f : aabb_faces_2d) aabb_mark_2d[f] = 0;
                    return 1;
                }
                if (in.pair_weight[p] <= 0.0) continue;
                const int ka = face_offsets[a + 1] - face_offsets[a];
                const int kb = face_offsets[b + 1] - face_offsets[b];
                if (ka < 3 || kb < 3) continue;
                if (!aabb_mark_2d[a]) {
                    aabb_mark_2d[a] = 1;
                    aabb_faces_2d.push_back(a);
                }
                if (!aabb_mark_2d[b]) {
                    aabb_mark_2d[b] = 1;
                    aabb_faces_2d.push_back(b);
                }
            }

            // Compute exact face AABBs for conservative zero-approximation pruning.
            for (int f : aabb_faces_2d) {
                const int start = face_offsets[f];
                const int stop = face_offsets[f + 1];
                int vid = face_nodes[start];
                double xlo = xy[2 * vid], xhi = xlo;
                double ylo = xy[2 * vid + 1], yhi = ylo;
                for (int idx = start + 1; idx < stop; ++idx) {
                    vid = face_nodes[idx];
                    const double px = xy[2 * vid];
                    const double py = xy[2 * vid + 1];
                    if (px < xlo) xlo = px;
                    else if (px > xhi) xhi = px;
                    if (py < ylo) ylo = py;
                    else if (py > yhi) yhi = py;
                }
                f_xmin[f] = xlo;
                f_xmax[f] = xhi;
                f_ymin[f] = ylo;
                f_ymax[f] = yhi;
            }

            cand_pairs_2d.clear();
            active_faces_2d.clear();
            for (int p = 0; p < in.pair_count; ++p) {
                if (in.pair_weight[p] <= 0.0) continue;
                const int a = in.pair_a[p];
                const int b = in.pair_b[p];
                if (!aabb_mark_2d[a] || !aabb_mark_2d[b]) continue;
                const double margin = in.pair_margin ? in.pair_margin[p] : 0.0;
                const double pad = margin + pad_arr[a] + pad_arr[b];
                if (f_xmin[b] - f_xmax[a] >= pad || f_xmin[a] - f_xmax[b] >= pad) continue;
                if (has_y_axis_2d && (f_ymin[b] - f_ymax[a] >= pad || f_ymin[a] - f_ymax[b] >= pad)) continue;
                cand_pairs_2d.push_back(p);
                if (!active_mark_2d[a]) {
                    active_mark_2d[a] = 1;
                    active_faces_2d.push_back(a);
                }
                if (!active_mark_2d[b]) {
                    active_mark_2d[b] = 1;
                    active_faces_2d.push_back(b);
                }
            }
            for (int f : aabb_faces_2d) aabb_mark_2d[f] = 0;

            const int K2 = n_axes_2d;
            const int n_dir_2d = 2 * K2;
            for (int f : active_faces_2d) {
                const int start = face_offsets[f];
                const int k = face_offsets[f + 1] - start;
                const double tau = tau_arr[f];
                const double inv_tau = 1.0 / tau;
                for (int i = 0; i < k; ++i) {
                    const int vid = face_nodes[start + i];
                    tmp_fx[i] = xy[2 * vid];
                    tmp_fy[i] = xy[2 * vid + 1];
                }
                const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(K2);
                const std::size_t w_base = static_cast<std::size_t>(start) * static_cast<std::size_t>(K2);
                if (need_grad) {
                    std::fill_n(low_grad_2d.data() + f_base, K2, 0.0);
                    std::fill_n(high_grad_2d.data() + f_base, K2, 0.0);
                }

                for (int axis = 0; axis < K2; ++axis) {
                    const double ax = axes_2d[axis].x;
                    const double ay = axes_2d[axis].y;
                    double pmin = tmp_fx[0] * ax + tmp_fy[0] * ay;
                    double pmax = pmin;
                    tmp_proj[0] = pmin;
                    for (int i = 1; i < k; ++i) {
                        const double pr = tmp_fx[i] * ax + tmp_fy[i] * ay;
                        tmp_proj[i] = pr;
                        if (pr < pmin) pmin = pr;
                        else if (pr > pmax) pmax = pr;
                    }
                    double sl = 0.0, sh = 0.0;
                    if (need_grad) {
                        double* lw = low_w_2d.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                        double* hw = high_w_2d.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                        for (int i = 0; i < k; ++i) {
                            const double dl = (pmin - tmp_proj[i]) * inv_tau;
                            const double dh = (tmp_proj[i] - pmax) * inv_tau;
                            const double wl = (dl == 0.0) ? 1.0 : ((dl > -36.0) ? std::exp(dl) : 0.0);
                            const double wh = (dh == 0.0) ? 1.0 : ((dh > -36.0) ? std::exp(dh) : 0.0);
                            lw[i] = wl;
                            hw[i] = wh;
                            sl += wl;
                            sh += wh;
                        }
                        const double inv_sl = 1.0 / sl;
                        const double inv_sh = 1.0 / sh;
                        for (int i = 0; i < k; ++i) {
                            lw[i] *= inv_sl;
                            hw[i] *= inv_sh;
                        }
                    } else {
                        for (int i = 0; i < k; ++i) {
                            const double dl = (pmin - tmp_proj[i]) * inv_tau;
                            const double dh = (tmp_proj[i] - pmax) * inv_tau;
                            if (dl == 0.0) sl += 1.0;
                            else if (dl > -36.0) sl += std::exp(dl);
                            if (dh == 0.0) sh += 1.0;
                            else if (dh > -36.0) sh += std::exp(dh);
                        }
                    }
                    low_2d[f_base + axis] = pmin - tau * std::log(sl);
                    high_2d[f_base + axis] = pmax + tau * std::log(sh);
                }
            }

            double e_sep = 0.0;
            for (int p : cand_pairs_2d) {
                const double wp = in.pair_weight[p];
                const int a = in.pair_a[p];
                const int b = in.pair_b[p];
                const std::size_t base_a = static_cast<std::size_t>(a) * static_cast<std::size_t>(K2);
                const std::size_t base_b = static_cast<std::size_t>(b) * static_cast<std::size_t>(K2);
                double best = -1e100;
                for (int axis = 0; axis < K2; ++axis) {
                    const std::size_t idx_a = base_a + static_cast<std::size_t>(axis);
                    const std::size_t idx_b = base_b + static_cast<std::size_t>(axis);
                    const double gap1 = low_2d[idx_b] - high_2d[idx_a];
                    const double gap2 = low_2d[idx_a] - high_2d[idx_b];
                    tmp_gaps[2 * axis] = gap1;
                    tmp_gaps[2 * axis + 1] = gap2;
                    if (gap1 > best) best = gap1;
                    if (gap2 > best) best = gap2;
                }
                const double margin = in.pair_margin ? in.pair_margin[p] : 0.0;
                if (best >= margin) continue;

                const double ra = rad_arr[a], rb = rad_arr[b];
                const double denom = std::max(ra * ra + rb * rb, 1e-12);
                const double tau_ax = std::max(0.01 * std::sqrt(denom), 1e-9);
                const double inv_tau_ax = 1.0 / tau_ax;
                double sum_w = 0.0;
                for (int d = 0; d < n_dir_2d; ++d) {
                    const double diff = (tmp_gaps[d] - best) * inv_tau_ax;
                    const double wd = (diff == 0.0) ? 1.0 : ((diff > -36.0) ? std::exp(diff) : 0.0);
                    tmp_gap_w[d] = wd;
                    sum_w += wd;
                }
                const double g_smooth = best + tau_ax * std::log(sum_w);
                const double depth = margin - g_smooth;
                if (depth > 0.0) {
                    const double w_eff = in.w_sep * wp;
                    e_sep += w_eff * (depth * depth) / denom;
                    if (need_grad) {
                        const double force_over_sum = (2.0 * w_eff * depth / denom) / sum_w;
                        for (int axis = 0; axis < K2; ++axis) {
                            const double w1 = tmp_gap_w[2 * axis];
                            const double w2 = tmp_gap_w[2 * axis + 1];
                            if (w1 > 0.0) {
                                const double f1 = force_over_sum * w1;
                                high_grad_2d[base_a + axis] += f1;
                                low_grad_2d[base_b + axis] -= f1;
                            }
                            if (w2 > 0.0) {
                                const double f2 = force_over_sum * w2;
                                high_grad_2d[base_b + axis] += f2;
                                low_grad_2d[base_a + axis] -= f2;
                            }
                        }
                    }
                }
            }
            terms[0] = e_sep;

            if (need_grad) {
                for (int f : active_faces_2d) {
                    const int start = face_offsets[f];
                    const int k = face_offsets[f + 1] - start;
                    const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(K2);
                    const std::size_t w_base = static_cast<std::size_t>(start) * static_cast<std::size_t>(K2);
                    for (int axis = 0; axis < K2; ++axis) {
                        const double lg = low_grad_2d[f_base + axis];
                        const double hg = high_grad_2d[f_base + axis];
                        if (lg == 0.0 && hg == 0.0) continue;
                        const double ax = axes_2d[axis].x;
                        const double ay = axes_2d[axis].y;
                        const double* lw = low_w_2d.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                        const double* hw = high_w_2d.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                        for (int i = 0; i < k; ++i) {
                            const double coef = lg * lw[i] + hg * hw[i];
                            const int vid = face_nodes[start + i];
                            out_grad[2 * vid] += coef * ax;
                            out_grad[2 * vid + 1] += coef * ay;
                        }
                    }
                }
            }
            for (int f : active_faces_2d) active_mark_2d[f] = 0;
        }

        // ------------------------------------------------------------------
        // Term (2): Symmetry-breaking void potential (vertex arithmetic mean)
        // ------------------------------------------------------------------
        if (in.w_void > 0.0 && (in.w_tgt > 0.0 || in.w_grid > 0.0)) {
            const bool use_tgt = (in.w_tgt > 0.0 && in.face_target_xy && in.has_target);
            const bool use_grid = (
                in.w_grid > 0.0 && in.rho_grid && in.grid_res >= 2
                && in.grid_xmax > in.grid_xmin && in.grid_ymax > in.grid_ymin
            );
            const int G = in.grid_res;
            const double inv_wx = use_grid ? static_cast<double>(G - 1) / (in.grid_xmax - in.grid_xmin) : 0.0;
            const double inv_wy = use_grid ? static_cast<double>(G - 1) / (in.grid_ymax - in.grid_ymin) : 0.0;
            double e_tgt = 0.0, e_grid = 0.0;

            if (use_tgt || use_grid) {
                for (int f = 0; f < n_faces; ++f) {
                    const int start = face_offsets[f];
                    const int k = face_offsets[f + 1] - start;
                    if (k < 1) continue;
                    const double pi_f = in.face_pressure ? in.face_pressure[f] : 1.0;
                    if (pi_f <= 0.0) continue;

                    Vec2 mean{};
                    for (int i = 0; i < k; ++i) {
                        mean += get_pt(xy, face_nodes[start + i]);
                    }
                    const double inv_k = 1.0 / static_cast<double>(k);
                    mean = mean * inv_k;

                    Vec2 g_mean{};
                    const double w_f = in.w_void * pi_f;

                    if (use_tgt && in.has_target[f]) {
                        const double dx = mean.x - in.face_target_xy[2 * f];
                        const double dy = mean.y - in.face_target_xy[2 * f + 1];
                        if (use_ts) {
                            const double wt = w_f * in.w_tgt * inv_r_base;
                            e_tgt += wt * (dx * dx + dy * dy);
                            g_mean.x += 2.0 * wt * dx;
                            g_mean.y += 2.0 * wt * dy;
                        } else {
                            const double wt = w_f * in.w_tgt * inv_s_ref_sq;
                            e_tgt += 0.5 * wt * (dx * dx + dy * dy);
                            g_mean.x += wt * dx;
                            g_mean.y += wt * dy;
                        }
                    }

                    if (use_grid) {
                        const double u_raw = (mean.x - in.grid_xmin) * inv_wx;
                        const double v_raw = (mean.y - in.grid_ymin) * inv_wy;
                        int ix = 0, iy = 0;
                        double s = 0.0, t = 0.0;
                        double du_dx = inv_wx, dv_dy = inv_wy;
                        if (u_raw <= 0.0) {
                            ix = 0; s = 0.0; du_dx = 0.0;
                        } else if (u_raw >= static_cast<double>(G - 1)) {
                            ix = G - 2; s = 1.0; du_dx = 0.0;
                        } else {
                            ix = std::min(G - 2, static_cast<int>(std::floor(u_raw)));
                            s = u_raw - static_cast<double>(ix);
                        }
                        if (v_raw <= 0.0) {
                            iy = 0; t = 0.0; dv_dy = 0.0;
                        } else if (v_raw >= static_cast<double>(G - 1)) {
                            iy = G - 2; t = 1.0; dv_dy = 0.0;
                        } else {
                            iy = std::min(G - 2, static_cast<int>(std::floor(v_raw)));
                            t = v_raw - static_cast<double>(iy);
                        }
                        const double r00 = in.rho_grid[iy * G + ix];
                        const double r10 = in.rho_grid[iy * G + ix + 1];
                        const double r01 = in.rho_grid[(iy + 1) * G + ix];
                        const double r11 = in.rho_grid[(iy + 1) * G + ix + 1];
                        const double rho_val =
                            (1.0 - s) * (1.0 - t) * r00
                            + s * (1.0 - t) * r10
                            + (1.0 - s) * t * r01
                            + s * t * r11;
                        const double drho_dx = ((1.0 - t) * (r10 - r00) + t * (r11 - r01)) * du_dx;
                        const double drho_dy = ((1.0 - s) * (r01 - r00) + s * (r11 - r10)) * dv_dy;
                        const double wg = use_ts ? (w_f * in.w_grid * inv_r_base) : (w_f * in.w_grid);
                        e_grid += wg * rho_val;
                        g_mean.x += wg * drho_dx;
                        g_mean.y += wg * drho_dy;
                    }

                    if (out_grad && (g_mean.x != 0.0 || g_mean.y != 0.0)) {
                        const Vec2 g_v = g_mean * inv_k;
                        for (int i = 0; i < k; ++i) {
                            add_grad(out_grad, face_nodes[start + i], g_v);
                        }
                    }
                }
            }
            terms[1] = e_tgt;
            terms[2] = e_grid;
        }

        // ------------------------------------------------------------------
        // Term (3): 4-azimuth oblique-projection shifted 16-dir separation
        // ------------------------------------------------------------------
        if (in.w_can > 0.0 && in.can_pair_count > 0) {
            active_faces_can.clear();
            for (int m = 0; m < in.can_pair_count; ++m) {
                const int u = in.can_u[m];
                const int v = in.can_v[m];
                if (u < 0 || u >= n_faces || v < 0 || v >= n_faces) {
                    for (int f : active_faces_can) active_mark_can[f] = 0;
                    return 1;
                }
                if (in.can_weight[m] <= 0.0) continue;
                const int ku = face_offsets[u + 1] - face_offsets[u];
                const int kv = face_offsets[v + 1] - face_offsets[v];
                if (ku < 3 || kv < 3) continue;
                if (!active_mark_can[u]) {
                    active_mark_can[u] = 1;
                    active_faces_can.push_back(u);
                }
                if (!active_mark_can[v]) {
                    active_mark_can[v] = 1;
                    active_faces_can.push_back(v);
                }
            }

            if (!active_faces_can.empty()) {
                const int Kp = n_axes_proj;
                const int n_dir_proj = 2 * Kp;
                const double elev_deg = (in.elevation_deg > 0.0) ? in.elevation_deg : 35.0;
                const double pitch = elev_deg * (kPi / 180.0);
                const double sin_p = std::sin(pitch);
                const double z_scale = std::cos(pitch) * in.delta_vis * s_ref;
                double e_can = 0.0;

                for (double az_deg : kAzimuthsDeg) {
                    const double yaw = az_deg * (kPi / 180.0);
                    // Exact match to experiments/visnotes_visibility.py projection_matrix:
                    //   a = -sin(yaw), b = cos(yaw), d = -cos(yaw)*sin(pitch), e = -sin(yaw)*sin(pitch)
                    const double a_mat = -std::sin(yaw);
                    const double b_mat = std::cos(yaw);
                    const double d_mat = -std::cos(yaw) * sin_p;
                    const double e_mat = -std::sin(yaw) * sin_p;

                    for (int axis = 0; axis < Kp; ++axis) {
                        const double ax = axes_proj[axis].x;
                        const double ay = axes_proj[axis].y;
                        ux_eff[axis] = a_mat * ax + d_mat * ay;
                        uy_eff[axis] = b_mat * ax + e_mat * ay;
                        z_shift_k[axis] = ay * z_scale;
                    }

                    for (int f : active_faces_can) {
                        const int start = face_offsets[f];
                        const int k = face_offsets[f + 1] - start;
                        const double zf = in.face_z[f];
                        const double tau = tau_arr[f];
                        const double inv_tau = 1.0 / tau;
                        for (int i = 0; i < k; ++i) {
                            const int vid = face_nodes[start + i];
                            tmp_fx[i] = xy[2 * vid];
                            tmp_fy[i] = xy[2 * vid + 1];
                        }
                        const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(Kp);
                        const std::size_t w_base = static_cast<std::size_t>(start) * static_cast<std::size_t>(Kp);
                        if (need_grad) {
                            std::fill_n(low_grad_proj.data() + f_base, Kp, 0.0);
                            std::fill_n(high_grad_proj.data() + f_base, Kp, 0.0);
                        }

                        for (int axis = 0; axis < Kp; ++axis) {
                            const double uxe = ux_eff[axis];
                            const double uye = uy_eff[axis];
                            const double shift = zf * z_shift_k[axis];
                            double pmin = tmp_fx[0] * uxe + tmp_fy[0] * uye + shift;
                            double pmax = pmin;
                            tmp_proj[0] = pmin;
                            for (int i = 1; i < k; ++i) {
                                const double pr = tmp_fx[i] * uxe + tmp_fy[i] * uye + shift;
                                tmp_proj[i] = pr;
                                if (pr < pmin) pmin = pr;
                                else if (pr > pmax) pmax = pr;
                            }
                            double sl = 0.0, sh = 0.0;
                            if (need_grad) {
                                double* lw = low_w_proj.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                double* hw = high_w_proj.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                for (int i = 0; i < k; ++i) {
                                    const double dl = (pmin - tmp_proj[i]) * inv_tau;
                                    const double dh = (tmp_proj[i] - pmax) * inv_tau;
                                    const double wl = (dl == 0.0) ? 1.0 : ((dl > -36.0) ? std::exp(dl) : 0.0);
                                    const double wh = (dh == 0.0) ? 1.0 : ((dh > -36.0) ? std::exp(dh) : 0.0);
                                    lw[i] = wl;
                                    hw[i] = wh;
                                    sl += wl;
                                    sh += wh;
                                }
                                const double inv_sl = 1.0 / sl;
                                const double inv_sh = 1.0 / sh;
                                for (int i = 0; i < k; ++i) {
                                    lw[i] *= inv_sl;
                                    hw[i] *= inv_sh;
                                }
                            } else {
                                for (int i = 0; i < k; ++i) {
                                    const double dl = (pmin - tmp_proj[i]) * inv_tau;
                                    const double dh = (tmp_proj[i] - pmax) * inv_tau;
                                    if (dl == 0.0) sl += 1.0;
                                    else if (dl > -36.0) sl += std::exp(dl);
                                    if (dh == 0.0) sh += 1.0;
                                    else if (dh > -36.0) sh += std::exp(dh);
                                }
                            }
                            low_proj[f_base + axis] = pmin - tau * std::log(sl);
                            high_proj[f_base + axis] = pmax + tau * std::log(sh);
                        }
                    }

                    for (int m = 0; m < in.can_pair_count; ++m) {
                        const double cw = in.can_weight[m];
                        if (cw <= 0.0) continue;
                        const int u = in.can_u[m];
                        const int v = in.can_v[m];
                        if (!active_mark_can[u] || !active_mark_can[v]) continue;
                        const std::size_t base_u = static_cast<std::size_t>(u) * static_cast<std::size_t>(Kp);
                        const std::size_t base_v = static_cast<std::size_t>(v) * static_cast<std::size_t>(Kp);
                        double best = -1e100;
                        for (int axis = 0; axis < Kp; ++axis) {
                            const std::size_t idx_u = base_u + static_cast<std::size_t>(axis);
                            const std::size_t idx_v = base_v + static_cast<std::size_t>(axis);
                            const double gap1 = low_proj[idx_v] - high_proj[idx_u];
                            const double gap2 = low_proj[idx_u] - high_proj[idx_v];
                            tmp_gaps[2 * axis] = gap1;
                            tmp_gaps[2 * axis + 1] = gap2;
                            if (gap1 > best) best = gap1;
                            if (gap2 > best) best = gap2;
                        }
                        if (best >= 0.0) continue;

                        const double ru = rad_arr[u], rv = rad_arr[v];
                        const double denom = std::max(ru * ru + rv * rv, 1e-12);
                        const double tau_ax = std::max(0.01 * std::sqrt(denom), 1e-9);
                        const double inv_tau_ax = 1.0 / tau_ax;
                        double sum_w = 0.0;
                        for (int d = 0; d < n_dir_proj; ++d) {
                            const double diff = (tmp_gaps[d] - best) * inv_tau_ax;
                            const double wd = (diff == 0.0) ? 1.0 : ((diff > -36.0) ? std::exp(diff) : 0.0);
                            tmp_gap_w[d] = wd;
                            sum_w += wd;
                        }
                        const double g_smooth = best + tau_ax * std::log(sum_w);
                        const double depth = -g_smooth;
                        if (depth > 0.0) {
                            const double w_eff = 0.25 * in.w_can * cw;
                            e_can += w_eff * (depth * depth) / denom;
                            if (need_grad) {
                                const double force_over_sum = (2.0 * w_eff * depth / denom) / sum_w;
                                for (int axis = 0; axis < Kp; ++axis) {
                                    const double w1 = tmp_gap_w[2 * axis];
                                    const double w2 = tmp_gap_w[2 * axis + 1];
                                    if (w1 > 0.0) {
                                        const double f1 = force_over_sum * w1;
                                        high_grad_proj[base_u + axis] += f1;
                                        low_grad_proj[base_v + axis] -= f1;
                                    }
                                    if (w2 > 0.0) {
                                        const double f2 = force_over_sum * w2;
                                        high_grad_proj[base_v + axis] += f2;
                                        low_grad_proj[base_u + axis] -= f2;
                                    }
                                }
                            }
                        }
                    }

                    if (need_grad) {
                        for (int f : active_faces_can) {
                            const int start = face_offsets[f];
                            const int k = face_offsets[f + 1] - start;
                            const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(Kp);
                            const std::size_t w_base = static_cast<std::size_t>(start) * static_cast<std::size_t>(Kp);
                            for (int axis = 0; axis < Kp; ++axis) {
                                const double lg = low_grad_proj[f_base + axis];
                                const double hg = high_grad_proj[f_base + axis];
                                if (lg == 0.0 && hg == 0.0) continue;
                                const double uxe = ux_eff[axis];
                                const double uye = uy_eff[axis];
                                const double* lw = low_w_proj.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                const double* hw = high_w_proj.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                for (int i = 0; i < k; ++i) {
                                    const double coef = lg * lw[i] + hg * hw[i];
                                    const int vid = face_nodes[start + i];
                                    out_grad[2 * vid] += coef * uxe;
                                    out_grad[2 * vid + 1] += coef * uye;
                                }
                            }
                        }
                    }
                }
                terms[3] = e_can;
            }
            for (int f : active_faces_can) active_mark_can[f] = 0;
        }

        // ------------------------------------------------------------------
        // Term (4a): Quality-adaptive ARAP + regular-polygon shape energy
        // ------------------------------------------------------------------
        if (in.w_rigid > 0.0) {
            double e_shape = 0.0;
            for (int f = 0; f < n_faces; ++f) {
                const int start = face_offsets[f];
                const int k = face_offsets[f + 1] - start;
                if (k < 2) continue;

                Vec2 mean{};
                for (int i = 0; i < k; ++i) {
                    const int vid = face_nodes[start + i];
                    const double px = xy[2 * vid], py = xy[2 * vid + 1];
                    tmp_fx[i] = px;
                    tmp_fy[i] = py;
                    mean.x += px;
                    mean.y += py;
                }
                mean = mean * (1.0 / static_cast<double>(k));

                const double blend = (k >= 3 && in.reg_blend)
                    ? std::clamp(in.reg_blend[f], 0.0, 1.0)
                    : 0.0;
                const double arap_w = in.w_rigid * (1.0 - blend);
                if (arap_w > 0.0 && ref_scale[f] > 1e-12) {
                    double a = 0.0, b = 0.0;
                    for (int i = 0; i < k; ++i) {
                        const double dx = tmp_fx[i] - mean.x;
                        const double dy = tmp_fy[i] - mean.y;
                        const double qx = ref_cx[start + i];
                        const double qy = ref_cy[start + i];
                        a += qx * dx + qy * dy;
                        b += qx * dy - qy * dx;
                    }
                    const double h = std::hypot(a, b);
                    const double co = (h > 1e-15) ? (a / h) : 1.0;
                    const double si = (h > 1e-15) ? (b / h) : 0.0;
                    const double inv_s = 1.0 / ref_scale[f];
                    const double g_scale = 2.0 * arap_w * inv_s;
                    for (int i = 0; i < k; ++i) {
                        const double qx = ref_cx[start + i];
                        const double qy = ref_cy[start + i];
                        const double rx = (tmp_fx[i] - mean.x) - (co * qx - si * qy);
                        const double ry = (tmp_fy[i] - mean.y) - (si * qx + co * qy);
                        e_shape += arap_w * (rx * rx + ry * ry) * inv_s;
                        if (out_grad) {
                            const int vid = face_nodes[start + i];
                            out_grad[2 * vid] += rx * g_scale;
                            out_grad[2 * vid + 1] += ry * g_scale;
                        }
                    }
                }

                const double reg_w = in.w_rigid * blend;
                if (k >= 3 && reg_w > 0.0) {
                    const double target_area_f = use_ts
                        ? area_arr[f]
                        : ((in.face_target_area && in.face_target_area[f] > 0.0)
                            ? in.face_target_area[f]
                            : ref_abs_area[f]);
                    if (target_area_f > 1e-12 && reg_sin_factor[f] > 1e-12) {
                        const double r_reg = std::sqrt(2.0 * target_area_f / reg_sin_factor[f]);
                        const double s_reg = static_cast<double>(k) * r_reg * r_reg;
                        double a = 0.0, b = 0.0;
                        for (int i = 0; i < k; ++i) {
                            const double dx = tmp_fx[i] - mean.x;
                            const double dy = tmp_fy[i] - mean.y;
                            const double tx = r_reg * unit_reg_x[start + i];
                            const double ty = r_reg * unit_reg_y[start + i];
                            a += tx * dx + ty * dy;
                            b += tx * dy - ty * dx;
                        }
                        const double h = std::hypot(a, b);
                        const double co = (h > 1e-15) ? (a / h) : 1.0;
                        const double si = (h > 1e-15) ? (b / h) : 0.0;
                        const double inv_sr = 1.0 / s_reg;
                        const double g_scale = 2.0 * reg_w * inv_sr;
                        for (int i = 0; i < k; ++i) {
                            const double tx = r_reg * unit_reg_x[start + i];
                            const double ty = r_reg * unit_reg_y[start + i];
                            const double rx = (tmp_fx[i] - mean.x) - (co * tx - si * ty);
                            const double ry = (tmp_fy[i] - mean.y) - (si * tx + co * ty);
                            e_shape += reg_w * (rx * rx + ry * ry) * inv_sr;
                            if (out_grad) {
                                const int vid = face_nodes[start + i];
                                out_grad[2 * vid] += rx * g_scale;
                                out_grad[2 * vid + 1] += ry * g_scale;
                            }
                        }
                    }
                }
            }
            terms[4] = e_shape;
        }

        // ------------------------------------------------------------------
        // Term (4b): Parameterized soft fairness barrier (area / flip / edge / prox)
        // ------------------------------------------------------------------
        if (in.w_guard > 0.0) {
            double e_guard = 0.0;
            const double wg = in.w_guard;
            const double flip_mult = (in.w_flip_mult >= 0.0) ? in.w_flip_mult : 10.0;
            const double min_edge = in.min_edge_len;

            for (int f = 0; f < n_faces; ++f) {
                const int start = face_offsets[f];
                const int k = face_offsets[f + 1] - start;
                const double a_norm = area_arr[f];
                if (k < 3 || a_norm <= 1e-12) continue;

                double twice_area = 0.0;
                for (int i = 0; i < k; ++i) {
                    const int a = face_nodes[start + i];
                    const int b = face_nodes[start + ((i + 1) % k)];
                    twice_area += cross2(get_pt(xy, a), get_pt(xy, b));
                }
                const double s0 = init_sign[f];
                const double a_ori = 0.5 * s0 * twice_area;
                const double a_min = (in.face_area_min && in.face_area_min[f] > 0.0)
                    ? in.face_area_min[f]
                    : (use_ts ? (0.2025 * a_norm) : (0.55 * a_norm));
                const double a_max = (in.face_area_max && in.face_area_max[f] > 0.0)
                    ? in.face_area_max[f]
                    : (use_ts ? (4.0 * a_norm) : (1.55 * a_norm));

                double dE_dA = 0.0;
                if (a_ori < a_min) {
                    const double u = (a_min - a_ori) / a_norm;
                    e_guard += wg * u * u;
                    dE_dA -= 2.0 * wg * u / a_norm;
                }
                if (a_ori > a_max) {
                    const double u = (a_ori - a_max) / a_norm;
                    e_guard += wg * u * u;
                    dE_dA += 2.0 * wg * u / a_norm;
                }
                const double a_flip = use_ts ? (0.05 * a_min) : (0.05 * a_norm);
                if (flip_mult > 0.0 && a_ori < a_flip) {
                    const double u = (a_flip - a_ori) / a_norm;
                    e_guard += wg * flip_mult * u * u;
                    dE_dA -= 2.0 * wg * flip_mult * u / a_norm;
                }
                if (out_grad && dE_dA != 0.0) {
                    const double c_area = 0.5 * s0 * dE_dA;
                    for (int i = 0; i < k; ++i) {
                        const int a = face_nodes[start + i];
                        const int b = face_nodes[start + ((i + 1) % k)];
                        const Vec2 p = get_pt(xy, a);
                        const Vec2 q = get_pt(xy, b);
                        add_grad(out_grad, a, cw2(q) * c_area);
                        add_grad(out_grad, b, cw2(p) * (-c_area));
                    }
                }

                if (min_edge > 0.0) {
                    const double inv_me = 1.0 / min_edge;
                    for (int i = 0; i < k; ++i) {
                        const int a = face_nodes[start + i];
                        const int b = face_nodes[start + ((i + 1) % k)];
                        if (a == b) continue;
                        const Vec2 diff = get_pt(xy, a) - get_pt(xy, b);
                        const double len = std::sqrt(dot2(diff, diff) + 1e-24);
                        if (len < min_edge) {
                            const double u = (min_edge - len) * inv_me;
                            e_guard += wg * u * u;
                            if (out_grad) {
                                const Vec2 force = diff * (-2.0 * wg * u * inv_me / len);
                                add_grad(out_grad, a, force);
                                add_grad(out_grad, b, force * (-1.0));
                            }
                        }
                    }
                }
            }

            if (in.prox_pair_count > 0 && in.min_vertex_dist > 0.0) {
                const double min_d = in.min_vertex_dist;
                const double inv_md = 1.0 / min_d;
                for (int p = 0; p < in.prox_pair_count; ++p) {
                    const int u_id = in.prox_a[p];
                    const int v_id = in.prox_b[p];
                    if (u_id < 0 || u_id >= n_nodes || v_id < 0 || v_id >= n_nodes) return 1;
                    if (u_id == v_id) continue;
                    const Vec2 diff = get_pt(xy, u_id) - get_pt(xy, v_id);
                    const double dist = std::sqrt(dot2(diff, diff) + 1e-24);
                    if (dist < min_d) {
                        const double u_val = (min_d - dist) * inv_md;
                        e_guard += wg * u_val * u_val;
                        if (out_grad) {
                            const Vec2 force = diff * (-2.0 * wg * u_val * inv_md / dist);
                            add_grad(out_grad, u_id, force);
                            add_grad(out_grad, v_id, force * (-1.0));
                        }
                    }
                }
            }
            terms[5] = e_guard;
        }

        // ------------------------------------------------------------------
        // Term (5): Fixed canvas box barrier D_pad (normalized by S_ref^2 or r_base^2)
        // ------------------------------------------------------------------
        if (in.w_box > 0.0 && in.box_xmax >= in.box_xmin && in.box_ymax >= in.box_ymin) {
            double e_box = 0.0;
            const double wb = in.w_box * (use_ts ? inv_r_base_sq : inv_s_ref_sq);
            for (int v = 0; v < n_nodes; ++v) {
                const double px = xy[2 * v];
                const double py = xy[2 * v + 1];
                if (px < in.box_xmin) {
                    const double d = in.box_xmin - px;
                    e_box += wb * d * d;
                    if (out_grad) out_grad[2 * v] -= 2.0 * wb * d;
                } else if (px > in.box_xmax) {
                    const double d = px - in.box_xmax;
                    e_box += wb * d * d;
                    if (out_grad) out_grad[2 * v] += 2.0 * wb * d;
                }
                if (py < in.box_ymin) {
                    const double d = in.box_ymin - py;
                    e_box += wb * d * d;
                    if (out_grad) out_grad[2 * v + 1] -= 2.0 * wb * d;
                } else if (py > in.box_ymax) {
                    const double d = py - in.box_ymax;
                    e_box += wb * d * d;
                    if (out_grad) out_grad[2 * v + 1] += 2.0 * wb * d;
                }
            }
            terms[6] = e_box;
        }

        // ------------------------------------------------------------------
        // Term (6): Unfolding freedom anchor to ref_xy (normalized by S_ref^2 or r_base^2)
        // ------------------------------------------------------------------
        if (in.w_anc > 0.0) {
            double e_anc = 0.0;
            const double wa = in.w_anc * (use_ts ? inv_r_base_sq : inv_s_ref_sq);
            for (int v = 0; v < n_nodes; ++v) {
                const double dx = xy[2 * v] - ref_xy[2 * v];
                const double dy = xy[2 * v + 1] - ref_xy[2 * v + 1];
                e_anc += wa * (dx * dx + dy * dy);
                if (out_grad) {
                    out_grad[2 * v] += 2.0 * wa * dx;
                    out_grad[2 * v + 1] += 2.0 * wa * dy;
                }
            }
            terms[7] = e_anc;
        }

        // ------------------------------------------------------------------
        // ABI v2 Extended Terms (8, 9, 10)
        // ------------------------------------------------------------------
        if (v2) {
            // Term (8): Goldilocks band-tolerance distance potential psi_GL
            if (v2->w_goldi > 0.0 && v2->goldi_pair_count > 0) {
                double e_goldi = 0.0;
                const double wg = v2->w_goldi;
                for (int p = 0; p < v2->goldi_pair_count; ++p) {
                    const int u = v2->goldi_u[p];
                    const int v = v2->goldi_v[p];
                    if (u < 0 || u >= n_nodes || v < 0 || v >= n_nodes) return 1;
                    if (u == v) continue;
                    const double wp = v2->goldi_w ? v2->goldi_w[p] : 1.0;
                    if (wp <= 0.0) continue;
                    const double dlo = v2->goldi_dlo[p];
                    const double dhi = v2->goldi_dhi[p];
                    const double dx = xy[2 * u] - xy[2 * v];
                    const double dy = xy[2 * u + 1] - xy[2 * v + 1];
                    const double d = std::sqrt(dx * dx + dy * dy + kRegEpsSq);
                    const double w_eff = wg * wp;
                    if (dlo > 0.0 && d < dlo) {
                        const double u_val = (dlo - d) / dlo;
                        e_goldi += w_eff * u_val * u_val;
                        if (need_grad) {
                            const double coef = -2.0 * w_eff * u_val / (dlo * d);
                            out_grad[2 * u] += coef * dx;
                            out_grad[2 * u + 1] += coef * dy;
                            out_grad[2 * v] -= coef * dx;
                            out_grad[2 * v + 1] -= coef * dy;
                        }
                    }
                    if (dhi > 0.0 && d > dhi) {
                        const double u_val = (d - dhi) / dhi;
                        e_goldi += w_eff * u_val * u_val;
                        if (need_grad) {
                            const double coef = 2.0 * w_eff * u_val / (dhi * d);
                            out_grad[2 * u] += coef * dx;
                            out_grad[2 * u + 1] += coef * dy;
                            out_grad[2 * v] -= coef * dx;
                            out_grad[2 * v + 1] -= coef * dy;
                        }
                    }
                }
                terms[8] = e_goldi;
            }

            // Precompute face arithmetic means once if needed by Term 9a, 9c, or 10.
            const bool need_wedge = (v2->w_wedge > 0.0 && v2->wedge_count > 0);
            const bool need_dih = (v2->w_dih > 0.0 && v2->dih_count > 0);
            const bool need_fan = (v2->w_fan > 0.0 && v2->fan_count > 0);
            const bool need_stag = (v2->w_stag > 0.0 && v2->stag_count > 0 && v2->stag_sigma > 0.0);
            const bool need_means = (need_wedge || need_fan || need_stag);

            if (need_means) {
                for (int f = 0; f < n_faces; ++f) {
                    const int start = face_offsets[f];
                    const int k = face_offsets[f + 1] - start;
                    if (k < 1) {
                        face_mean_x[f] = 0.0;
                        face_mean_y[f] = 0.0;
                    } else {
                        double mx = 0.0, my = 0.0;
                        for (int i = 0; i < k; ++i) {
                            const int vid = face_nodes[start + i];
                            mx += xy[2 * vid];
                            my += xy[2 * vid + 1];
                        }
                        const double inv_k = 1.0 / static_cast<double>(k);
                        face_mean_x[f] = mx * inv_k;
                        face_mean_y[f] = my * inv_k;
                    }
                }
                if (need_grad) {
                    std::fill(face_mean_gx.begin(), face_mean_gx.end(), 0.0);
                    std::fill(face_mean_gy.begin(), face_mean_gy.end(), 0.0);
                }
            }

            // Term (9): Shared-vertex wedge + dihedral edge flip + target fan
            double e_hinge = 0.0;

            // (9a) Shared-1-vertex angular wedge fan repulsion
            if (need_wedge) {
                for (int m = 0; m < v2->wedge_count; ++m) {
                    const int v = v2->wedge_v[m];
                    const int fa = v2->wedge_fa[m];
                    const int fb = v2->wedge_fb[m];
                    if (v < 0 || v >= n_nodes || fa < 0 || fa >= n_faces || fb < 0 || fb >= n_faces) {
                        return 1;
                    }
                    const double wm = v2->wedge_w ? v2->wedge_w[m] : 1.0;
                    if (wm <= 0.0) continue;
                    const int ka = face_offsets[fa + 1] - face_offsets[fa];
                    const int kb = face_offsets[fb + 1] - face_offsets[fb];
                    if (ka < 1 || kb < 1) continue;

                    const double vx = xy[2 * v];
                    const double vy = xy[2 * v + 1];
                    const double dax = face_mean_x[fa] - vx;
                    const double day = face_mean_y[fa] - vy;
                    const double dbx = face_mean_x[fb] - vx;
                    const double dby = face_mean_y[fb] - vy;
                    const double la = std::sqrt(dax * dax + day * day + kRegEpsSq);
                    const double lb = std::sqrt(dbx * dbx + dby * dby + kRegEpsSq);
                    const double bax = dax / la;
                    const double bay = day / la;
                    const double bbx = dbx / lb;
                    const double bby = dby / lb;
                    const double s = bax * bbx + bay * bby;
                    const double u_val = s - v2->wedge_cos_thr[m];
                    if (u_val > 0.0) {
                        const double w_eff = v2->w_wedge * wm;
                        e_hinge += w_eff * u_val * u_val;
                        if (need_grad) {
                            const double ca = (2.0 * w_eff * u_val) / la;
                            const double cb = (2.0 * w_eff * u_val) / lb;
                            const double gax = ca * (bbx - s * bax);
                            const double gay = ca * (bby - s * bay);
                            const double gbx = cb * (bax - s * bbx);
                            const double gby = cb * (bay - s * bby);
                            face_mean_gx[fa] += gax;
                            face_mean_gy[fa] += gay;
                            face_mean_gx[fb] += gbx;
                            face_mean_gy[fb] += gby;
                            out_grad[2 * v] -= (gax + gbx);
                            out_grad[2 * v + 1] -= (gay + gby);
                        }
                    }
                }
            }

            // (9b) Shared-edge dihedral reflection energy (full quotient-rule gradient)
            if (need_dih) {
                const double eps_h = v2->dih_eps_h;
                const double wd = v2->w_dih;
                for (int m = 0; m < v2->dih_count; ++m) {
                    const int u = v2->dih_u[m];
                    const int w = v2->dih_w[m];
                    const int fa = v2->dih_fa[m];
                    const int fb = v2->dih_fb[m];
                    if (u < 0 || u >= n_nodes || w < 0 || w >= n_nodes ||
                        fa < 0 || fa >= n_faces || fb < 0 || fb >= n_faces) {
                        return 1;
                    }
                    if (u == w) continue;
                    const double s_ab = v2->dih_sign ? v2->dih_sign[m] : 1.0;
                    const double ux = xy[2 * u], uy = xy[2 * u + 1];
                    const double ex = xy[2 * w] - ux;
                    const double ey = xy[2 * w + 1] - uy;
                    const double l2 = ex * ex + ey * ey + kRegEpsSq;
                    const double inv_l2 = 1.0 / l2;

                    const int pair_faces[2] = {fa, fb};
                    const double pair_signs[2] = {-s_ab, +s_ab};
                    for (int side = 0; side < 2; ++side) {
                        const int f = pair_faces[side];
                        const double sigma_q = pair_signs[side];
                        const int start = face_offsets[f];
                        const int stop = face_offsets[f + 1];
                        for (int idx = start; idx < stop; ++idx) {
                            const int q = face_nodes[idx];
                            if (q == u || q == w) continue;
                            const double rx = xy[2 * q] - ux;
                            const double ry = xy[2 * q + 1] - uy;
                            const double h = (ex * ry - ey * rx) * inv_l2;
                            const double t = sigma_q * h + eps_h;
                            if (t > 0.0) {
                                e_hinge += wd * t * t;
                                if (need_grad) {
                                    const double cq_l2 = (2.0 * wd * t * sigma_q) * inv_l2;
                                    const double gqx = cq_l2 * (-ey);
                                    const double gqy = cq_l2 * (ex);
                                    const double gwx = cq_l2 * (ry - 2.0 * h * ex);
                                    const double gwy = cq_l2 * (-rx - 2.0 * h * ey);
                                    out_grad[2 * q] += gqx;
                                    out_grad[2 * q + 1] += gqy;
                                    out_grad[2 * w] += gwx;
                                    out_grad[2 * w + 1] += gwy;
                                    out_grad[2 * u] -= (gqx + gwx);
                                    out_grad[2 * u + 1] -= (gqy + gwy);
                                }
                            }
                        }
                    }
                }
            }

            // (9c) Move H2-A target angular wedge guidance E_fan
            if (need_fan) {
                const double cos_tol = v2->fan_cos_tol;
                const double wf = v2->w_fan;
                for (int m = 0; m < v2->fan_count; ++m) {
                    const int f = v2->fan_f[m];
                    const int v = v2->fan_v[m];
                    if (f < 0 || f >= n_faces || v < 0 || v >= n_nodes) return 1;
                    const int kf = face_offsets[f + 1] - face_offsets[f];
                    if (kf < 1) continue;
                    const double dx = face_mean_x[f] - xy[2 * v];
                    const double dy = face_mean_y[f] - xy[2 * v + 1];
                    const double lf = std::sqrt(dx * dx + dy * dy + kRegEpsSq);
                    const double bx = dx / lf;
                    const double by = dy / lf;
                    const double ex_t = v2->fan_ex[m];
                    const double ey_t = v2->fan_ey[m];
                    const double s = bx * ex_t + by * ey_t;
                    const double u_val = cos_tol - s;
                    if (u_val > 0.0) {
                        e_hinge += wf * u_val * u_val;
                        if (need_grad) {
                            const double c = (-2.0 * wf * u_val) / lf;
                            const double gx = c * (ex_t - s * bx);
                            const double gy = c * (ey_t - s * by);
                            face_mean_gx[f] += gx;
                            face_mean_gy[f] += gy;
                            out_grad[2 * v] -= gx;
                            out_grad[2 * v + 1] -= gy;
                        }
                    }
                }
            }
            terms[9] = e_hinge;

            // Term (10): 4-azimuth oblique-projection centroid staggering (M_theta^T chain rule)
            if (need_stag) {
                double e_stag = 0.0;
                const double elev_deg = (in.elevation_deg > 0.0) ? in.elevation_deg : 35.0;
                const double pitch = elev_deg * (kPi / 180.0);
                const double sin_p = std::sin(pitch);
                const double z_scale = std::cos(pitch) * in.delta_vis * s_ref;
                const double ws = v2->w_stag;
                const double sigma = v2->stag_sigma;

                double ma[4], mb[4], md[4], me[4];
                for (int az = 0; az < 4; ++az) {
                    const double yaw = kAzimuthsDeg[az] * (kPi / 180.0);
                    ma[az] = -std::sin(yaw);
                    mb[az] = std::cos(yaw);
                    md[az] = -std::cos(yaw) * sin_p;
                    me[az] = -std::sin(yaw) * sin_p;
                }

                for (int m = 0; m < v2->stag_count; ++m) {
                    const int u = v2->stag_u[m];
                    const int v = v2->stag_v[m];
                    if (u < 0 || u >= n_faces || v < 0 || v >= n_faces) return 1;
                    const int ku = face_offsets[u + 1] - face_offsets[u];
                    const int kv = face_offsets[v + 1] - face_offsets[v];
                    if (ku < 1 || kv < 1) continue;
                    const double rmin = (v2->stag_rmin && v2->stag_rmin[m] > 0.0)
                        ? v2->stag_rmin[m]
                        : std::min(rad_arr[u], rad_arr[v]);
                    const double r_stag = sigma * rmin;
                    if (r_stag <= 1e-12) continue;
                    const double inv_r_stag = 1.0 / r_stag;

                    const double dx = face_mean_x[u] - face_mean_x[v];
                    const double dy = face_mean_y[u] - face_mean_y[v];
                    const double z_shift = z_scale * (in.face_z[u] - in.face_z[v]);

                    for (int az = 0; az < 4; ++az) {
                        const double qx = ma[az] * dx + mb[az] * dy;
                        const double qy = md[az] * dx + me[az] * dy + z_shift;
                        const double rho = std::sqrt(qx * qx + qy * qy + kRegEpsSq);
                        const double t = 1.0 - rho * inv_r_stag;
                        if (t > 0.0) {
                            e_stag += 0.25 * ws * t * t;
                            if (need_grad) {
                                const double c = -0.5 * ws * t * inv_r_stag / rho;
                                const double fx = c * (ma[az] * qx + md[az] * qy);
                                const double fy = c * (mb[az] * qx + me[az] * qy);
                                face_mean_gx[u] += fx;
                                face_mean_gy[u] += fy;
                                face_mean_gx[v] -= fx;
                                face_mean_gy[v] -= fy;
                            }
                        }
                    }
                }
                terms[10] = e_stag;
            }

            // Scatter accumulated face-centroid gradients to incident vertices (1 / k_f).
            if (need_means && need_grad) {
                for (int f = 0; f < n_faces; ++f) {
                    const double gx = face_mean_gx[f];
                    const double gy = face_mean_gy[f];
                    if (gx == 0.0 && gy == 0.0) continue;
                    const int start = face_offsets[f];
                    const int k = face_offsets[f + 1] - start;
                    if (k < 1) continue;
                    const double inv_k = 1.0 / static_cast<double>(k);
                    const double vx = gx * inv_k;
                    const double vy = gy * inv_k;
                    for (int i = 0; i < k; ++i) {
                        const int vid = face_nodes[start + i];
                        out_grad[2 * vid] += vx;
                        out_grad[2 * vid + 1] += vy;
                    }
                }
            }
        }

        // ------------------------------------------------------------------
        // ABI v3 Extended Terms (11, 12, 13, 14): Selective Oblique Pillars
        // ------------------------------------------------------------------
        if (v3) {
            // Term (11): Charbonnier verticality sparsity + soft/hard tilt angle barrier
            if (v3->seg_count > 0 && (
                    v3->w_vert_default > 0.0 || v3->seg_w_vert != nullptr ||
                    v3->w_tilt_soft > 0.0 || v3->w_tilt_hard > 0.0)) {
                double e_tilt = 0.0;
                const double r_base_tilt = (v2->r_base > 0.0) ? v2->r_base : s_ref;
                const double inv_r_base_tilt = 1.0 / r_base_tilt;
                const double eps_sp = (v3->eps_sparsity > 0.0)
                    ? v3->eps_sparsity
                    : (0.02 * r_base_tilt);
                const double eps_sp_sq = eps_sp * eps_sp;
                const double t_soft = v3->tan_alpha_soft;
                const double t_cap = v3->tan_alpha_cap;
                const bool has_tilt = (t_cap > 0.0) &&
                    (v3->w_tilt_soft > 0.0 || v3->w_tilt_hard > 0.0);
                const double inv_tcap = has_tilt ? (1.0 / t_cap) : 0.0;
                const double inv_tcap_sq = inv_tcap * inv_tcap;

                for (int s = 0; s < v3->seg_count; ++s) {
                    const int a = v3->seg_a[s];
                    const int b = v3->seg_b[s];
                    if (a < 0 || a >= n_nodes || b < 0 || b >= n_nodes) return 1;
                    const double dz = v3->seg_dz[s];
                    if (!(dz > 0.0) || !std::isfinite(dz)) return 1;
                    if (a == b) continue;

                    const double dx = xy[2 * b] - xy[2 * a];
                    const double dy = xy[2 * b + 1] - xy[2 * a + 1];
                    const double d2 = dx * dx + dy * dy;
                    double g_coef = 0.0;

                    const double wv = v3->seg_w_vert ? v3->seg_w_vert[s] : v3->w_vert_default;
                    if (wv > 0.0) {
                        const double sp = std::sqrt(d2 + eps_sp_sq);
                        const double wv_scaled = wv * inv_r_base_tilt;
                        e_tilt += wv_scaled * (sp - eps_sp);
                        if (need_grad) {
                            g_coef += wv_scaled / sp;
                        }
                    }

                    if (has_tilt) {
                        const double rs = std::sqrt(d2 + kRegEpsSq);
                        const double inv_dz = 1.0 / dz;
                        const double ts = rs * inv_dz;
                        if (v3->w_tilt_soft > 0.0 && ts > t_soft) {
                            const double diff_s = ts - t_soft;
                            const double u = diff_s * inv_tcap;
                            e_tilt += v3->w_tilt_soft * u * u;
                            if (need_grad) {
                                g_coef += (2.0 * v3->w_tilt_soft * diff_s * inv_tcap_sq * inv_dz) / rs;
                            }
                        }
                        if (v3->w_tilt_hard > 0.0 && ts > t_cap) {
                            const double diff_h = ts - t_cap;
                            const double u = diff_h * inv_tcap;
                            e_tilt += v3->w_tilt_hard * u * u;
                            if (need_grad) {
                                g_coef += (2.0 * v3->w_tilt_hard * diff_h * inv_tcap_sq * inv_dz) / rs;
                            }
                        }
                    }

                    if (need_grad && g_coef != 0.0) {
                        const double gx = g_coef * dx;
                        const double gy = g_coef * dy;
                        out_grad[2 * b] += gx;
                        out_grad[2 * b + 1] += gy;
                        out_grad[2 * a] -= gx;
                        out_grad[2 * a + 1] -= gy;
                    }
                }
                terms[11] = e_tilt;
            }

            // Term (12): Unequal-Z harmonic-scaled 3-point pillar smoothness
            if (v3->smooth_count > 0 && v3->w_smooth > 0.0) {
                double e_smooth = 0.0;
                const double ws = v3->w_smooth;
                for (int m = 0; m < v3->smooth_count; ++m) {
                    const int a = v3->smooth_a[m];
                    const int b = v3->smooth_b[m];
                    const int c = v3->smooth_c[m];
                    if (a < 0 || a >= n_nodes || b < 0 || b >= n_nodes || c < 0 || c >= n_nodes) {
                        return 1;
                    }
                    const double coeff = ws * (v3->smooth_coeff ? v3->smooth_coeff[m] : 1.0);
                    if (coeff <= 0.0) continue;
                    const double lam = v3->smooth_lam[m];
                    const double oml = 1.0 - lam;
                    const double ex = xy[2 * b] - oml * xy[2 * a] - lam * xy[2 * c];
                    const double ey = xy[2 * b + 1] - oml * xy[2 * a + 1] - lam * xy[2 * c + 1];
                    e_smooth += coeff * (ex * ex + ey * ey);
                    if (need_grad) {
                        const double gx = 2.0 * coeff * ex;
                        const double gy = 2.0 * coeff * ey;
                        out_grad[2 * b] += gx;
                        out_grad[2 * b + 1] += gy;
                        out_grad[2 * a] -= oml * gx;
                        out_grad[2 * a + 1] -= oml * gy;
                        out_grad[2 * c] -= lam * gx;
                        out_grad[2 * c + 1] -= lam * gy;
                    }
                }
                terms[12] = e_smooth;
            }

            // Term (13): Degree-normalized cluster parallel oblique pillar coherence
            if (v3->coh_count > 0 && v3->w_cohere > 0.0) {
                double e_coh = 0.0;
                const double wc = v3->w_cohere;
                for (int m = 0; m < v3->coh_count; ++m) {
                    const int a1 = v3->coh_a1[m];
                    const int b1 = v3->coh_b1[m];
                    const int a2 = v3->coh_a2[m];
                    const int b2 = v3->coh_b2[m];
                    if (a1 < 0 || a1 >= n_nodes || b1 < 0 || b1 >= n_nodes ||
                        a2 < 0 || a2 >= n_nodes || b2 < 0 || b2 >= n_nodes) {
                        return 1;
                    }
                    const double dz1 = v3->coh_dz1[m];
                    const double dz2 = v3->coh_dz2[m];
                    if (!(dz1 > 0.0) || !(dz2 > 0.0) || !std::isfinite(dz1) || !std::isfinite(dz2)) {
                        return 1;
                    }
                    const double c12 = wc * (v3->coh_coeff ? v3->coh_coeff[m] : 1.0);
                    if (c12 <= 0.0) continue;
                    const double inv_dz1 = 1.0 / dz1;
                    const double inv_dz2 = 1.0 / dz2;
                    const double rx = (xy[2 * b1] - xy[2 * a1]) * inv_dz1
                                    - (xy[2 * b2] - xy[2 * a2]) * inv_dz2;
                    const double ry = (xy[2 * b1 + 1] - xy[2 * a1 + 1]) * inv_dz1
                                    - (xy[2 * b2 + 1] - xy[2 * a2 + 1]) * inv_dz2;
                    e_coh += c12 * (rx * rx + ry * ry);
                    if (need_grad) {
                        const double g1 = 2.0 * c12 * inv_dz1;
                        const double g2 = 2.0 * c12 * inv_dz2;
                        const double g1x = g1 * rx, g1y = g1 * ry;
                        const double g2x = g2 * rx, g2y = g2 * ry;
                        out_grad[2 * b1] += g1x;
                        out_grad[2 * b1 + 1] += g1y;
                        out_grad[2 * a1] -= g1x;
                        out_grad[2 * a1 + 1] -= g1y;
                        out_grad[2 * b2] -= g2x;
                        out_grad[2 * b2 + 1] -= g2y;
                        out_grad[2 * a2] += g2x;
                        out_grad[2 * a2 + 1] += g2y;
                    }
                }
                terms[13] = e_coh;
            }

            // Term (14): Strict (t in (0,1)) & Boundary (t in {0,1}) 3D piercing avoidance
            //            Reuses 16 evenly-spaced axes (+/- 32 dirs) from axes_2d with per-face cache.
            if (v3->pierce_count > 0 && v3->w_pierce > 0.0) {
                active_faces_pierce.clear();
                for (int m = 0; m < v3->pierce_count; ++m) {
                    const int a = v3->pierce_a[m];
                    const int b = v3->pierce_b[m];
                    const int f = v3->pierce_face[m];
                    const double t_val = v3->pierce_t[m];
                    if (a < 0 || a >= n_nodes || b < 0 || b >= n_nodes ||
                        f < 0 || f >= n_faces || !std::isfinite(t_val)) {
                        for (int af : active_faces_pierce) active_mark_pierce[af] = 0;
                        return 1;
                    }
                    const int k = face_offsets[f + 1] - face_offsets[f];
                    if (k < 3) continue;
                    if (!active_mark_pierce[f]) {
                        active_mark_pierce[f] = 1;
                        active_faces_pierce.push_back(f);
                    }
                }

                if (!active_faces_pierce.empty()) {
                    const int Kprc = n_axes_pierce;
                    const int n_dir_prc = 2 * Kprc;

                    // Precompute support intervals & vertex softmax weights once per active face.
                    for (int f : active_faces_pierce) {
                        const int start = face_offsets[f];
                        const int k = face_offsets[f + 1] - start;
                        const double tau = tau_arr[f];
                        const double inv_tau = 1.0 / tau;
                        for (int i = 0; i < k; ++i) {
                            const int vid = face_nodes[start + i];
                            tmp_fx[i] = xy[2 * vid];
                            tmp_fy[i] = xy[2 * vid + 1];
                        }
                        const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(Kprc);
                        const std::size_t w_base = static_cast<std::size_t>(start) * static_cast<std::size_t>(Kprc);
                        if (need_grad) {
                            std::fill_n(low_grad_pierce.data() + f_base, Kprc, 0.0);
                            std::fill_n(high_grad_pierce.data() + f_base, Kprc, 0.0);
                        }

                        for (int axis = 0; axis < Kprc; ++axis) {
                            const Vec2& u = axes_2d[pierce_axis_idx[axis]];
                            const double ax = u.x;
                            const double ay = u.y;
                            double pmin = tmp_fx[0] * ax + tmp_fy[0] * ay;
                            double pmax = pmin;
                            tmp_proj[0] = pmin;
                            for (int i = 1; i < k; ++i) {
                                const double pr = tmp_fx[i] * ax + tmp_fy[i] * ay;
                                tmp_proj[i] = pr;
                                if (pr < pmin) pmin = pr;
                                else if (pr > pmax) pmax = pr;
                            }
                            double sl = 0.0, sh = 0.0;
                            if (need_grad) {
                                double* lw = low_w_pierce.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                double* hw = high_w_pierce.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                for (int i = 0; i < k; ++i) {
                                    const double dl = (pmin - tmp_proj[i]) * inv_tau;
                                    const double dh = (tmp_proj[i] - pmax) * inv_tau;
                                    const double wl = (dl == 0.0) ? 1.0 : ((dl > -36.0) ? std::exp(dl) : 0.0);
                                    const double wh = (dh == 0.0) ? 1.0 : ((dh > -36.0) ? std::exp(dh) : 0.0);
                                    lw[i] = wl;
                                    hw[i] = wh;
                                    sl += wl;
                                    sh += wh;
                                }
                                const double inv_sl = 1.0 / sl;
                                const double inv_sh = 1.0 / sh;
                                for (int i = 0; i < k; ++i) {
                                    lw[i] *= inv_sl;
                                    hw[i] *= inv_sh;
                                }
                            } else {
                                for (int i = 0; i < k; ++i) {
                                    const double dl = (pmin - tmp_proj[i]) * inv_tau;
                                    const double dh = (tmp_proj[i] - pmax) * inv_tau;
                                    if (dl == 0.0) sl += 1.0;
                                    else if (dl > -36.0) sl += std::exp(dl);
                                    if (dh == 0.0) sh += 1.0;
                                    else if (dh > -36.0) sh += std::exp(dh);
                                }
                            }
                            low_pierce[f_base + axis] = pmin - tau * std::log(sl);
                            high_pierce[f_base + axis] = pmax + tau * std::log(sh);
                        }
                    }

                    double e_pierce = 0.0;
                    const double wp = v3->w_pierce;
                    for (int m = 0; m < v3->pierce_count; ++m) {
                        const int f = v3->pierce_face[m];
                        if (!active_mark_pierce[f]) continue;
                        const int a = v3->pierce_a[m];
                        const int b = v3->pierce_b[m];
                        const double t_val = v3->pierce_t[m];
                        const double omt = 1.0 - t_val;
                        const double xs = omt * xy[2 * a] + t_val * xy[2 * b];
                        const double ys = omt * xy[2 * a + 1] + t_val * xy[2 * b + 1];

                        const double rf = rad_arr[f];
                        const double margin = v3->pierce_margin
                            ? v3->pierce_margin[m]
                            : (0.08 * rf);
                        const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(Kprc);

                        double g_max = -1e100;
                        for (int axis = 0; axis < Kprc; ++axis) {
                            const Vec2& u = axes_2d[pierce_axis_idx[axis]];
                            const double proj_x = u.x * xs + u.y * ys;
                            const double g1 = proj_x - high_pierce[f_base + axis] - margin;
                            const double g2 = low_pierce[f_base + axis] - proj_x - margin;
                            tmp_gaps[2 * axis] = g1;
                            tmp_gaps[2 * axis + 1] = g2;
                            if (g1 > g_max) g_max = g1;
                            if (g2 > g_max) g_max = g2;
                        }
                        if (g_max >= 0.0) continue;

                        const double tau_ax = tau_arr[f];
                        const double inv_tau_ax = 1.0 / tau_ax;
                        double sum_w = 0.0;
                        for (int d = 0; d < n_dir_prc; ++d) {
                            const double diff = (tmp_gaps[d] - g_max) * inv_tau_ax;
                            const double wd = (diff == 0.0) ? 1.0 : ((diff > -36.0) ? std::exp(diff) : 0.0);
                            tmp_gap_w[d] = wd;
                            sum_w += wd;
                        }
                        const double g_smooth = g_max + tau_ax * std::log(sum_w);
                        const double depth = -g_smooth;
                        if (depth > 0.0) {
                            const double denom = std::max(rf * rf, 1e-12);
                            e_pierce += wp * (depth * depth) / denom;
                            if (need_grad) {
                                const double c_over_sum = (2.0 * wp * depth / denom) / sum_w;
                                double gx_s = 0.0;
                                double gy_s = 0.0;
                                for (int axis = 0; axis < Kprc; ++axis) {
                                    const double w1 = tmp_gap_w[2 * axis];
                                    const double w2 = tmp_gap_w[2 * axis + 1];
                                    if (w1 == 0.0 && w2 == 0.0) continue;
                                    const Vec2& u = axes_2d[pierce_axis_idx[axis]];
                                    if (w1 > 0.0) {
                                        const double f1 = c_over_sum * w1;
                                        gx_s -= f1 * u.x;
                                        gy_s -= f1 * u.y;
                                        high_grad_pierce[f_base + axis] += f1;
                                    }
                                    if (w2 > 0.0) {
                                        const double f2 = c_over_sum * w2;
                                        gx_s += f2 * u.x;
                                        gy_s += f2 * u.y;
                                        low_grad_pierce[f_base + axis] -= f2;
                                    }
                                }
                                out_grad[2 * a] += omt * gx_s;
                                out_grad[2 * a + 1] += omt * gy_s;
                                out_grad[2 * b] += t_val * gx_s;
                                out_grad[2 * b + 1] += t_val * gy_s;
                            }
                        }
                    }
                    terms[14] = e_pierce;

                    // Scatter accumulated face support gradients to face vertices once per active face.
                    if (need_grad) {
                        for (int f : active_faces_pierce) {
                            const int start = face_offsets[f];
                            const int k = face_offsets[f + 1] - start;
                            const std::size_t f_base = static_cast<std::size_t>(f) * static_cast<std::size_t>(Kprc);
                            const std::size_t w_base = static_cast<std::size_t>(start) * static_cast<std::size_t>(Kprc);
                            for (int axis = 0; axis < Kprc; ++axis) {
                                const double lg = low_grad_pierce[f_base + axis];
                                const double hg = high_grad_pierce[f_base + axis];
                                if (lg == 0.0 && hg == 0.0) continue;
                                const Vec2& u = axes_2d[pierce_axis_idx[axis]];
                                const double ax = u.x;
                                const double ay = u.y;
                                const double* lw = low_w_pierce.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                const double* hw = high_w_pierce.data() + w_base + static_cast<std::size_t>(axis) * static_cast<std::size_t>(k);
                                for (int i = 0; i < k; ++i) {
                                    const double coef = lg * lw[i] + hg * hw[i];
                                    const int vid = face_nodes[start + i];
                                    out_grad[2 * vid] += coef * ax;
                                    out_grad[2 * vid + 1] += coef * ay;
                                }
                            }
                        }
                    }
                }
                for (int f : active_faces_pierce) active_mark_pierce[f] = 0;
            }
        }

        // Enforce strictly zero gradient on all frozen vertices.
        if (out_grad) {
            for (int v = 0; v < n_nodes; ++v) {
                if (frozen_mask[v]) {
                    out_grad[2 * v] = 0.0;
                    out_grad[2 * v + 1] = 0.0;
                }
            }
        }

        const int n_terms_out = v3 ? 15 : (v2 ? 11 : 8);
        double total = 0.0;
        for (int i = 0; i < n_terms_out; ++i) {
            total += terms[i];
            if (out_terms) out_terms[i] = terms[i];
        }
        if (out_energy) *out_energy = total;
        return 0;
    }
};

} // namespace

extern "C" {

CO_UNFOLD_EXPORT int co_unfold_abi_version() noexcept {
    return 3;
}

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
) noexcept {
    if (n_nodes < 1 || n_faces < 0 || !face_offsets || !ref_xy ||
        !(s_ref > 0.0) || !std::isfinite(s_ref) ||
        n_dirs_2d < 4 || n_dirs_proj < 4) {
        return nullptr;
    }
    const std::int32_t total = face_offsets[n_faces];
    if (face_offsets[0] != 0 || total < 0) return nullptr;
    if (total > 0 && !face_nodes) return nullptr;
    for (int f = 0; f < n_faces; ++f) {
        if (face_offsets[f + 1] < face_offsets[f]) return nullptr;
    }
    for (int i = 0; i < total; ++i) {
        if (face_nodes[i] < 0 || face_nodes[i] >= n_nodes) return nullptr;
    }
    try {
        return new CoUnfoldContext(
            n_nodes, n_faces, face_offsets, face_nodes,
            ref_xy, frozen_mask, s_ref, n_dirs_2d, n_dirs_proj
        );
    } catch (...) {
        return nullptr;
    }
}

CO_UNFOLD_EXPORT void co_unfold_destroy(void* handle) noexcept {
    delete static_cast<CoUnfoldContext*>(handle);
}

CO_UNFOLD_EXPORT int co_unfold_evaluate(
    void* handle,
    const CoUnfoldEvalInput* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept {
    if (!handle || !input) return 1;
    try {
        return static_cast<CoUnfoldContext*>(handle)->evaluate(
            *input, out_energy, out_grad, out_terms
        );
    } catch (...) {
        return 2;
    }
}

CO_UNFOLD_EXPORT int co_unfold_update_rings(
    void* handle,
    const std::int32_t* new_face_nodes,
    const double* face_target_area
) noexcept {
    if (!handle) return 1;
    try {
        return static_cast<CoUnfoldContext*>(handle)->update_rings(
            new_face_nodes, face_target_area
        );
    } catch (...) {
        return 2;
    }
}

CO_UNFOLD_EXPORT int co_unfold_evaluate_v2(
    void* handle,
    const CoUnfoldEvalInputV2* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept {
    if (!handle || !input) return 1;
    try {
        return static_cast<CoUnfoldContext*>(handle)->evaluate_v2(
            *input, out_energy, out_grad, out_terms
        );
    } catch (...) {
        return 2;
    }
}

CO_UNFOLD_EXPORT int co_unfold_evaluate_v3(
    void* handle,
    const CoUnfoldEvalInputV3* input,
    double* out_energy,
    double* out_grad,
    double* out_terms
) noexcept {
    if (!handle || !input) return 1;
    try {
        return static_cast<CoUnfoldContext*>(handle)->evaluate_v3(
            *input, out_energy, out_grad, out_terms
        );
    } catch (...) {
        return 2;
    }
}

} // extern "C"
