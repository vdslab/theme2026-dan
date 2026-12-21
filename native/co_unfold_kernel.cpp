#include "co_unfold_kernel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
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

    // Precomputed unit direction axes on [0, pi) (each axis covers +u and -u -> 2 * n_axes directions)
    std::vector<Vec2> axes_2d;
    std::vector<Vec2> axes_proj;

    // Reusable evaluation scratch buffers (zero heap allocations in hot path)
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
          aabb_mark_2d(n_faces_, 0),
          f_xmin(n_faces_, 0.0),
          f_xmax(n_faces_, 0.0),
          f_ymin(n_faces_, 0.0),
          f_ymax(n_faces_, 0.0),
          active_mark_2d(n_faces_, 0),
          active_mark_can(n_faces_, 0) {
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

        tmp_fx.assign(max_face_deg, 0.0);
        tmp_fy.assign(max_face_deg, 0.0);
        tmp_proj.assign(max_face_deg, 0.0);
        const int max_dirs = 2 * std::max(n_axes_2d, n_axes_proj);
        tmp_gaps.assign(max_dirs, 0.0);
        tmp_gap_w.assign(max_dirs, 0.0);
    }

    int evaluate(
        const CoUnfoldEvalInput& in,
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

        if (out_grad) {
            std::fill(out_grad, out_grad + 2 * n_nodes, 0.0);
        }
        std::array<double, 8> terms = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        const double* xy = in.xy;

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
                const double pad = margin + face_lse_pad[a] + face_lse_pad[b];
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
            const bool need_grad = (out_grad != nullptr);
            for (int f : active_faces_2d) {
                const int start = face_offsets[f];
                const int k = face_offsets[f + 1] - start;
                const double tau = face_tau[f];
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
                            const double wl = (dl > -36.0) ? std::exp(dl) : 0.0;
                            const double wh = (dh > -36.0) ? std::exp(dh) : 0.0;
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
                            if (dl > -36.0) sl += std::exp(dl);
                            if (dh > -36.0) sh += std::exp(dh);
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

                const double ra = ref_radius[a], rb = ref_radius[b];
                const double denom = std::max(ra * ra + rb * rb, 1e-12);
                const double tau_ax = std::max(0.01 * std::sqrt(denom), 1e-9);
                const double inv_tau_ax = 1.0 / tau_ax;
                double sum_w = 0.0;
                for (int d = 0; d < n_dir_2d; ++d) {
                    const double diff = (tmp_gaps[d] - best) * inv_tau_ax;
                    const double wd = (diff > -36.0) ? std::exp(diff) : 0.0;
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
                        const double wt = w_f * in.w_tgt * inv_s_ref_sq;
                        e_tgt += 0.5 * wt * (dx * dx + dy * dy);
                        g_mean.x += wt * dx;
                        g_mean.y += wt * dy;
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
                        const double wg = w_f * in.w_grid;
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
                const bool need_grad = (out_grad != nullptr);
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
                        const double tau = face_tau[f];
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
                                    const double wl = (dl > -36.0) ? std::exp(dl) : 0.0;
                                    const double wh = (dh > -36.0) ? std::exp(dh) : 0.0;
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
                                    if (dl > -36.0) sl += std::exp(dl);
                                    if (dh > -36.0) sh += std::exp(dh);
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

                        const double ru = ref_radius[u], rv = ref_radius[v];
                        const double denom = std::max(ru * ru + rv * rv, 1e-12);
                        const double tau_ax = std::max(0.01 * std::sqrt(denom), 1e-9);
                        const double inv_tau_ax = 1.0 / tau_ax;
                        double sum_w = 0.0;
                        for (int d = 0; d < n_dir_proj; ++d) {
                            const double diff = (tmp_gaps[d] - best) * inv_tau_ax;
                            const double wd = (diff > -36.0) ? std::exp(diff) : 0.0;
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
                    const double target_area = (in.face_target_area && in.face_target_area[f] > 0.0)
                        ? in.face_target_area[f]
                        : ref_abs_area[f];
                    if (target_area > 1e-12 && reg_sin_factor[f] > 1e-12) {
                        const double r_reg = std::sqrt(2.0 * target_area / reg_sin_factor[f]);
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
                if (k < 3 || ref_abs_area[f] <= 1e-12) continue;

                double twice_area = 0.0;
                for (int i = 0; i < k; ++i) {
                    const int a = face_nodes[start + i];
                    const int b = face_nodes[start + ((i + 1) % k)];
                    twice_area += cross2(get_pt(xy, a), get_pt(xy, b));
                }
                const double s0 = init_sign[f];
                const double a_ori = 0.5 * s0 * twice_area;
                const double a_ref = ref_abs_area[f];
                const double a_min = (in.face_area_min && in.face_area_min[f] > 0.0)
                    ? in.face_area_min[f] : (0.55 * a_ref);
                const double a_max = (in.face_area_max && in.face_area_max[f] > 0.0)
                    ? in.face_area_max[f] : (1.55 * a_ref);

                double dE_dA = 0.0;
                if (a_ori < a_min) {
                    const double u = (a_min - a_ori) / a_ref;
                    e_guard += wg * u * u;
                    dE_dA -= 2.0 * wg * u / a_ref;
                }
                if (a_ori > a_max) {
                    const double u = (a_ori - a_max) / a_ref;
                    e_guard += wg * u * u;
                    dE_dA += 2.0 * wg * u / a_ref;
                }
                const double a_flip = 0.05 * a_ref;
                if (flip_mult > 0.0 && a_ori < a_flip) {
                    const double u = (a_flip - a_ori) / a_ref;
                    e_guard += wg * flip_mult * u * u;
                    dE_dA -= 2.0 * wg * flip_mult * u / a_ref;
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
        // Term (5): Fixed canvas box barrier D_pad (normalized by S_ref^2)
        // ------------------------------------------------------------------
        if (in.w_box > 0.0 && in.box_xmax >= in.box_xmin && in.box_ymax >= in.box_ymin) {
            double e_box = 0.0;
            const double wb = in.w_box * inv_s_ref_sq;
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
        // Term (6): Unfolding freedom anchor to ref_xy (normalized by S_ref^2)
        // ------------------------------------------------------------------
        if (in.w_anc > 0.0) {
            double e_anc = 0.0;
            const double wa = in.w_anc * inv_s_ref_sq;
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

        // Enforce strictly zero gradient on all frozen vertices.
        if (out_grad) {
            for (int v = 0; v < n_nodes; ++v) {
                if (frozen_mask[v]) {
                    out_grad[2 * v] = 0.0;
                    out_grad[2 * v + 1] = 0.0;
                }
            }
        }

        double total = 0.0;
        for (int i = 0; i < 8; ++i) {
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
    return 1;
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

} // extern "C"
