#include "compact_search.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
using Layers = std::vector<std::int32_t>;
constexpr double tolerance = 1e-9;
constexpr int move_retry_limit = 4;

// ---------------- Fast 2D simple-polygon overlap geometry ----------------

inline double cross2(double ax, double ay, double bx, double by) noexcept {
    return ax * by - ay * bx;
}

double dist_point_to_segment_sq(
    double px, double py, double x0, double y0, double x1, double y1
) noexcept {
    const double dx = x1 - x0;
    const double dy = y1 - y0;
    const double len_sq = dx * dx + dy * dy;
    if (len_sq <= 0.0) {
        const double ux = px - x0, uy = py - y0;
        return ux * ux + uy * uy;
    }
    double t = ((px - x0) * dx + (py - y0) * dy) / len_sq;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    const double cx = x0 + t * dx - px;
    const double cy = y0 + t * dy - py;
    return cx * cx + cy * cy;
}

// Returns 1 if strictly inside, 0 if strictly outside, -1 if within boundary_tol of boundary.
int point_in_poly_strict(
    double px, double py,
    const double* vx, const double* vy, int n, double shift_y,
    double boundary_tol
) noexcept {
    const double tol_sq = boundary_tol * boundary_tol;
    bool inside = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        const double x0 = vx[j], y0 = vy[j] + shift_y;
        const double x1 = vx[i], y1 = vy[i] + shift_y;
        if (dist_point_to_segment_sq(px, py, x0, y0, x1, y1) <= tol_sq)
            return -1;
        if ((y0 > py) != (y1 > py)) {
            const double x_cross = x0 + (py - y0) * (x1 - x0) / (y1 - y0);
            if (px < x_cross) inside = !inside;
        }
    }
    return inside ? 1 : 0;
}

double polygon_signed_area(const double* vx, const double* vy, int n) noexcept {
    double s = 0.0;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        s += vx[j] * vy[i] - vx[i] * vy[j];
    }
    return 0.5 * s;
}

struct PolyWork {
    std::vector<std::vector<double>> t_a;
    std::vector<std::vector<double>> t_b;
};

// Returns: 1 (area > area_eps), 0 (disjoint), -1 (uncertain -> Shapely fallback).
int simple_poly_overlap_status(
    const double* ax, const double* ay, int na, double shift_y, double area_a,
    const double* bx, const double* by, int nb, double area_b,
    double area_eps, PolyWork& work
) noexcept {
    constexpr double geom_tol = 1e-9;
    constexpr double bbox_pad = 2e-9;

    if (static_cast<int>(work.t_a.size()) < na) work.t_a.resize(na);
    if (static_cast<int>(work.t_b.size()) < nb) work.t_b.resize(nb);
    for (int i = 0; i < na; ++i) work.t_a[i].clear();
    for (int j = 0; j < nb; ++j) work.t_b[j].clear();

    bool any_cross = false;
    for (int i = 0; i < na; ++i) {
        const int ni = (i + 1 == na) ? 0 : i + 1;
        const double ax0 = ax[i], ay0 = ay[i] + shift_y;
        const double ax1 = ax[ni], ay1 = ay[ni] + shift_y;
        const double dax = ax1 - ax0, day = ay1 - ay0;
        const double aminx = std::min(ax0, ax1) - bbox_pad;
        const double amaxx = std::max(ax0, ax1) + bbox_pad;
        const double aminy = std::min(ay0, ay1) - bbox_pad;
        const double amaxy = std::max(ay0, ay1) + bbox_pad;
        const double len_a = std::hypot(dax, day);

        for (int j = 0; j < nb; ++j) {
            const int nj = (j + 1 == nb) ? 0 : j + 1;
            const double bx0 = bx[j], by0 = by[j];
            const double bx1 = bx[nj], by1 = by[nj];
            if (amaxx < std::min(bx0, bx1) || std::max(bx0, bx1) < aminx ||
                amaxy < std::min(by0, by1) || std::max(by0, by1) < aminy) {
                continue;
            }
            const double dbx = bx1 - bx0, dby = by1 - by0;
            const double len_b = std::hypot(dbx, dby);
            if (len_a <= 1e-12 || len_b <= 1e-12) return -1;

            const double det = cross2(dax, day, dbx, dby);
            if (std::fabs(det) <= 1e-11 * len_a * len_b) {
                // Nearly parallel segments whose bboxes overlap: check separation.
                const double tol_sq = geom_tol * geom_tol;
                if (dist_point_to_segment_sq(bx0, by0, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(bx1, by1, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(ax0, ay0, bx0, by0, bx1, by1) <= tol_sq ||
                    dist_point_to_segment_sq(ax1, ay1, bx0, by0, bx1, by1) <= tol_sq) {
                    return -1;
                }
                continue;
            }

            const double rx = bx0 - ax0, ry = by0 - ay0;
            const double t = cross2(rx, ry, dbx, dby) / det;
            const double u = cross2(rx, ry, dax, day) / det;
            const double tol_t = geom_tol / len_a;
            const double tol_u = geom_tol / len_b;
            if (t < -tol_t || t > 1.0 + tol_t || u < -tol_u || u > 1.0 + tol_u) {
                // Segments do not intersect, but still check close vertex-segment proximity.
                const double tol_sq = geom_tol * geom_tol;
                if (dist_point_to_segment_sq(bx0, by0, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(bx1, by1, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(ax0, ay0, bx0, by0, bx1, by1) <= tol_sq ||
                    dist_point_to_segment_sq(ax1, ay1, bx0, by0, bx1, by1) <= tol_sq) {
                    return -1;
                }
                continue;
            }
            if (t <= tol_t || t >= 1.0 - tol_t || u <= tol_u || u >= 1.0 - tol_u) {
                return -1;
            }
            work.t_a[i].push_back(t);
            work.t_b[j].push_back(u);
            any_cross = true;
        }
    }

    const double safe_pos_thresh = std::max(area_eps * 100.0, 1e-8);
    if (!any_cross) {
        const int a_in_b = point_in_poly_strict(ax[0], ay[0] + shift_y, bx, by, nb, 0.0, geom_tol);
        if (a_in_b < 0) return -1;
        if (a_in_b > 0) return (area_a > safe_pos_thresh) ? 1 : -1;
        const int b_in_a = point_in_poly_strict(bx[0], by[0], ax, ay, na, shift_y, geom_tol);
        if (b_in_a < 0) return -1;
        if (b_in_a > 0) return (area_b > safe_pos_thresh) ? 1 : -1;
        return 0;
    }

    double sum2 = 0.0;
    for (int i = 0; i < na; ++i) {
        const int ni = (i + 1 == na) ? 0 : i + 1;
        const double ax0 = ax[i], ay0 = ay[i] + shift_y;
        const double ax1 = ax[ni], ay1 = ay[ni] + shift_y;
        auto& ts = work.t_a[i];
        std::sort(ts.begin(), ts.end());
        double prev_t = 0.0;
        for (std::size_t idx = 0; idx <= ts.size(); ++idx) {
            const double next_t = (idx < ts.size()) ? ts[idx] : 1.0;
            if (next_t - prev_t > 1e-12) {
                const double mid_t = 0.5 * (prev_t + next_t);
                const double mx = ax0 + mid_t * (ax1 - ax0);
                const double my = ay0 + mid_t * (ay1 - ay0);
                const int in_b = point_in_poly_strict(mx, my, bx, by, nb, 0.0, geom_tol);
                if (in_b < 0) return -1;
                if (in_b > 0) {
                    const double px0 = ax0 + prev_t * (ax1 - ax0);
                    const double py0 = ay0 + prev_t * (ay1 - ay0);
                    const double px1 = ax0 + next_t * (ax1 - ax0);
                    const double py1 = ay0 + next_t * (ay1 - ay0);
                    sum2 += px0 * py1 - px1 * py0;
                }
            }
            prev_t = next_t;
        }
    }
    for (int j = 0; j < nb; ++j) {
        const int nj = (j + 1 == nb) ? 0 : j + 1;
        const double bx0 = bx[j], by0 = by[j];
        const double bx1 = bx[nj], by1 = by[nj];
        auto& us = work.t_b[j];
        std::sort(us.begin(), us.end());
        double prev_u = 0.0;
        for (std::size_t idx = 0; idx <= us.size(); ++idx) {
            const double next_u = (idx < us.size()) ? us[idx] : 1.0;
            if (next_u - prev_u > 1e-12) {
                const double mid_u = 0.5 * (prev_u + next_u);
                const double mx = bx0 + mid_u * (bx1 - bx0);
                const double my = by0 + mid_u * (by1 - by0);
                const int in_a = point_in_poly_strict(mx, my, ax, ay, na, shift_y, geom_tol);
                if (in_a < 0) return -1;
                if (in_a > 0) {
                    const double qx0 = bx0 + prev_u * (bx1 - bx0);
                    const double qy0 = by0 + prev_u * (by1 - by0);
                    const double qx1 = bx0 + next_u * (bx1 - bx0);
                    const double qy1 = by0 + next_u * (by1 - by0);
                    sum2 += qx0 * qy1 - qx1 * qy0;
                }
            }
            prev_u = next_u;
        }
    }

    const double inter_area = 0.5 * sum2;
    if (inter_area > safe_pos_thresh) return 1;
    return -1;
}

// Returns exact intersection area (>= 0.0), or -1.0 when uncertain (Shapely fallback).
double simple_poly_overlap_area(
    const double* ax, const double* ay, int na, double shift_y, double area_a,
    const double* bx, const double* by, int nb, double area_b,
    PolyWork& work
) noexcept {
    constexpr double geom_tol = 1e-9;
    constexpr double bbox_pad = 2e-9;

    if (static_cast<int>(work.t_a.size()) < na) work.t_a.resize(na);
    if (static_cast<int>(work.t_b.size()) < nb) work.t_b.resize(nb);
    for (int i = 0; i < na; ++i) work.t_a[i].clear();
    for (int j = 0; j < nb; ++j) work.t_b[j].clear();

    bool any_cross = false;
    for (int i = 0; i < na; ++i) {
        const int ni = (i + 1 == na) ? 0 : i + 1;
        const double ax0 = ax[i], ay0 = ay[i] + shift_y;
        const double ax1 = ax[ni], ay1 = ay[ni] + shift_y;
        const double dax = ax1 - ax0, day = ay1 - ay0;
        const double aminx = std::min(ax0, ax1) - bbox_pad;
        const double amaxx = std::max(ax0, ax1) + bbox_pad;
        const double aminy = std::min(ay0, ay1) - bbox_pad;
        const double amaxy = std::max(ay0, ay1) + bbox_pad;
        const double len_a = std::hypot(dax, day);

        for (int j = 0; j < nb; ++j) {
            const int nj = (j + 1 == nb) ? 0 : j + 1;
            const double bx0 = bx[j], by0 = by[j];
            const double bx1 = bx[nj], by1 = by[nj];
            if (amaxx < std::min(bx0, bx1) || std::max(bx0, bx1) < aminx ||
                amaxy < std::min(by0, by1) || std::max(by0, by1) < aminy) {
                continue;
            }
            const double dbx = bx1 - bx0, dby = by1 - by0;
            const double len_b = std::hypot(dbx, dby);
            if (len_a <= 1e-12 || len_b <= 1e-12) return -1.0;

            const double det = cross2(dax, day, dbx, dby);
            if (std::fabs(det) <= 1e-11 * len_a * len_b) {
                const double tol_sq = geom_tol * geom_tol;
                if (dist_point_to_segment_sq(bx0, by0, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(bx1, by1, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(ax0, ay0, bx0, by0, bx1, by1) <= tol_sq ||
                    dist_point_to_segment_sq(ax1, ay1, bx0, by0, bx1, by1) <= tol_sq) {
                    return -1.0;
                }
                continue;
            }

            const double rx = bx0 - ax0, ry = by0 - ay0;
            const double t = cross2(rx, ry, dbx, dby) / det;
            const double u = cross2(rx, ry, dax, day) / det;
            const double tol_t = geom_tol / len_a;
            const double tol_u = geom_tol / len_b;
            if (t < -tol_t || t > 1.0 + tol_t || u < -tol_u || u > 1.0 + tol_u) {
                const double tol_sq = geom_tol * geom_tol;
                if (dist_point_to_segment_sq(bx0, by0, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(bx1, by1, ax0, ay0, ax1, ay1) <= tol_sq ||
                    dist_point_to_segment_sq(ax0, ay0, bx0, by0, bx1, by1) <= tol_sq ||
                    dist_point_to_segment_sq(ax1, ay1, bx0, by0, bx1, by1) <= tol_sq) {
                    return -1.0;
                }
                continue;
            }
            if (t <= tol_t || t >= 1.0 - tol_t || u <= tol_u || u >= 1.0 - tol_u) {
                return -1.0;
            }
            work.t_a[i].push_back(t);
            work.t_b[j].push_back(u);
            any_cross = true;
        }
    }

    if (!any_cross) {
        const int a_in_b = point_in_poly_strict(ax[0], ay[0] + shift_y, bx, by, nb, 0.0, geom_tol);
        if (a_in_b < 0) return -1.0;
        if (a_in_b > 0) return area_a;
        const int b_in_a = point_in_poly_strict(bx[0], by[0], ax, ay, na, shift_y, geom_tol);
        if (b_in_a < 0) return -1.0;
        if (b_in_a > 0) return area_b;
        return 0.0;
    }

    double sum2 = 0.0;
    for (int i = 0; i < na; ++i) {
        const int ni = (i + 1 == na) ? 0 : i + 1;
        const double ax0 = ax[i], ay0 = ay[i] + shift_y;
        const double ax1 = ax[ni], ay1 = ay[ni] + shift_y;
        auto& ts = work.t_a[i];
        std::sort(ts.begin(), ts.end());
        for (std::size_t idx = 1; idx < ts.size(); ++idx) {
            if (ts[idx] - ts[idx - 1] <= 1e-9) return -1.0;
        }
        double prev_t = 0.0;
        for (std::size_t idx = 0; idx <= ts.size(); ++idx) {
            const double next_t = (idx < ts.size()) ? ts[idx] : 1.0;
            if (next_t - prev_t > 1e-12) {
                const double mid_t = 0.5 * (prev_t + next_t);
                const double mx = ax0 + mid_t * (ax1 - ax0);
                const double my = ay0 + mid_t * (ay1 - ay0);
                const int in_b = point_in_poly_strict(mx, my, bx, by, nb, 0.0, geom_tol);
                if (in_b < 0) return -1.0;
                if (in_b > 0) {
                    const double px0 = ax0 + prev_t * (ax1 - ax0);
                    const double py0 = ay0 + prev_t * (ay1 - ay0);
                    const double px1 = ax0 + next_t * (ax1 - ax0);
                    const double py1 = ay0 + next_t * (ay1 - ay0);
                    sum2 += px0 * py1 - px1 * py0;
                }
            }
            prev_t = next_t;
        }
    }
    for (int j = 0; j < nb; ++j) {
        const int nj = (j + 1 == nb) ? 0 : j + 1;
        const double bx0 = bx[j], by0 = by[j];
        const double bx1 = bx[nj], by1 = by[nj];
        auto& us = work.t_b[j];
        std::sort(us.begin(), us.end());
        for (std::size_t idx = 1; idx < us.size(); ++idx) {
            if (us[idx] - us[idx - 1] <= 1e-9) return -1.0;
        }
        double prev_u = 0.0;
        for (std::size_t idx = 0; idx <= us.size(); ++idx) {
            const double next_u = (idx < us.size()) ? us[idx] : 1.0;
            if (next_u - prev_u > 1e-12) {
                const double mid_u = 0.5 * (prev_u + next_u);
                const double mx = bx0 + mid_u * (bx1 - bx0);
                const double my = by0 + mid_u * (by1 - by0);
                const int in_a = point_in_poly_strict(mx, my, ax, ay, na, shift_y, geom_tol);
                if (in_a < 0) return -1.0;
                if (in_a > 0) {
                    const double qx0 = bx0 + prev_u * (bx1 - bx0);
                    const double qy0 = by0 + prev_u * (by1 - by0);
                    const double qx1 = bx0 + next_u * (bx1 - bx0);
                    const double qy1 = by0 + next_u * (by1 - by0);
                    sum2 += qx0 * qy1 - qx1 * qy0;
                }
            }
            prev_u = next_u;
        }
    }

    const double inter_area = 0.5 * sum2;
    const double max_possible = std::min(area_a, area_b);
    if (!std::isfinite(inter_area) || inter_area <= 0.0 || inter_area > max_possible + 1e-9) {
        return -1.0;
    }
    return std::min(inter_area, max_possible);
}

// ---------------- Search Structures & Incremental Evaluation ----------------

struct SearchParams {
    std::int32_t n, cap, budget, flags;
    double quadratic_factor, reg, degree_factor, gamma, remaining_seconds;
    double target_acceptance, initial_temperature, warm_start_reheat_ratio;
    std::int32_t temperature_samples, free_update_interval, is_warm_start;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t* moves;
    std::vector<std::int32_t> move_weights;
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

struct CompSharedGroup {
    std::vector<int> comp_in;
    std::vector<int> ext;
    int degree;
};

struct CompPair {
    int left;
    int right;
    double weight;
};

struct CompPenRecord {
    std::vector<int> inc_all;
    std::vector<int> nm_all;
    bool in_inc;
    std::vector<int> ext_inc;
    std::vector<int> ext_nm;
    int comp_nm_count;
};

struct CompProjInt {
    int left;
    int right;
    int row;
    int is_left;
};

struct CompProjExt {
    int comp_edge;
    int ext_edge;
    int row;
    int is_left;
};

struct CompRecord {
    std::vector<int> comp;
    std::vector<CompSharedGroup> shared_groups;
    std::vector<CompPair> int_pairs;
    std::vector<CompPair> ext_pairs;
    std::vector<double> ext_w_per_edge;
    double ext_shared_weight;
    std::vector<CompPenRecord> pen_records;
    std::vector<CompProjInt> proj_int;
    std::vector<CompProjExt> proj_ext;
    std::vector<CompProjInt> canopy_int;
    std::vector<CompProjExt> canopy_ext;
};

struct CostState {
    std::int64_t pillar = 0;
    std::int64_t degree_span = 0;
    double shared_energy = 0.0;
    std::int64_t layer_sum = 0;
    std::int64_t layer_sq_sum = 0;
    std::int64_t pen_count = 0;
    std::int64_t proj_sum = 0;
    double canopy_sum = 0.0;
};

struct StateDelta {
    std::int64_t d_pillar = 0;
    std::int64_t d_degree_span = 0;
    double d_shared_energy = 0.0;
    std::int64_t d_layer_sum = 0;
    std::int64_t d_layer_sq_sum = 0;
    std::int64_t d_pen_count = 0;
    std::int64_t d_proj_sum = 0;
    double d_canopy_sum = 0.0;

    void reset() noexcept {
        d_pillar = 0;
        d_degree_span = 0;
        d_shared_energy = 0.0;
        d_layer_sum = 0;
        d_layer_sq_sum = 0;
        d_pen_count = 0;
        d_proj_sum = 0;
        d_canopy_sum = 0.0;
    }
};

struct CanopyHotspot {
    int top_edge;
    int bot_edge;
    double weight;
};

struct HubHotspot {
    int group;
    double weight;
};

struct PiercingEvent {
    int pen_idx;
    int face;
};

class Search {
public:
    Search(const SearchParams& input, SearchOutputV4& output)
        : in(input), out(output), started(Clock::now()), labels(in.cap), seen(in.n),
          blocked_stamp(in.cap, 0), total_move_weight(0),
          proj_scale((in.proj_weight > 0.0 && in.proj_pair_count > 0)
                         ? (in.proj_mode == 0 ? 0.25 * in.proj_weight : in.proj_weight)
                         : 0.0),
          has_proj(in.proj_weight > 0.0 && in.proj_pair_count > 0),
          has_canopy(in.canopy_weight > 0.0 && in.canopy_pair_count > 0),
          has_guided(in.guided_prob > 0.0 && (in.guided_ops_mask & 7) != 0),
          guided_refresh_accepts(in.guided_refresh_accepts > 0 ? in.guided_refresh_accepts : 256),
          guided_refresh_iters(in.guided_refresh_iters > 0 ? in.guided_refresh_iters : 500),
          guided_top_m(in.guided_top_m > 0 ? in.guided_top_m : 64),
          edge_stamp(in.n, 0), group_stamp(in.group_count, 0),
          pen_stamp(in.pen_vertex_count, 0), new_layer_of(in.n, 0) {
        for (int i = 0; i < in.move_count; ++i)
            total_move_weight += in.move_weights[i];
        for (int edge = 0; edge < in.n; ++edge) {
            if (in.adj_offsets[edge] != in.adj_offsets[edge + 1])
                constrained.push_back(edge);
        }

        // Build all-edge incidence/pair/penetration adjacency for O(deg) incremental SA updates.
        all_pair_neighbors.resize(in.n);
        if (in.quadratic_factor) {
            for (int k = 0; k < in.pair_count; ++k) {
                const int left = in.left[k], right = in.right[k];
                all_pair_neighbors[left].emplace_back(right, in.weights[k]);
                all_pair_neighbors[right].emplace_back(left, in.weights[k]);
            }
        }
        all_edge_groups.resize(in.n);
        if (in.flags & 1) {
            for (int group = 0; group < in.group_count; ++group) {
                for (int k = in.group_offsets[group]; k < in.group_offsets[group + 1]; ++k) {
                    all_edge_groups[in.incidence[k]].push_back(group);
                }
            }
        }
        all_pen_inc.resize(in.n);
        all_pen_nm.resize(in.n);
        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            for (int p = 0; p < in.pen_vertex_count; ++p) {
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k)
                    all_pen_inc[in.pen_inc_edges[k]].push_back(p);
                for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k)
                    all_pen_nm[in.pen_nm_edges[k]].push_back(p);
            }
        }

        // Flat pair index arrays for cache-friendly O(|E_canopy|) hotspot refresh.
        if (has_canopy && has_guided && (in.guided_ops_mask & 1)) {
            canopy_pair_left.assign(in.canopy_pair_count, -1);
            canopy_pair_right.assign(in.canopy_pair_count, -1);
            for (int u = 0; u < in.n; ++u) {
                for (int k = in.canopy_adj_offsets[u]; k < in.canopy_adj_offsets[u + 1]; ++k) {
                    if (in.canopy_adj_is_left[k]) {
                        const int row = in.canopy_adj_row[k];
                        canopy_pair_left[row] = u;
                        canopy_pair_right[row] = in.canopy_adj_neighbors[k];
                    }
                }
            }
        }

        if (!(in.flags & 2)) return;

        // Precompute multi-edge free-component shift records.
        for (int c = 0; c < in.component_count; ++c) {
            const int start = in.component_offsets[c], stop = in.component_offsets[c + 1];
            if (stop - start < 2) continue;
            CompRecord rec;
            rec.comp.assign(in.free_edges + start, in.free_edges + stop);
            std::unordered_set<int> comp_set(rec.comp.begin(), rec.comp.end());

            if (in.flags & 1) {
                for (int g = 0; g < in.group_count; ++g) {
                    bool hits = false;
                    for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                        if (comp_set.count(in.incidence[k])) {
                            hits = true;
                            break;
                        }
                    }
                    if (!hits) continue;
                    CompSharedGroup sg;
                    sg.degree = in.group_offsets[g + 1] - in.group_offsets[g];
                    for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                        const int e = in.incidence[k];
                        if (comp_set.count(e))
                            sg.comp_in.push_back(e);
                        else
                            sg.ext.push_back(e);
                    }
                    rec.shared_groups.push_back(std::move(sg));
                }
            }

            rec.ext_shared_weight = 0.0;
            if (in.quadratic_factor) {
                rec.ext_w_per_edge.assign(rec.comp.size(), 0.0);
                for (std::size_t idx = 0; idx < rec.comp.size(); ++idx) {
                    const int edge = rec.comp[idx];
                    for (const auto& [nb, w] : all_pair_neighbors[edge]) {
                        if (comp_set.count(nb)) {
                            if (edge < nb)
                                rec.int_pairs.push_back({edge, nb, w});
                        } else {
                            rec.ext_pairs.push_back({edge, nb, w});
                            rec.ext_w_per_edge[idx] += w;
                            rec.ext_shared_weight += w;
                        }
                    }
                }
                const double m = static_cast<double>(rec.comp.size());
                rec.ext_shared_weight += in.reg * m * (in.n - m);
            }

            if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
                for (int p = 0; p < in.pen_vertex_count; ++p) {
                    bool in_inc = false, in_nm = false;
                    for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                        if (comp_set.count(in.pen_inc_edges[k])) {
                            in_inc = true;
                            break;
                        }
                    }
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        if (comp_set.count(in.pen_nm_edges[k])) {
                            in_nm = true;
                            break;
                        }
                    }
                    if (!in_inc && !in_nm) continue;
                    CompPenRecord pr;
                    pr.in_inc = in_inc;
                    pr.comp_nm_count = 0;
                    for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                        const int e = in.pen_inc_edges[k];
                        pr.inc_all.push_back(e);
                        if (!comp_set.count(e)) pr.ext_inc.push_back(e);
                    }
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        const int e = in.pen_nm_edges[k];
                        pr.nm_all.push_back(e);
                        if (comp_set.count(e))
                            ++pr.comp_nm_count;
                        else
                            pr.ext_nm.push_back(e);
                    }
                    rec.pen_records.push_back(std::move(pr));
                }
            }

            if (has_proj) {
                for (int edge : rec.comp) {
                    for (int k = in.proj_adj_offsets[edge]; k < in.proj_adj_offsets[edge + 1]; ++k) {
                        const int nb = in.proj_adj_neighbors[k];
                        const int row = in.proj_adj_row[k];
                        const int is_left = (in.proj_mode == 1 && in.proj_adj_is_left) ? in.proj_adj_is_left[k] : 1;
                        if (comp_set.count(nb)) {
                            if (edge < nb)
                                rec.proj_int.push_back({edge, nb, row, is_left});
                        } else {
                            rec.proj_ext.push_back({edge, nb, row, is_left});
                        }
                    }
                }
            }

            if (has_canopy) {
                for (int edge : rec.comp) {
                    for (int k = in.canopy_adj_offsets[edge]; k < in.canopy_adj_offsets[edge + 1]; ++k) {
                        const int nb = in.canopy_adj_neighbors[k];
                        const int row = in.canopy_adj_row[k];
                        const int is_left = in.canopy_adj_is_left[k];
                        if (comp_set.count(nb)) {
                            if (edge < nb)
                                rec.canopy_int.push_back({edge, nb, row, is_left});
                        } else {
                            rec.canopy_ext.push_back({edge, nb, row, is_left});
                        }
                    }
                }
            }

            comp_records.push_back(std::move(rec));
        }
    }

    void run() {
        std::fill_n(out.attempted, 4, 0);
        std::fill_n(out.evaluated, 4, 0);
        std::fill_n(out.accepted, 4, 0);
        if (out.guided_attempted) std::fill_n(out.guided_attempted, 3, 0);
        if (out.guided_evaluated) std::fill_n(out.guided_evaluated, 3, 0);
        if (out.guided_accepted) std::fill_n(out.guided_accepted, 3, 0);
        out.iterations = 0;
        out.updates = 0;
        out.start_temperature = 0.0;

        Layers best(in.initial, in.initial + in.n);
        double best_value = cost(best);
        record(best, best_value);
        if (in.flags & 2) {
            Layers refined = best;
            place_free_edges(refined, true);
            const double refined_value = cost(refined);
            if (better(refined, refined_value, best, best_value))
                record(refined, refined_value);
            best = std::move(refined);
            best_value = refined_value;
        }

        Layers current = best;
        Layers compacted(in.n);
        CostState cur_state = compute_state(current);
        double current_value = assemble_cost(cur_state);
        if (has_guided && in.budget > 0) {
            refresh_hotspots(current);
        }
        const double start_temperature = in.budget > 0
            ? calibrate_temperature(current, cur_state, current_value)
            : 0.0;
        out.start_temperature = start_temperature;

        StateDelta sdelta;
        int single_edge = -1, single_target = 0;
        int subset_source = 0, subset_target = 0;
        int accept_counter = 0;
        int accepts_since_refresh = 0;
        int iters_since_refresh = 0;

        for (int index = 0; index < in.budget && !expired(); ++index) {
            ++out.iterations;
            if (has_guided && (accepts_since_refresh >= guided_refresh_accepts ||
                               iters_since_refresh >= guided_refresh_iters)) {
                refresh_hotspots(current);
                accepts_since_refresh = 0;
                iters_since_refresh = 0;
            }
            ++iters_since_refresh;

            double cand_value = current_value;
            bool ok = false;
            int applied_kind = 0; // 0: single, 1: kempe/swap, 2: shift
            int std_move = -1;
            int guided_op = -1;

            if (has_guided && in.random() < in.guided_prob) {
                guided_op = pick_active_guided_op();
            }

            if (guided_op >= 0) {
                if (out.guided_attempted) ++out.guided_attempted[guided_op];
                ok = propose_guided_op(
                    guided_op, current, cur_state, sdelta,
                    applied_kind, single_edge, single_target,
                    subset_source, subset_target, cand_value
                );
            } else {
                std_move = pick_weighted_move();
                ++out.attempted[std_move];
                if (std_move == 0) {
                    applied_kind = 0;
                    ok = propose_single_move(current, cur_state, sdelta, single_edge, single_target, cand_value);
                } else if (std_move == 1 || std_move == 2) {
                    applied_kind = 1;
                    ok = propose_swap_or_kempe(current, std_move, cur_state, sdelta, subset_source, subset_target, cand_value);
                } else {
                    applied_kind = 2;
                    ok = propose_shift(current, cur_state, sdelta, subset_source, subset_target, cand_value);
                }
            }

            if (ok) {
                if (guided_op >= 0) {
                    if (out.guided_evaluated) ++out.guided_evaluated[guided_op];
                } else {
                    ++out.evaluated[std_move];
                }
                const double delta = cand_value - current_value;
                const double progress = static_cast<double>(index) / std::max(1, in.budget - 1);
                const double temperature = start_temperature * std::pow(0.001, progress);
                if (delta <= 0 || accept_uphill(delta, temperature)) {
                    if (guided_op >= 0) {
                        if (out.guided_accepted) ++out.guided_accepted[guided_op];
                    } else {
                        ++out.accepted[std_move];
                    }
                    if (applied_kind == 0) {
                        current[single_edge] = single_target;
                    } else if (applied_kind == 1) {
                        for (int u : chain)
                            current[u] = (current[u] == subset_source) ? subset_target : subset_source;
                    } else {
                        for (int u : chain)
                            current[u] = new_layer_of[u];
                    }
                    apply_delta(cur_state, sdelta);
                    ++accept_counter;
                    ++accepts_since_refresh;
                    if ((accept_counter & 1023) == 0 && (in.quadratic_factor || has_canopy)) {
                        cur_state = compute_state(current);
                    }
                    current_value = assemble_cost(cur_state);
                    double comp_val = current_value;
                    if (has_layer_gap(current)) {
                        compacted = current;
                        compact(compacted);
                        comp_val = cost(compacted);
                        if (better(compacted, comp_val, best, best_value)) {
                            best = compacted;
                            best_value = comp_val;
                            record(best, best_value);
                        }
                    } else if (better(current, comp_val, best, best_value)) {
                        best = current;
                        best_value = cost(best);
                        record(best, best_value);
                    }
                }
            }

            if ((in.flags & 2) && in.free_update_interval > 0 && (index + 1) % in.free_update_interval == 0) {
                int step_upd = sweep_free_edges_once(current);
                if ((index + 1) % (10 * in.free_update_interval) == 0)
                    step_upd += shift_free_components(current);
                if (step_upd > 0) {
                    out.updates += step_upd;
                    cur_state = compute_state(current);
                    current_value = assemble_cost(cur_state);
                    if (has_guided) accepts_since_refresh = guided_refresh_accepts;
                    if (has_layer_gap(current)) {
                        compacted = current;
                        compact(compacted);
                        const double comp_val = cost(compacted);
                        if (better(compacted, comp_val, best, best_value)) {
                            best = compacted;
                            best_value = comp_val;
                            record(best, best_value);
                        }
                    } else if (better(current, current_value, best, best_value)) {
                        best = current;
                        best_value = current_value;
                        record(best, best_value);
                    }
                }
            }
        }

        if ((in.flags & 2) && out.iterations) {
            Layers refined = best;
            place_free_edges(refined, true);
            const double value = cost(refined);
            if (better(refined, value, best, best_value)) {
                best = std::move(refined);
                best_value = value;
                record(best, best_value);
            }
        }
        std::copy(best.begin(), best.end(), out.layers);
        out.value = cost(best);
        out.timed_out = expired();
    }

private:
    const SearchParams& in;
    SearchOutputV4& out;
    Clock::time_point started;
    Layers constrained, labels, seen, chain, blocked_stamp, legal_targets;
    std::int32_t stamp = 0;
    std::int32_t total_move_weight;
    double proj_scale;
    bool has_proj;
    bool has_canopy;
    bool has_guided;
    int guided_refresh_accepts;
    int guided_refresh_iters;
    int guided_top_m;
    std::vector<std::vector<std::pair<int, double>>> all_pair_neighbors;
    std::vector<Layers> all_edge_groups, all_pen_inc, all_pen_nm;
    std::vector<CompRecord> comp_records;

    // Guided SA hotspot buffers (reused across refreshes).
    std::vector<int> canopy_pair_left, canopy_pair_right;
    std::vector<CanopyHotspot> canopy_hotspots;
    std::vector<double> canopy_prefix;
    std::vector<HubHotspot> hub_hotspots;
    std::vector<double> hub_prefix;
    std::vector<PiercingEvent> active_piercings;
    std::vector<int> tmp_lo_edges, tmp_hi_edges, tmp_evade_top, tmp_evade_bot;

    // Reusable stamps for O(deg) subset moves.
    Layers edge_stamp, group_stamp, pen_stamp, new_layer_of;
    std::int32_t cur_edge_stamp = 0, cur_group_stamp = 0, cur_pen_stamp = 0;
    std::vector<int> touched_groups, touched_pens;

    double elapsed() const {
        return std::chrono::duration<double>(Clock::now() - started).count();
    }

    bool expired() const {
        return in.remaining_seconds >= 0 && elapsed() >= in.remaining_seconds;
    }

    int draw(int limit) const {
        const auto value = in.randbelow(static_cast<std::uint32_t>(limit));
        if (value >= static_cast<std::uint32_t>(limit))
            throw std::runtime_error("Integer random callback failed.");
        return static_cast<int>(value);
    }

    int pick_weighted_move() const {
        int r = draw(total_move_weight);
        int cumulative = 0;
        for (int i = 0; i < in.move_count; ++i) {
            cumulative += in.move_weights[i];
            if (r < cumulative) return in.moves[i];
        }
        return in.moves[in.move_count - 1];
    }

    bool accept_uphill(double delta, double temperature) const {
        const double value = in.random();
        if (!(0 <= value && value < 1))
            throw std::runtime_error("Unit random callback failed.");
        return value < std::exp(-delta / temperature);
    }

    int count(const Layers& layers) const {
        return *std::max_element(layers.begin(), layers.end()) + 1;
    }

    void record(const Layers& layers, double value) const {
        in.record(out.iterations, count(layers), value, elapsed());
    }

    bool better(const Layers& candidate, double value, const Layers& best, double best_value) const {
        return value < best_value - tolerance ||
               (value <= best_value && count(candidate) < count(best));
    }

    bool has_layer_gap(const Layers& layers) {
        std::fill(labels.begin(), labels.end(), 0);
        int max_l = 0;
        for (int l : layers) {
            labels[l] = 1;
            if (l > max_l) max_l = l;
        }
        for (int l = 0; l < max_l; ++l) {
            if (!labels[l]) return true;
        }
        return false;
    }

    bool compact(Layers& layers) {
        std::fill(labels.begin(), labels.end(), -1);
        for (int layer : layers) labels[layer] = 0;
        int occupied = 0;
        bool changed = false;
        for (int& label : labels) {
            if (label == 0) label = occupied++;
        }
        for (int& layer : layers) {
            changed |= labels[layer] != layer;
            layer = labels[layer];
        }
        return changed;
    }

    std::pair<int, int> sample_layers() const {
        const int source = draw(in.cap);
        if (in.cap <= 21) {
            const int pick = draw(in.cap - 1);
            return {source, pick == source ? in.cap - 1 : pick};
        }
        int target = draw(in.cap);
        while (target == source) target = draw(in.cap);
        return {source, target};
    }

    inline bool in_pen(int z, int lo, int hi) const noexcept {
        return (lo < hi) && (in.penetration_mode ? (lo < z && z < hi) : (lo <= z && z <= hi));
    }

    inline int next_edge_stamp() {
        if (++cur_edge_stamp == 0) {
            std::fill(edge_stamp.begin(), edge_stamp.end(), 0);
            cur_edge_stamp = 1;
        }
        return cur_edge_stamp;
    }

    inline int next_group_stamp() {
        if (++cur_group_stamp == 0) {
            std::fill(group_stamp.begin(), group_stamp.end(), 0);
            cur_group_stamp = 1;
        }
        return cur_group_stamp;
    }

    inline int next_pen_stamp() {
        if (++cur_pen_stamp == 0) {
            std::fill(pen_stamp.begin(), pen_stamp.end(), 0);
            cur_pen_stamp = 1;
        }
        return cur_pen_stamp;
    }

    inline double canopy_pair_cost(int u, int zu, int nb, int znb, int row, int is_left) const noexcept {
        if (zu == znb) return 0.0;
        const bool u_above = (zu > znb);
        const int d = u_above ? (zu - znb) : (znb - zu);
        const double w = (u_above == (is_left != 0))
            ? in.canopy_w_pos[row]
            : in.canopy_w_neg[row];
        if (w == 0.0) return 0.0;
        const double area = in.canopy_table[static_cast<std::size_t>(row) * in.canopy_stride + d];
        if (area <= 0.0) return 0.0;
        const double lin = w * area;
        if (in.canopy_eta > 0.0) {
            const int low_edge = u_above ? nb : u;
            const double rho = area * in.edge_inv_proj_area[low_edge];
            return lin * (1.0 + in.canopy_eta * rho);
        }
        return lin;
    }

    double assemble_cost(const CostState& s) const {
        double energy = s.shared_energy;
        if (in.quadratic_factor && in.reg) {
            const double n_d = static_cast<double>(in.n);
            const double sum_d = static_cast<double>(s.layer_sum);
            const double sq_d = static_cast<double>(s.layer_sq_sum);
            energy += in.reg * (n_d * sq_d - sum_d * sum_d);
        }
        return static_cast<double>(s.pillar)
            + in.degree_factor * static_cast<double>(s.degree_span)
            + in.quadratic_factor * energy
            + in.gamma * static_cast<double>(s.pen_count)
            + proj_scale * static_cast<double>(s.proj_sum)
            + (has_canopy ? in.canopy_weight * s.canopy_sum : 0.0);
    }

    double assemble_cost_with_delta(const CostState& s, const StateDelta& d) const {
        double energy = s.shared_energy + d.d_shared_energy;
        if (in.quadratic_factor && in.reg) {
            const double n_d = static_cast<double>(in.n);
            const double sum_d = static_cast<double>(s.layer_sum + d.d_layer_sum);
            const double sq_d = static_cast<double>(s.layer_sq_sum + d.d_layer_sq_sum);
            energy += in.reg * (n_d * sq_d - sum_d * sum_d);
        }
        return static_cast<double>(s.pillar + d.d_pillar)
            + in.degree_factor * static_cast<double>(s.degree_span + d.d_degree_span)
            + in.quadratic_factor * energy
            + in.gamma * static_cast<double>(s.pen_count + d.d_pen_count)
            + proj_scale * static_cast<double>(s.proj_sum + d.d_proj_sum)
            + (has_canopy ? in.canopy_weight * (s.canopy_sum + d.d_canopy_sum) : 0.0);
    }

    void apply_delta(CostState& s, const StateDelta& d) const noexcept {
        s.pillar += d.d_pillar;
        s.degree_span += d.d_degree_span;
        s.shared_energy += d.d_shared_energy;
        s.layer_sum += d.d_layer_sum;
        s.layer_sq_sum += d.d_layer_sq_sum;
        s.pen_count += d.d_pen_count;
        s.proj_sum += d.d_proj_sum;
        s.canopy_sum += d.d_canopy_sum;
    }

    CostState compute_state(const Layers& layers) const {
        CostState s;
        if (in.flags & 1) {
            for (int group = 0; group < in.group_count; ++group) {
                int low = in.cap, high = -1;
                for (int k = in.group_offsets[group]; k < in.group_offsets[group + 1]; ++k) {
                    const int layer = layers[in.incidence[k]];
                    if (layer < low) low = layer;
                    if (layer > high) high = layer;
                }
                const std::int64_t span = high - low;
                s.pillar += span;
                if (in.degree_factor)
                    s.degree_span += static_cast<std::int64_t>(in.group_offsets[group + 1] - in.group_offsets[group]) * span * span;
            }
        }
        if (in.quadratic_factor) {
            for (int k = 0; k < in.pair_count; ++k) {
                const double gap = layers[in.left[k]] - layers[in.right[k]];
                s.shared_energy += in.weights[k] * (gap * gap);
            }
            if (in.reg) {
                for (int layer : layers) {
                    const std::int64_t zl = layer;
                    s.layer_sum += zl;
                    s.layer_sq_sum += zl * zl;
                }
            }
        }
        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            for (int p = 0; p < in.pen_vertex_count; ++p) {
                int low = in.cap, high = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int layer = layers[in.pen_inc_edges[k]];
                    if (layer < low) low = layer;
                    if (layer > high) high = layer;
                }
                if (low < high) {
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        if (in_pen(layers[in.pen_nm_edges[k]], low, high)) ++s.pen_count;
                    }
                }
            }
        }
        if (has_proj) {
            const int stride = in.proj_stride;
            for (int u = 0; u < in.n; ++u) {
                const int zu = layers[u];
                for (int k = in.proj_adj_offsets[u]; k < in.proj_adj_offsets[u + 1]; ++k) {
                    const int nb = in.proj_adj_neighbors[k];
                    if (u < nb) {
                        const int row = in.proj_adj_row[k];
                        const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                        if (in.proj_mode == 0) {
                            s.proj_sum += trow[std::abs(zu - layers[nb])];
                        } else {
                            const int sign = in.proj_adj_is_left[k] ? 1 : -1;
                            s.proj_sum += trow[sign * (zu - layers[nb]) + in.proj_offset];
                        }
                    }
                }
            }
        }
        if (has_canopy) {
            for (int u = 0; u < in.n; ++u) {
                const int zu = layers[u];
                for (int k = in.canopy_adj_offsets[u]; k < in.canopy_adj_offsets[u + 1]; ++k) {
                    const int nb = in.canopy_adj_neighbors[k];
                    if (u < nb) {
                        s.canopy_sum += canopy_pair_cost(
                            u, zu, nb, layers[nb],
                            in.canopy_adj_row[k], in.canopy_adj_is_left[k]
                        );
                    }
                }
            }
        }
        return s;
    }

    double cost(const Layers& layers) const {
        return assemble_cost(compute_state(layers));
    }

    void stamp_blocked_neighbors(const Layers& current, int edge) {
        ++stamp;
        if (stamp == 0) {
            std::fill(blocked_stamp.begin(), blocked_stamp.end(), 0);
            stamp = 1;
        }
        blocked_stamp[current[edge]] = stamp;
        for (int k = in.adj_offsets[edge]; k < in.adj_offsets[edge + 1]; ++k)
            blocked_stamp[current[in.adj[k]]] = stamp;
    }

    void build_kempe_chain(const Layers& current, int seed_edge, int source, int target, int est) {
        chain.clear();
        chain.push_back(seed_edge);
        edge_stamp[seed_edge] = est;
        for (std::size_t index = 0; index < chain.size(); ++index) {
            const int member = chain[index];
            for (int k = in.adj_offsets[member]; k < in.adj_offsets[member + 1]; ++k) {
                const int neighbor = in.adj[k];
                if (edge_stamp[neighbor] != est && (current[neighbor] == source || current[neighbor] == target)) {
                    edge_stamp[neighbor] = est;
                    chain.push_back(neighbor);
                }
            }
        }
    }

    void evaluate_single_move(
        const Layers& current, const CostState& cur_state,
        int chosen_edge, int chosen_target,
        StateDelta& d, double& out_value
    ) const {
        const int old_z = current[chosen_edge];
        d.reset();
        if (in.flags & 1) {
            for (int group : all_edge_groups[chosen_edge]) {
                int ol = in.cap, oh = -1;
                for (int k = in.group_offsets[group]; k < in.group_offsets[group + 1]; ++k) {
                    const int m = in.incidence[k];
                    if (m == chosen_edge) continue;
                    const int l = current[m];
                    if (l < ol) ol = l;
                    if (l > oh) oh = l;
                }
                const std::int64_t old_span = std::max(oh, old_z) - std::min(ol, old_z);
                const std::int64_t new_span = std::max(oh, chosen_target) - std::min(ol, chosen_target);
                d.d_pillar += new_span - old_span;
                if (in.degree_factor) {
                    const std::int64_t deg = in.group_offsets[group + 1] - in.group_offsets[group];
                    d.d_degree_span += deg * (new_span * new_span - old_span * old_span);
                }
            }
        }
        if (in.quadratic_factor) {
            for (const auto& [nb, w] : all_pair_neighbors[chosen_edge]) {
                const double nb_z = current[nb];
                const double old_g = old_z - nb_z;
                const double new_g = chosen_target - nb_z;
                d.d_shared_energy += w * (new_g * new_g - old_g * old_g);
            }
            if (in.reg) {
                d.d_layer_sum = static_cast<std::int64_t>(chosen_target) - old_z;
                d.d_layer_sq_sum = static_cast<std::int64_t>(chosen_target) * chosen_target
                    - static_cast<std::int64_t>(old_z) * old_z;
            }
        }
        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            for (int p : all_pen_inc[chosen_edge]) {
                int ol = in.cap, oh = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int m = in.pen_inc_edges[k];
                    if (m == chosen_edge) continue;
                    const int l = current[m];
                    if (l < ol) ol = l;
                    if (l > oh) oh = l;
                }
                const int old_lo = std::min(ol, old_z), old_hi = std::max(oh, old_z);
                const int new_lo = std::min(ol, chosen_target), new_hi = std::max(oh, chosen_target);
                int old_cnt = 0, new_cnt = 0;
                for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                    const int nz = current[in.pen_nm_edges[k]];
                    if (in_pen(nz, old_lo, old_hi)) ++old_cnt;
                    if (in_pen(nz, new_lo, new_hi)) ++new_cnt;
                }
                d.d_pen_count += new_cnt - old_cnt;
            }
            for (int p : all_pen_nm[chosen_edge]) {
                int vl = in.cap, vh = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int l = current[in.pen_inc_edges[k]];
                    if (l < vl) vl = l;
                    if (l > vh) vh = l;
                }
                if (vl < vh) {
                    d.d_pen_count += (in_pen(chosen_target, vl, vh) ? 1 : 0) - (in_pen(old_z, vl, vh) ? 1 : 0);
                }
            }
        }
        if (has_proj) {
            const int stride = in.proj_stride;
            for (int k = in.proj_adj_offsets[chosen_edge]; k < in.proj_adj_offsets[chosen_edge + 1]; ++k) {
                const int nb_z = current[in.proj_adj_neighbors[k]];
                const int row = in.proj_adj_row[k];
                const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                if (in.proj_mode == 0) {
                    d.d_proj_sum += trow[std::abs(chosen_target - nb_z)] - trow[std::abs(old_z - nb_z)];
                } else {
                    const int sign = in.proj_adj_is_left[k] ? 1 : -1;
                    d.d_proj_sum += trow[sign * (chosen_target - nb_z) + in.proj_offset]
                        - trow[sign * (old_z - nb_z) + in.proj_offset];
                }
            }
        }
        if (has_canopy) {
            for (int k = in.canopy_adj_offsets[chosen_edge]; k < in.canopy_adj_offsets[chosen_edge + 1]; ++k) {
                const int nb = in.canopy_adj_neighbors[k];
                const int nb_z = current[nb];
                const int row = in.canopy_adj_row[k];
                const int is_left = in.canopy_adj_is_left[k];
                d.d_canopy_sum += canopy_pair_cost(chosen_edge, chosen_target, nb, nb_z, row, is_left)
                    - canopy_pair_cost(chosen_edge, old_z, nb, nb_z, row, is_left);
            }
        }
        out_value = assemble_cost_with_delta(cur_state, d);
    }

    void evaluate_kempe_or_swap(
        const Layers& current, const CostState& cur_state,
        int source, int target, int est,
        StateDelta& d, double& out_value
    ) {
        d.reset();
        const int gst = (in.flags & 1) ? next_group_stamp() : 0;
        const int pst = (in.gamma > 0.0 && in.pen_vertex_count > 0) ? next_pen_stamp() : 0;
        touched_groups.clear();
        touched_pens.clear();

        for (int u : chain) {
            const int old_u = current[u];
            const int new_u = (old_u == source) ? target : source;
            if (in.flags & 1) {
                for (int g : all_edge_groups[u]) {
                    if (group_stamp[g] != gst) {
                        group_stamp[g] = gst;
                        touched_groups.push_back(g);
                    }
                }
            }
            if (in.quadratic_factor) {
                for (const auto& [nb, w] : all_pair_neighbors[u]) {
                    if (edge_stamp[nb] == est) continue; // Both flip source<->target => |gap| invariant!
                    const double nb_z = current[nb];
                    const double old_g = old_u - nb_z;
                    const double new_g = new_u - nb_z;
                    d.d_shared_energy += w * (new_g * new_g - old_g * old_g);
                }
                if (in.reg) {
                    d.d_layer_sum += static_cast<std::int64_t>(new_u) - old_u;
                    d.d_layer_sq_sum += static_cast<std::int64_t>(new_u) * new_u
                        - static_cast<std::int64_t>(old_u) * old_u;
                }
            }
            if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
                for (int p : all_pen_inc[u]) {
                    if (pen_stamp[p] != pst) {
                        pen_stamp[p] = pst;
                        touched_pens.push_back(p);
                    }
                }
                for (int p : all_pen_nm[u]) {
                    if (pen_stamp[p] != pst) {
                        pen_stamp[p] = pst;
                        touched_pens.push_back(p);
                    }
                }
            }
            if (has_proj) {
                const int stride = in.proj_stride;
                for (int k = in.proj_adj_offsets[u]; k < in.proj_adj_offsets[u + 1]; ++k) {
                    const int nb = in.proj_adj_neighbors[k];
                    if (edge_stamp[nb] == est) {
                        if (in.proj_mode == 0 || u > nb) continue;
                        const int old_nb = current[nb];
                        const int new_nb = (old_nb == source) ? target : source;
                        const int row = in.proj_adj_row[k];
                        const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                        const int sign = in.proj_adj_is_left[k] ? 1 : -1;
                        d.d_proj_sum += trow[sign * (new_u - new_nb) + in.proj_offset]
                            - trow[sign * (old_u - old_nb) + in.proj_offset];
                    } else {
                        const int nb_z = current[nb];
                        const int row = in.proj_adj_row[k];
                        const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                        if (in.proj_mode == 0) {
                            d.d_proj_sum += trow[std::abs(new_u - nb_z)] - trow[std::abs(old_u - nb_z)];
                        } else {
                            const int sign = in.proj_adj_is_left[k] ? 1 : -1;
                            d.d_proj_sum += trow[sign * (new_u - nb_z) + in.proj_offset]
                                - trow[sign * (old_u - nb_z) + in.proj_offset];
                        }
                    }
                }
            }
            if (has_canopy) {
                for (int k = in.canopy_adj_offsets[u]; k < in.canopy_adj_offsets[u + 1]; ++k) {
                    const int nb = in.canopy_adj_neighbors[k];
                    const int row = in.canopy_adj_row[k];
                    const int is_left = in.canopy_adj_is_left[k];
                    if (edge_stamp[nb] == est) {
                        // Asymmetric canopy reverses top/bottom when both endpoints flip!
                        if (u > nb) continue;
                        const int old_nb = current[nb];
                        const int new_nb = (old_nb == source) ? target : source;
                        d.d_canopy_sum += canopy_pair_cost(u, new_u, nb, new_nb, row, is_left)
                            - canopy_pair_cost(u, old_u, nb, old_nb, row, is_left);
                    } else {
                        const int nb_z = current[nb];
                        d.d_canopy_sum += canopy_pair_cost(u, new_u, nb, nb_z, row, is_left)
                            - canopy_pair_cost(u, old_u, nb, nb_z, row, is_left);
                    }
                }
            }
        }

        if (in.flags & 1) {
            for (int g : touched_groups) {
                int old_lo = in.cap, old_hi = -1;
                int new_lo = in.cap, new_hi = -1;
                for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                    const int m = in.incidence[k];
                    const int om = current[m];
                    const int nm = (edge_stamp[m] == est) ? ((om == source) ? target : source) : om;
                    if (om < old_lo) old_lo = om;
                    if (om > old_hi) old_hi = om;
                    if (nm < new_lo) new_lo = nm;
                    if (nm > new_hi) new_hi = nm;
                }
                const std::int64_t old_span = old_hi - old_lo;
                const std::int64_t new_span = new_hi - new_lo;
                d.d_pillar += new_span - old_span;
                if (in.degree_factor) {
                    const std::int64_t deg = in.group_offsets[g + 1] - in.group_offsets[g];
                    d.d_degree_span += deg * (new_span * new_span - old_span * old_span);
                }
            }
        }

        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            for (int p : touched_pens) {
                int old_lo = in.cap, old_hi = -1;
                int new_lo = in.cap, new_hi = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int m = in.pen_inc_edges[k];
                    const int om = current[m];
                    const int nm = (edge_stamp[m] == est) ? ((om == source) ? target : source) : om;
                    if (om < old_lo) old_lo = om;
                    if (om > old_hi) old_hi = om;
                    if (nm < new_lo) new_lo = nm;
                    if (nm > new_hi) new_hi = nm;
                }
                int old_cnt = 0, new_cnt = 0;
                if (old_lo < old_hi || new_lo < new_hi) {
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        const int m = in.pen_nm_edges[k];
                        const int om = current[m];
                        const int nm = (edge_stamp[m] == est) ? ((om == source) ? target : source) : om;
                        if (in_pen(om, old_lo, old_hi)) ++old_cnt;
                        if (in_pen(nm, new_lo, new_hi)) ++new_cnt;
                    }
                }
                d.d_pen_count += new_cnt - old_cnt;
            }
        }

        out_value = assemble_cost_with_delta(cur_state, d);
    }

    bool propose_single_move(
        const Layers& current, const CostState& cur_state,
        StateDelta& d, int& out_edge, int& out_target, double& out_value
    ) {
        if (in.cap < 2 || constrained.empty()) return false;
        const int max_tries = std::min(move_retry_limit, static_cast<int>(constrained.size()));
        bool found = false;
        int chosen_edge = -1, chosen_target = 0;
        for (int tries = 0; tries < max_tries; ++tries) {
            const int edge = constrained[draw(static_cast<int>(constrained.size()))];
            stamp_blocked_neighbors(current, edge);
            legal_targets.clear();
            for (int level = 0; level < in.cap; ++level) {
                if (blocked_stamp[level] != stamp)
                    legal_targets.push_back(level);
            }
            if (!legal_targets.empty()) {
                chosen_edge = edge;
                chosen_target = legal_targets[draw(static_cast<int>(legal_targets.size()))];
                found = true;
                break;
            }
        }
        if (!found) return false;
        if (chosen_target == current[chosen_edge]) return false;

        evaluate_single_move(current, cur_state, chosen_edge, chosen_target, d, out_value);
        out_edge = chosen_edge;
        out_target = chosen_target;
        return true;
    }

    bool propose_swap_or_kempe(
        const Layers& current, int move, const CostState& cur_state,
        StateDelta& d, int& out_source, int& out_target, double& out_value
    ) {
        if (in.cap < 2) return false;
        int source = 0, target = 0;
        const int est = next_edge_stamp();
        chain.clear();

        if (move == 2) {
            auto [s, t] = sample_layers();
            source = s;
            target = t;
            for (int e = 0; e < in.n; ++e) {
                if (current[e] == source || current[e] == target) {
                    edge_stamp[e] = est;
                    chain.push_back(e);
                }
            }
            if (chain.empty()) return false;
        } else {
            if (constrained.empty()) return false;
            const int edge = constrained[draw(static_cast<int>(constrained.size()))];
            source = current[edge];
            target = draw(in.cap - 1);
            if (target >= source) ++target;
            build_kempe_chain(current, edge, source, target, est);
        }

        evaluate_kempe_or_swap(current, cur_state, source, target, est, d, out_value);
        out_source = source;
        out_target = target;
        return true;
    }

    bool propose_shift(
        const Layers& current, const CostState& cur_state,
        StateDelta& d, int& out_source, int& out_target, double& out_value
    ) {
        if (in.cap < 2) return false;
        auto [source, target] = sample_layers();
        bool has_source = false;
        const int lo = std::min(source, target), hi = std::max(source, target);
        const int est = next_edge_stamp();
        chain.clear();
        for (int e = 0; e < in.n; ++e) {
            const int l = current[e];
            if (l >= lo && l <= hi) {
                int rep = l;
                if (l == source) {
                    rep = target;
                    has_source = true;
                } else if (source < l && l <= target) {
                    rep = l - 1;
                } else if (target <= l && l < source) {
                    rep = l + 1;
                }
                if (rep != l) {
                    edge_stamp[e] = est;
                    new_layer_of[e] = rep;
                    chain.push_back(e);
                }
            }
        }
        if (!has_source || chain.empty()) return false;

        d.reset();
        const int gst = (in.flags & 1) ? next_group_stamp() : 0;
        const int pst = (in.gamma > 0.0 && in.pen_vertex_count > 0) ? next_pen_stamp() : 0;
        touched_groups.clear();
        touched_pens.clear();

        for (int u : chain) {
            const int old_u = current[u];
            const int new_u = new_layer_of[u];
            if (in.flags & 1) {
                for (int g : all_edge_groups[u]) {
                    if (group_stamp[g] != gst) {
                        group_stamp[g] = gst;
                        touched_groups.push_back(g);
                    }
                }
            }
            if (in.quadratic_factor) {
                for (const auto& [nb, w] : all_pair_neighbors[u]) {
                    if (edge_stamp[nb] == est) {
                        if (u > nb) continue;
                        if (old_u != source && current[nb] != source) continue;
                        const double old_g = old_u - current[nb];
                        const double new_g = new_u - new_layer_of[nb];
                        d.d_shared_energy += w * (new_g * new_g - old_g * old_g);
                    } else {
                        const double nb_z = current[nb];
                        const double old_g = old_u - nb_z;
                        const double new_g = new_u - nb_z;
                        d.d_shared_energy += w * (new_g * new_g - old_g * old_g);
                    }
                }
                if (in.reg) {
                    d.d_layer_sum += static_cast<std::int64_t>(new_u) - old_u;
                    d.d_layer_sq_sum += static_cast<std::int64_t>(new_u) * new_u
                        - static_cast<std::int64_t>(old_u) * old_u;
                }
            }
            if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
                for (int p : all_pen_inc[u]) {
                    if (pen_stamp[p] != pst) {
                        pen_stamp[p] = pst;
                        touched_pens.push_back(p);
                    }
                }
                for (int p : all_pen_nm[u]) {
                    if (pen_stamp[p] != pst) {
                        pen_stamp[p] = pst;
                        touched_pens.push_back(p);
                    }
                }
            }
            if (has_proj) {
                const int stride = in.proj_stride;
                for (int k = in.proj_adj_offsets[u]; k < in.proj_adj_offsets[u + 1]; ++k) {
                    const int nb = in.proj_adj_neighbors[k];
                    if (edge_stamp[nb] == est) {
                        if (u > nb) continue;
                        const int old_nb = current[nb];
                        if (old_u != source && old_nb != source) continue;
                        const int new_nb = new_layer_of[nb];
                        const int row = in.proj_adj_row[k];
                        const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                        if (in.proj_mode == 0) {
                            d.d_proj_sum += trow[std::abs(new_u - new_nb)] - trow[std::abs(old_u - old_nb)];
                        } else {
                            const int sign = in.proj_adj_is_left[k] ? 1 : -1;
                            d.d_proj_sum += trow[sign * (new_u - new_nb) + in.proj_offset]
                                - trow[sign * (old_u - old_nb) + in.proj_offset];
                        }
                    } else {
                        const int nb_z = current[nb];
                        const int row = in.proj_adj_row[k];
                        const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                        if (in.proj_mode == 0) {
                            d.d_proj_sum += trow[std::abs(new_u - nb_z)] - trow[std::abs(old_u - nb_z)];
                        } else {
                            const int sign = in.proj_adj_is_left[k] ? 1 : -1;
                            d.d_proj_sum += trow[sign * (new_u - nb_z) + in.proj_offset]
                                - trow[sign * (old_u - nb_z) + in.proj_offset];
                        }
                    }
                }
            }
            if (has_canopy) {
                for (int k = in.canopy_adj_offsets[u]; k < in.canopy_adj_offsets[u + 1]; ++k) {
                    const int nb = in.canopy_adj_neighbors[k];
                    const int row = in.canopy_adj_row[k];
                    const int is_left = in.canopy_adj_is_left[k];
                    if (edge_stamp[nb] == est) {
                        if (u > nb) continue;
                        const int old_nb = current[nb];
                        if (old_u != source && old_nb != source) continue;
                        const int new_nb = new_layer_of[nb];
                        d.d_canopy_sum += canopy_pair_cost(u, new_u, nb, new_nb, row, is_left)
                            - canopy_pair_cost(u, old_u, nb, old_nb, row, is_left);
                    } else {
                        const int nb_z = current[nb];
                        d.d_canopy_sum += canopy_pair_cost(u, new_u, nb, nb_z, row, is_left)
                            - canopy_pair_cost(u, old_u, nb, nb_z, row, is_left);
                    }
                }
            }
        }

        if (in.flags & 1) {
            for (int g : touched_groups) {
                int old_lo = in.cap, old_hi = -1;
                int new_lo = in.cap, new_hi = -1;
                for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                    const int m = in.incidence[k];
                    const int om = current[m];
                    const int nm = (edge_stamp[m] == est) ? new_layer_of[m] : om;
                    if (om < old_lo) old_lo = om;
                    if (om > old_hi) old_hi = om;
                    if (nm < new_lo) new_lo = nm;
                    if (nm > new_hi) new_hi = nm;
                }
                const std::int64_t old_span = old_hi - old_lo;
                const std::int64_t new_span = new_hi - new_lo;
                d.d_pillar += new_span - old_span;
                if (in.degree_factor) {
                    const std::int64_t deg = in.group_offsets[g + 1] - in.group_offsets[g];
                    d.d_degree_span += deg * (new_span * new_span - old_span * old_span);
                }
            }
        }

        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            for (int p : touched_pens) {
                int old_lo = in.cap, old_hi = -1;
                int new_lo = in.cap, new_hi = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int m = in.pen_inc_edges[k];
                    const int om = current[m];
                    const int nm = (edge_stamp[m] == est) ? new_layer_of[m] : om;
                    if (om < old_lo) old_lo = om;
                    if (om > old_hi) old_hi = om;
                    if (nm < new_lo) new_lo = nm;
                    if (nm > new_hi) new_hi = nm;
                }
                int old_cnt = 0, new_cnt = 0;
                if (old_lo < old_hi || new_lo < new_hi) {
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        const int m = in.pen_nm_edges[k];
                        const int om = current[m];
                        const int nm = (edge_stamp[m] == est) ? new_layer_of[m] : om;
                        if (in_pen(om, old_lo, old_hi)) ++old_cnt;
                        if (in_pen(nm, new_lo, new_hi)) ++new_cnt;
                    }
                }
                d.d_pen_count += new_cnt - old_cnt;
            }
        }

        out_source = source;
        out_target = target;
        out_value = assemble_cost_with_delta(cur_state, d);
        return true;
    }

    // ---------------- Visual-Defect-Driven Guided SA (§3.2) ----------------

    void refresh_hotspots(const Layers& current) {
        canopy_hotspots.clear();
        canopy_prefix.clear();
        if (has_canopy && (in.guided_ops_mask & 1)) {
            auto cmp = [](const CanopyHotspot& a, const CanopyHotspot& b) {
                return a.weight > b.weight; // min-heap by weight
            };
            const std::size_t top_m = static_cast<std::size_t>(guided_top_m);
            for (int r = 0; r < in.canopy_pair_count; ++r) {
                const int u = canopy_pair_left[r];
                const int v = canopy_pair_right[r];
                if (u < 0 || v < 0) continue;
                const int zu = current[u], zv = current[v];
                if (zu == zv) continue;
                const double c = canopy_pair_cost(u, zu, v, zv, r, 1);
                if (c <= 1e-12) continue;
                const int top_e = (zu > zv) ? u : v;
                const int bot_e = (zu > zv) ? v : u;
                if (canopy_hotspots.size() < top_m) {
                    canopy_hotspots.push_back({top_e, bot_e, c});
                    std::push_heap(canopy_hotspots.begin(), canopy_hotspots.end(), cmp);
                } else if (c > canopy_hotspots.front().weight) {
                    std::pop_heap(canopy_hotspots.begin(), canopy_hotspots.end(), cmp);
                    canopy_hotspots.back() = {top_e, bot_e, c};
                    std::push_heap(canopy_hotspots.begin(), canopy_hotspots.end(), cmp);
                }
            }
            if (!canopy_hotspots.empty()) {
                std::sort(canopy_hotspots.begin(), canopy_hotspots.end(),
                          [](const CanopyHotspot& a, const CanopyHotspot& b) {
                              return a.weight > b.weight;
                          });
                canopy_prefix.reserve(canopy_hotspots.size());
                double acc = 0.0;
                for (const auto& h : canopy_hotspots) {
                    acc += h.weight;
                    canopy_prefix.push_back(acc);
                }
            }
        }

        hub_hotspots.clear();
        hub_prefix.clear();
        if ((in.flags & 1) && in.group_count > 0 && (in.guided_ops_mask & 2)) {
            auto cmp = [](const HubHotspot& a, const HubHotspot& b) {
                return a.weight > b.weight; // min-heap by weight
            };
            const std::size_t top_m = static_cast<std::size_t>(guided_top_m);
            for (int g = 0; g < in.group_count; ++g) {
                int lo = in.cap, hi = -1;
                for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                    const int l = current[in.incidence[k]];
                    if (l < lo) lo = l;
                    if (l > hi) hi = l;
                }
                const int span = hi - lo;
                if (span <= 0) continue;
                const int deg = in.group_offsets[g + 1] - in.group_offsets[g];
                const double w = static_cast<double>(deg) * static_cast<double>(span);
                if (hub_hotspots.size() < top_m) {
                    hub_hotspots.push_back({g, w});
                    std::push_heap(hub_hotspots.begin(), hub_hotspots.end(), cmp);
                } else if (w > hub_hotspots.front().weight) {
                    std::pop_heap(hub_hotspots.begin(), hub_hotspots.end(), cmp);
                    hub_hotspots.back() = {g, w};
                    std::push_heap(hub_hotspots.begin(), hub_hotspots.end(), cmp);
                }
            }
            if (!hub_hotspots.empty()) {
                std::sort(hub_hotspots.begin(), hub_hotspots.end(),
                          [](const HubHotspot& a, const HubHotspot& b) {
                              return a.weight > b.weight;
                          });
                hub_prefix.reserve(hub_hotspots.size());
                double acc = 0.0;
                for (const auto& h : hub_hotspots) {
                    acc += h.weight;
                    hub_prefix.push_back(acc);
                }
            }
        }

        active_piercings.clear();
        if (in.gamma > 0.0 && in.pen_vertex_count > 0 && (in.guided_ops_mask & 4)) {
            for (int p = 0; p < in.pen_vertex_count; ++p) {
                int lo = in.cap, hi = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int l = current[in.pen_inc_edges[k]];
                    if (l < lo) lo = l;
                    if (l > hi) hi = l;
                }
                if (lo < hi) {
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        const int f = in.pen_nm_edges[k];
                        if (in_pen(current[f], lo, hi)) {
                            active_piercings.push_back({p, f});
                        }
                    }
                }
            }
        }
    }

    int sample_weighted_index(const std::vector<double>& prefix) const {
        const double total = prefix.back();
        const double r = in.random() * total;
        auto it = std::upper_bound(prefix.begin(), prefix.end(), r);
        int idx = static_cast<int>(it - prefix.begin());
        if (idx >= static_cast<int>(prefix.size()))
            idx = static_cast<int>(prefix.size()) - 1;
        return idx;
    }

    int pick_active_guided_op() const {
        int active_ops[3];
        int count = 0;
        if ((in.guided_ops_mask & 1) && !canopy_hotspots.empty()) active_ops[count++] = 0;
        if ((in.guided_ops_mask & 2) && !hub_hotspots.empty()) active_ops[count++] = 1;
        if ((in.guided_ops_mask & 4) && !active_piercings.empty()) active_ops[count++] = 2;
        if (count == 0) return -1;
        return active_ops[count == 1 ? 0 : draw(count)];
    }

    bool propose_canopy_flip(
        const Layers& current, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value
    ) {
        if (in.cap < 2 || canopy_hotspots.empty()) return false;
        for (int tries = 0; tries < move_retry_limit; ++tries) {
            const auto& h = canopy_hotspots[sample_weighted_index(canopy_prefix)];
            int top_e = h.top_edge, bot_e = h.bot_edge;
            int z_top = current[top_e], z_bot = current[bot_e];
            if (z_top == z_bot) continue;
            if (z_top < z_bot) {
                std::swap(top_e, bot_e);
                std::swap(z_top, z_bot);
            }

            // 50% Kempe chain inversion between z_top and z_bot, 50% evasion single-edge move.
            const bool try_evade = (in.random() < 0.5);
            if (try_evade) {
                tmp_evade_top.clear();
                stamp_blocked_neighbors(current, top_e);
                for (int level = 0; level <= z_bot; ++level) {
                    if (blocked_stamp[level] != stamp)
                        tmp_evade_top.push_back(level);
                }
                tmp_evade_bot.clear();
                stamp_blocked_neighbors(current, bot_e);
                for (int level = z_top; level < in.cap; ++level) {
                    if (blocked_stamp[level] != stamp)
                        tmp_evade_bot.push_back(level);
                }
                const bool has_top = !tmp_evade_top.empty();
                const bool has_bot = !tmp_evade_bot.empty();
                if (has_top || has_bot) {
                    const bool move_top = (has_top && has_bot) ? (in.random() < 0.5) : has_top;
                    const int chosen_edge = move_top ? top_e : bot_e;
                    const auto& cands = move_top ? tmp_evade_top : tmp_evade_bot;
                    const int chosen_target = cands[draw(static_cast<int>(cands.size()))];
                    if (chosen_target != current[chosen_edge]) {
                        evaluate_single_move(current, cur_state, chosen_edge, chosen_target, d, out_value);
                        applied_kind = 0;
                        out_edge = chosen_edge;
                        out_single_target = chosen_target;
                        return true;
                    }
                }
            }

            // 2-color Kempe chain flip starting at top_e for colors (z_top, z_bot).
            const int est = next_edge_stamp();
            build_kempe_chain(current, top_e, z_top, z_bot, est);
            evaluate_kempe_or_swap(current, cur_state, z_top, z_bot, est, d, out_value);
            applied_kind = 1;
            out_source = z_top;
            out_subset_target = z_bot;
            return true;
        }
        return false;
    }

    bool propose_hub_squeeze(
        const Layers& current, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value
    ) {
        if (in.cap < 2 || hub_hotspots.empty()) return false;
        for (int tries = 0; tries < move_retry_limit; ++tries) {
            const int g = hub_hotspots[sample_weighted_index(hub_prefix)].group;
            int lo = in.cap, hi = -1;
            for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                const int l = current[in.incidence[k]];
                if (l < lo) lo = l;
                if (l > hi) hi = l;
            }
            if (lo >= hi) continue;

            tmp_lo_edges.clear();
            tmp_hi_edges.clear();
            for (int k = in.group_offsets[g]; k < in.group_offsets[g + 1]; ++k) {
                const int e = in.incidence[k];
                const int l = current[e];
                if (l == lo) tmp_lo_edges.push_back(e);
                if (l == hi) tmp_hi_edges.push_back(e);
            }
            if (tmp_lo_edges.empty() || tmp_hi_edges.empty()) continue;

            bool pick_hi = false;
            if (tmp_hi_edges.size() == 1 && tmp_lo_edges.size() > 1) {
                pick_hi = (in.random() < 0.75);
            } else if (tmp_lo_edges.size() == 1 && tmp_hi_edges.size() > 1) {
                pick_hi = (in.random() < 0.25);
            } else {
                pick_hi = (in.random() < 0.5);
            }
            const auto& side_edges = pick_hi ? tmp_hi_edges : tmp_lo_edges;
            const int edge = side_edges[draw(static_cast<int>(side_edges.size()))];
            const int old_z = current[edge];
            const int range_lo = pick_hi ? lo : (lo + 1);
            const int range_hi = pick_hi ? (hi - 1) : hi;
            if (range_lo > range_hi) continue;

            stamp_blocked_neighbors(current, edge);
            legal_targets.clear();
            for (int level = range_lo; level <= range_hi; ++level) {
                if (blocked_stamp[level] != stamp)
                    legal_targets.push_back(level);
            }
            if (!legal_targets.empty() && in.random() < 0.70) {
                const int target = legal_targets[draw(static_cast<int>(legal_targets.size()))];
                if (target != old_z) {
                    evaluate_single_move(current, cur_state, edge, target, d, out_value);
                    applied_kind = 0;
                    out_edge = edge;
                    out_single_target = target;
                    return true;
                }
            }

            const int target = range_lo + draw(range_hi - range_lo + 1);
            if (target == old_z) continue;
            const int est = next_edge_stamp();
            build_kempe_chain(current, edge, old_z, target, est);
            evaluate_kempe_or_swap(current, cur_state, old_z, target, est, d, out_value);
            applied_kind = 1;
            out_source = old_z;
            out_subset_target = target;
            return true;
        }
        return false;
    }

    bool propose_piercing_escape(
        const Layers& current, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value
    ) {
        if (in.cap < 2 || active_piercings.empty()) return false;
        for (int tries = 0; tries < move_retry_limit; ++tries) {
            const auto& ev = active_piercings[draw(static_cast<int>(active_piercings.size()))];
            const int p = ev.pen_idx;
            const int f = ev.face;
            int lo = in.cap, hi = -1;
            for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                const int l = current[in.pen_inc_edges[k]];
                if (l < lo) lo = l;
                if (l > hi) hi = l;
            }
            const int z_f = current[f];
            if (!in_pen(z_f, lo, hi)) continue;

            // (i) Evacuate non-member face f outside pillar interval [lo, hi].
            const bool try_evacuate = (in.random() < 0.70);
            if (try_evacuate) {
                stamp_blocked_neighbors(current, f);
                legal_targets.clear();
                int best_below = -1, best_above = -1;
                for (int level = 0; level < in.cap; ++level) {
                    if (level == z_f || in_pen(level, lo, hi)) continue;
                    if (blocked_stamp[level] != stamp) {
                        legal_targets.push_back(level);
                        if (level < z_f) best_below = level;
                        else if (best_above < 0) best_above = level;
                    }
                }
                if (!legal_targets.empty()) {
                    int target = legal_targets[draw(static_cast<int>(legal_targets.size()))];
                    if ((best_below >= 0 || best_above >= 0) && in.random() < 0.70) {
                        if (best_below >= 0 && best_above >= 0) {
                            target = (in.random() < 0.5) ? best_below : best_above;
                        } else {
                            target = (best_below >= 0) ? best_below : best_above;
                        }
                    }
                    evaluate_single_move(current, cur_state, f, target, d, out_value);
                    applied_kind = 0;
                    out_edge = f;
                    out_single_target = target;
                    return true;
                }
                // If all outside layers are blocked by overlap neighbors, try Kempe chain to nearest outside layer.
                int near_below = -1, near_above = -1;
                for (int level = z_f - 1; level >= 0; --level) {
                    if (!in_pen(level, lo, hi)) { near_below = level; break; }
                }
                for (int level = z_f + 1; level < in.cap; ++level) {
                    if (!in_pen(level, lo, hi)) { near_above = level; break; }
                }
                if (near_below >= 0 || near_above >= 0) {
                    int target = (near_below >= 0 && near_above >= 0)
                        ? ((in.random() < 0.5) ? near_below : near_above)
                        : ((near_below >= 0) ? near_below : near_above);
                    const int est = next_edge_stamp();
                    build_kempe_chain(current, f, z_f, target, est);
                    evaluate_kempe_or_swap(current, cur_state, z_f, target, est, d, out_value);
                    applied_kind = 1;
                    out_source = z_f;
                    out_subset_target = target;
                    return true;
                }
            }

            // (ii) Shrink vertex p's pillar endpoint past z_f.
            tmp_lo_edges.clear();
            tmp_hi_edges.clear();
            for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                const int e = in.pen_inc_edges[k];
                const int l = current[e];
                if (l == lo) tmp_lo_edges.push_back(e);
                if (l == hi) tmp_hi_edges.push_back(e);
            }
            if (tmp_lo_edges.empty() || tmp_hi_edges.empty()) continue;
            const bool pick_hi = (in.random() < 0.5);
            const auto& side_edges = pick_hi ? tmp_hi_edges : tmp_lo_edges;
            const int edge = side_edges[draw(static_cast<int>(side_edges.size()))];
            const int old_z = current[edge];
            int range_lo = pick_hi ? lo : (lo + 1);
            int range_hi = pick_hi ? (hi - 1) : hi;
            if (pick_hi) {
                const int tight_hi = std::min(hi - 1, in.penetration_mode == 0 ? z_f - 1 : z_f);
                if (tight_hi >= lo) range_hi = tight_hi;
            } else {
                const int tight_lo = std::max(lo + 1, in.penetration_mode == 0 ? z_f + 1 : z_f);
                if (tight_lo <= hi) range_lo = tight_lo;
            }
            if (range_lo > range_hi) continue;

            stamp_blocked_neighbors(current, edge);
            legal_targets.clear();
            for (int level = range_lo; level <= range_hi; ++level) {
                if (blocked_stamp[level] != stamp)
                    legal_targets.push_back(level);
            }
            if (!legal_targets.empty()) {
                const int target = legal_targets[draw(static_cast<int>(legal_targets.size()))];
                if (target != old_z) {
                    evaluate_single_move(current, cur_state, edge, target, d, out_value);
                    applied_kind = 0;
                    out_edge = edge;
                    out_single_target = target;
                    return true;
                }
            }
            const int target = range_lo + draw(range_hi - range_lo + 1);
            if (target == old_z) continue;
            const int est = next_edge_stamp();
            build_kempe_chain(current, edge, old_z, target, est);
            evaluate_kempe_or_swap(current, cur_state, old_z, target, est, d, out_value);
            applied_kind = 1;
            out_source = old_z;
            out_subset_target = target;
            return true;
        }
        return false;
    }

    bool propose_guided_op(
        int op, const Layers& current, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value
    ) {
        if (op == 0) {
            return propose_canopy_flip(
                current, cur_state, d, applied_kind,
                out_edge, out_single_target, out_source, out_subset_target, out_value
            );
        }
        if (op == 1) {
            return propose_hub_squeeze(
                current, cur_state, d, applied_kind,
                out_edge, out_single_target, out_source, out_subset_target, out_value
            );
        }
        return propose_piercing_escape(
            current, cur_state, d, applied_kind,
            out_edge, out_single_target, out_source, out_subset_target, out_value
        );
    }

    double calibrate_temperature(const Layers& current, const CostState& cur_state, double current_value) {
        const double reheat = in.is_warm_start ? in.warm_start_reheat_ratio : 1.0;
        if (in.initial_temperature > 0.0)
            return std::max(1e-3, in.initial_temperature * reheat);
        const int max_attempts = std::max(64, 4 * in.temperature_samples);
        std::vector<double> pos_deltas;
        pos_deltas.reserve(in.temperature_samples);
        StateDelta sdelta;
        int e = 0, t = 0, s = 0, tgt = 0, ak = 0;
        for (int attempt = 0; attempt < max_attempts && !expired(); ++attempt) {
            double cand_val = current_value;
            bool ok = false;
            int guided_op = -1;
            if (has_guided && in.random() < in.guided_prob) {
                guided_op = pick_active_guided_op();
            }
            if (guided_op >= 0) {
                ok = propose_guided_op(guided_op, current, cur_state, sdelta, ak, e, t, s, tgt, cand_val);
            } else {
                const int move = pick_weighted_move();
                if (move == 0) {
                    ok = propose_single_move(current, cur_state, sdelta, e, t, cand_val);
                } else if (move == 1 || move == 2) {
                    ok = propose_swap_or_kempe(current, move, cur_state, sdelta, s, tgt, cand_val);
                } else {
                    ok = propose_shift(current, cur_state, sdelta, s, tgt, cand_val);
                }
            }
            if (!ok) continue;
            const double delta = cand_val - current_value;
            if (delta > tolerance) {
                pos_deltas.push_back(delta);
                if (static_cast<int>(pos_deltas.size()) >= in.temperature_samples)
                    break;
            }
        }
        if (pos_deltas.empty()) return 1e-3;
        const double target_acc = in.target_acceptance * reheat;
        const double max_delta = *std::max_element(pos_deltas.begin(), pos_deltas.end());
        double lo = 1e-9;
        double hi = max_delta / std::max(1e-9, -std::log(target_acc)) * 2.0 + 1.0;
        const double denom = static_cast<double>(pos_deltas.size());
        for (int iter = 0; iter < 48; ++iter) {
            const double mid = 0.5 * (lo + hi);
            double acc = 0.0;
            for (double d : pos_deltas) acc += std::exp(-d / mid);
            acc /= denom;
            if (acc < target_acc)
                lo = mid;
            else
                hi = mid;
        }
        return std::max(1e-3, 0.5 * (lo + hi));
    }

    int sweep_free_edges_once(Layers& layers) {
        int updates = 0;
        std::vector<double> deltas(in.cap);
        std::vector<int> prefix(in.cap + 1);
        double total = 0;
        for (int layer : layers) total += layer;
        for (int component = 0; component < in.component_count; ++component) {
            for (int k = in.component_offsets[component]; k < in.component_offsets[component + 1]; ++k) {
                if (expired()) return updates;
                const int edge = in.free_edges[k], old = layers[edge];
                std::fill(deltas.begin(), deltas.end(), 0.0);
                if (in.flags & 1) {
                    for (int group : all_edge_groups[edge]) {
                        int low = in.cap, high = -1;
                        for (int member = in.group_offsets[group]; member < in.group_offsets[group + 1]; ++member) {
                            if (in.incidence[member] == edge) continue;
                            const int layer = layers[in.incidence[member]];
                            low = std::min(low, layer);
                            high = std::max(high, layer);
                        }
                        const double old_span = std::max(high, old) - std::min(low, old);
                        const double degree = in.group_offsets[group + 1] - in.group_offsets[group];
                        for (int target = 0; target < in.cap; ++target) {
                            const double span = std::max(high, target) - std::min(low, target);
                            deltas[target] += span - old_span;
                            if (in.degree_factor)
                                deltas[target] += in.degree_factor * degree * (span * span - old_span * old_span);
                        }
                    }
                }
                if (in.quadratic_factor) {
                    double weight = in.reg * (in.n - 1);
                    double weighted_layer = in.reg * (total - old);
                    for (const auto& [neighbor, shared_weight] : all_pair_neighbors[edge]) {
                        weight += shared_weight;
                        weighted_layer += shared_weight * layers[neighbor];
                    }
                    for (int target = 0; target < in.cap; ++target) {
                        deltas[target] += in.quadratic_factor * (target - old) *
                            ((static_cast<double>(target) + old) * weight - 2 * weighted_layer);
                    }
                }
                if (in.gamma > 0.0) {
                    for (int p : all_pen_inc[edge]) {
                        int ol = in.cap, oh = -1;
                        for (int m = in.pen_inc_offsets[p]; m < in.pen_inc_offsets[p + 1]; ++m) {
                            if (in.pen_inc_edges[m] == edge) continue;
                            const int layer = layers[in.pen_inc_edges[m]];
                            if (layer < ol) ol = layer;
                            if (layer > oh) oh = layer;
                        }
                        std::fill(prefix.begin(), prefix.end(), 0);
                        for (int m = in.pen_nm_offsets[p]; m < in.pen_nm_offsets[p + 1]; ++m)
                            ++prefix[layers[in.pen_nm_edges[m]] + 1];
                        for (int l = 1; l <= in.cap; ++l) prefix[l] += prefix[l - 1];
                        const int old_low = std::min(ol, old), old_high = std::max(oh, old);
                        auto count_range = [&](int lo, int hi) -> int {
                            if (lo >= hi) return 0;
                            if (in.penetration_mode)
                                return (lo + 1 < hi) ? (prefix[hi] - prefix[lo + 1]) : 0;
                            return prefix[hi + 1] - prefix[lo];
                        };
                        const int old_cnt = count_range(old_low, old_high);
                        for (int target = 0; target < in.cap; ++target) {
                            const int new_cnt = count_range(std::min(ol, target), std::max(oh, target));
                            if (new_cnt != old_cnt)
                                deltas[target] += in.gamma * (new_cnt - old_cnt);
                        }
                    }
                    for (int p : all_pen_nm[edge]) {
                        int vl = in.cap, vh = -1;
                        for (int m = in.pen_inc_offsets[p]; m < in.pen_inc_offsets[p + 1]; ++m) {
                            const int layer = layers[in.pen_inc_edges[m]];
                            if (layer < vl) vl = layer;
                            if (layer > vh) vh = layer;
                        }
                        if (vl < vh) {
                            const int was_in = in_pen(old, vl, vh) ? 1 : 0;
                            for (int target = 0; target < in.cap; ++target) {
                                const int is_in = in_pen(target, vl, vh) ? 1 : 0;
                                if (is_in != was_in)
                                    deltas[target] += in.gamma * (is_in - was_in);
                            }
                        }
                    }
                }
                if (has_proj) {
                    const int stride = in.proj_stride;
                    for (int pk = in.proj_adj_offsets[edge]; pk < in.proj_adj_offsets[edge + 1]; ++pk) {
                        const int nb_z = layers[in.proj_adj_neighbors[pk]];
                        const int row = in.proj_adj_row[pk];
                        const int* trow = in.proj_table + static_cast<std::size_t>(row) * stride;
                        if (in.proj_mode == 0) {
                            const int old_cnt = trow[std::abs(old - nb_z)];
                            for (int target = 0; target < in.cap; ++target) {
                                const int new_cnt = trow[std::abs(target - nb_z)];
                                if (new_cnt != old_cnt)
                                    deltas[target] += proj_scale * (new_cnt - old_cnt);
                            }
                        } else {
                            const int sign = in.proj_adj_is_left[pk] ? 1 : -1;
                            const int old_cnt = trow[sign * (old - nb_z) + in.proj_offset];
                            for (int target = 0; target < in.cap; ++target) {
                                const int new_cnt = trow[sign * (target - nb_z) + in.proj_offset];
                                if (new_cnt != old_cnt)
                                    deltas[target] += proj_scale * (new_cnt - old_cnt);
                            }
                        }
                    }
                }
                if (has_canopy) {
                    for (int ck = in.canopy_adj_offsets[edge]; ck < in.canopy_adj_offsets[edge + 1]; ++ck) {
                        const int nb = in.canopy_adj_neighbors[ck];
                        const int nb_z = layers[nb];
                        const int row = in.canopy_adj_row[ck];
                        const int is_left = in.canopy_adj_is_left[ck];
                        const double old_c = canopy_pair_cost(edge, old, nb, nb_z, row, is_left);
                        for (int target = 0; target < in.cap; ++target) {
                            const double new_c = canopy_pair_cost(edge, target, nb, nb_z, row, is_left);
                            if (new_c != old_c)
                                deltas[target] += in.canopy_weight * (new_c - old_c);
                        }
                    }
                }
                const auto best = std::min_element(deltas.begin(), deltas.end());
                if (*best < -tolerance) {
                    const int target = static_cast<int>(best - deltas.begin());
                    layers[edge] = target;
                    total += target - old;
                    ++updates;
                }
            }
        }
        return updates;
    }

    int shift_free_components(Layers& layers) {
        int updates = 0;
        double total_sum = 0;
        for (int layer : layers) total_sum += layer;
        std::vector<double> deltas(in.cap);
        for (const auto& rec : comp_records) {
            if (expired()) return updates;
            std::fill(deltas.begin(), deltas.end(), 0.0);
            if (in.flags & 1) {
                for (const auto& sg : rec.shared_groups) {
                    int comp_low = in.cap, comp_high = -1;
                    for (int e : sg.comp_in) {
                        const int l = layers[e];
                        if (l < comp_low) comp_low = l;
                        if (l > comp_high) comp_high = l;
                    }
                    if (!sg.ext.empty()) {
                        int ext_low = in.cap, ext_high = -1;
                        for (int e : sg.ext) {
                            const int l = layers[e];
                            if (l < ext_low) ext_low = l;
                            if (l > ext_high) ext_high = l;
                        }
                        const double old_span = std::max(ext_high, comp_high) - std::min(ext_low, comp_low);
                        for (int t = 0; t < in.cap; ++t) {
                            const double new_span = std::max(ext_high, t) - std::min(ext_low, t);
                            deltas[t] += new_span - old_span;
                            if (in.degree_factor)
                                deltas[t] += in.degree_factor * sg.degree * (new_span * new_span - old_span * old_span);
                        }
                    } else {
                        const double old_span = comp_high - comp_low;
                        const double penalty = -old_span - in.degree_factor * sg.degree * old_span * old_span;
                        for (int t = 0; t < in.cap; ++t) deltas[t] += penalty;
                    }
                }
            }
            if (in.quadratic_factor) {
                const double m = static_cast<double>(rec.comp.size());
                double comp_sum = 0, comp_sq = 0;
                for (int e : rec.comp) {
                    const double z = layers[e];
                    comp_sum += z;
                    comp_sq += z * z;
                }
                double ext_weighted = in.reg * m * (total_sum - comp_sum);
                for (const auto& ep : rec.ext_pairs)
                    ext_weighted += ep.weight * layers[ep.right];
                double old_term = 0.0;
                for (const auto& ip : rec.int_pairs) {
                    const double gap = layers[ip.left] - layers[ip.right];
                    old_term += ip.weight * gap * gap;
                }
                for (std::size_t idx = 0; idx < rec.comp.size(); ++idx) {
                    const double z = layers[rec.comp[idx]];
                    old_term += rec.ext_w_per_edge[idx] * (z * z);
                }
                for (const auto& ep : rec.ext_pairs)
                    old_term -= 2.0 * ep.weight * layers[ep.left] * layers[ep.right];
                if (in.reg)
                    old_term += in.reg * (in.n * comp_sq - comp_sum * (2.0 * total_sum - comp_sum));
                for (int t = 0; t < in.cap; ++t) {
                    const double dt = t;
                    deltas[t] += in.quadratic_factor * (
                        rec.ext_shared_weight * (dt * dt) - 2.0 * ext_weighted * dt - old_term
                    );
                }
            }
            if (in.gamma > 0.0) {
                for (const auto& pr : rec.pen_records) {
                    int old_low = in.cap, old_high = -1;
                    for (int e : pr.inc_all) {
                        const int l = layers[e];
                        if (l < old_low) old_low = l;
                        if (l > old_high) old_high = l;
                    }
                    int old_cnt = 0;
                    if (old_low < old_high) {
                        for (int e : pr.nm_all) {
                            if (in_pen(layers[e], old_low, old_high)) ++old_cnt;
                        }
                    }
                    int ext_low = in.cap, ext_high = -1;
                    if (pr.in_inc && !pr.ext_inc.empty()) {
                        for (int e : pr.ext_inc) {
                            const int l = layers[e];
                            if (l < ext_low) ext_low = l;
                            if (l > ext_high) ext_high = l;
                        }
                    }
                    for (int t = 0; t < in.cap; ++t) {
                        int nl = old_low, nh = old_high;
                        if (pr.in_inc) {
                            if (!pr.ext_inc.empty()) {
                                nl = std::min(ext_low, t);
                                nh = std::max(ext_high, t);
                            } else {
                                nl = t;
                                nh = t;
                            }
                        }
                        int new_cnt = 0;
                        if (nl < nh) {
                            for (int e : pr.ext_nm) {
                                if (in_pen(layers[e], nl, nh)) ++new_cnt;
                            }
                            if (pr.comp_nm_count && in_pen(t, nl, nh))
                                new_cnt += pr.comp_nm_count;
                        }
                        if (new_cnt != old_cnt)
                            deltas[t] += in.gamma * (new_cnt - old_cnt);
                    }
                }
            }
            if (has_proj) {
                const int stride = in.proj_stride;
                for (const auto& ip : rec.proj_int) {
                    const int* trow = in.proj_table + static_cast<std::size_t>(ip.row) * stride;
                    const int sign = ip.is_left ? 1 : -1;
                    const int old_cnt = (in.proj_mode == 0)
                        ? trow[std::abs(layers[ip.left] - layers[ip.right])]
                        : trow[sign * (layers[ip.left] - layers[ip.right]) + in.proj_offset];
                    const int new_cnt = trow[in.proj_offset];
                    if (new_cnt != old_cnt) {
                        const double diff = proj_scale * (new_cnt - old_cnt);
                        for (int t = 0; t < in.cap; ++t) deltas[t] += diff;
                    }
                }
                for (const auto& ep : rec.proj_ext) {
                    const int* trow = in.proj_table + static_cast<std::size_t>(ep.row) * stride;
                    const int ext_z = layers[ep.ext_edge];
                    if (in.proj_mode == 0) {
                        const int old_cnt = trow[std::abs(layers[ep.comp_edge] - ext_z)];
                        for (int t = 0; t < in.cap; ++t) {
                            const int new_cnt = trow[std::abs(t - ext_z)];
                            if (new_cnt != old_cnt)
                                deltas[t] += proj_scale * (new_cnt - old_cnt);
                        }
                    } else {
                        const int sign = ep.is_left ? 1 : -1;
                        const int old_cnt = trow[sign * (layers[ep.comp_edge] - ext_z) + in.proj_offset];
                        for (int t = 0; t < in.cap; ++t) {
                            const int new_cnt = trow[sign * (t - ext_z) + in.proj_offset];
                            if (new_cnt != old_cnt)
                                deltas[t] += proj_scale * (new_cnt - old_cnt);
                        }
                    }
                }
            }
            if (has_canopy) {
                for (const auto& ip : rec.canopy_int) {
                    const double old_c = canopy_pair_cost(
                        ip.left, layers[ip.left], ip.right, layers[ip.right], ip.row, ip.is_left
                    );
                    if (old_c != 0.0) {
                        // Moving the entire component to any single layer t sets z_left == z_right == t => cost 0.
                        const double diff = -in.canopy_weight * old_c;
                        for (int t = 0; t < in.cap; ++t) deltas[t] += diff;
                    }
                }
                for (const auto& ep : rec.canopy_ext) {
                    const int ext_z = layers[ep.ext_edge];
                    const double old_c = canopy_pair_cost(
                        ep.comp_edge, layers[ep.comp_edge], ep.ext_edge, ext_z, ep.row, ep.is_left
                    );
                    for (int t = 0; t < in.cap; ++t) {
                        const double new_c = canopy_pair_cost(
                            ep.comp_edge, t, ep.ext_edge, ext_z, ep.row, ep.is_left
                        );
                        if (new_c != old_c)
                            deltas[t] += in.canopy_weight * (new_c - old_c);
                    }
                }
            }
            const auto best = std::min_element(deltas.begin(), deltas.end());
            if (*best < -tolerance) {
                const int target = static_cast<int>(best - deltas.begin());
                double old_sum = 0;
                int changed = 0;
                for (int e : rec.comp) {
                    old_sum += layers[e];
                    if (layers[e] != target) ++changed;
                    layers[e] = target;
                }
                total_sum += static_cast<double>(rec.comp.size()) * target - old_sum;
                updates += changed;
            }
        }
        return updates;
    }

    void place_free_edges(Layers& layers, bool compact_result) {
        while (!expired()) {
            const int sweep_upd = sweep_free_edges_once(layers);
            const int comp_upd = shift_free_components(layers);
            out.updates += sweep_upd + comp_upd;
            const bool moved = (sweep_upd + comp_upd) > 0;
            if (compact_result) {
                const bool compressed = compact(layers);
                if (!moved && !compressed) break;
            } else if (!moved) {
                break;
            }
        }
        if (compact_result) compact(layers);
    }
};
}

extern "C" COMPACT_EXPORT int compact_search_abi_version() noexcept {
    return 1;
}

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
) noexcept {
    if (poly_count < 0 || pair_count < 0 || cap < 1 || !out_table) return 1;
    if (poly_count > 0 && (!poly_offsets || !bounds)) return 1;
    if (pair_count > 0 && (!cand_left || !cand_right)) return 1;
    try {
        const int width = 2 * cap - 1;
        std::vector<double> areas(poly_count, 0.0);
        for (int p = 0; p < poly_count; ++p) {
            const int start = poly_offsets[p], stop = poly_offsets[p + 1];
            const int nv = stop - start;
            if (nv >= 3) {
                areas[p] = polygon_signed_area(poly_x + start, poly_y + start, nv);
            }
        }
        PolyWork work;
        for (int idx = 0; idx < pair_count; ++idx) {
            const int l = cand_left[idx], r = cand_right[idx];
            if (l < 0 || l >= poly_count || r < 0 || r >= poly_count) return 1;
            const int sa = poly_offsets[l], ea = poly_offsets[l + 1], na = ea - sa;
            const int sb = poly_offsets[r], eb = poly_offsets[r + 1], nb = eb - sb;
            const double a_minx = bounds[4 * l + 0], a_miny = bounds[4 * l + 1];
            const double a_maxx = bounds[4 * l + 2], a_maxy = bounds[4 * l + 3];
            const double b_minx = bounds[4 * r + 0], b_miny = bounds[4 * r + 1];
            const double b_maxx = bounds[4 * r + 2], b_maxy = bounds[4 * r + 3];
            std::int32_t* row_out = out_table + static_cast<std::size_t>(idx) * width;
            if (a_maxx < b_minx || b_maxx < a_minx) {
                std::fill_n(row_out, width, 0);
                continue;
            }
            for (int dz = -(cap - 1); dz < cap; ++dz) {
                const double sh = dz * z_step_norm;
                if (a_miny + sh > b_maxy || b_miny > a_maxy + sh) {
                    row_out[dz + (cap - 1)] = 0;
                    continue;
                }
                if (na < 3 || nb < 3 || areas[l] <= 0.0 || areas[r] <= 0.0) {
                    row_out[dz + (cap - 1)] = -1;
                    continue;
                }
                row_out[dz + (cap - 1)] = simple_poly_overlap_status(
                    poly_x + sa, poly_y + sa, na, sh, areas[l],
                    poly_x + sb, poly_y + sb, nb, areas[r],
                    area_eps, work
                );
            }
        }
        return 0;
    } catch (...) {
        return 2;
    }
}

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
) noexcept {
    if (poly_count < 0 || pair_count < 0 || cap < 1 || area_eps < 0.0) return 1;
    if (pair_count == 0) return 0;
    if (!out_table || !cand_left || !cand_right) return 1;
    if (poly_count > 0 && (!poly_offsets0 || !bounds0 || !poly_offsets1 || !bounds1)) return 1;
    try {
        std::vector<double> areas0(poly_count, 0.0);
        std::vector<double> areas1(poly_count, 0.0);
        for (int p = 0; p < poly_count; ++p) {
            const int s0 = poly_offsets0[p], e0 = poly_offsets0[p + 1];
            if (e0 - s0 >= 3 && poly_x0 && poly_y0) {
                areas0[p] = polygon_signed_area(poly_x0 + s0, poly_y0 + s0, e0 - s0);
            }
            const int s1 = poly_offsets1[p], e1 = poly_offsets1[p + 1];
            if (e1 - s1 >= 3 && poly_x1 && poly_y1) {
                areas1[p] = polygon_signed_area(poly_x1 + s1, poly_y1 + s1, e1 - s1);
            }
        }
        PolyWork work;
        auto eval_axis = [&](int l, int r, double sh,
                             const std::int32_t* offsets, const double* px, const double* py,
                             const double* bounds, const std::vector<double>& areas) noexcept -> double {
            const double a_minx = bounds[4 * l + 0], a_miny = bounds[4 * l + 1];
            const double a_maxx = bounds[4 * l + 2], a_maxy = bounds[4 * l + 3];
            const double b_minx = bounds[4 * r + 0], b_miny = bounds[4 * r + 1];
            const double b_maxx = bounds[4 * r + 2], b_maxy = bounds[4 * r + 3];
            if (a_maxx < b_minx || b_maxx < a_minx) return 0.0;
            if (a_miny + sh > b_maxy || b_miny > a_maxy + sh) return 0.0;
            const int sa = offsets[l], ea = offsets[l + 1], na = ea - sa;
            const int sb = offsets[r], eb = offsets[r + 1], nb = eb - sb;
            if (na < 3 || nb < 3 || areas[l] <= 0.0 || areas[r] <= 0.0 || !px || !py) {
                return -1.0;
            }
            const double res = simple_poly_overlap_area(
                px + sa, py + sa, na, sh, areas[l],
                px + sb, py + sb, nb, areas[r],
                work
            );
            if (res >= 0.0 && res <= area_eps) return 0.0;
            return res;
        };

        for (int idx = 0; idx < pair_count; ++idx) {
            const int l = cand_left[idx], r = cand_right[idx];
            if (l < 0 || l >= poly_count || r < 0 || r >= poly_count) return 1;
            double* row_out = out_table + static_cast<std::size_t>(idx) * cap;
            {
                const double a0 = eval_axis(l, r, 0.0, poly_offsets0, poly_x0, poly_y0, bounds0, areas0);
                const double a1 = (a0 < 0.0) ? -1.0
                    : eval_axis(l, r, 0.0, poly_offsets1, poly_x1, poly_y1, bounds1, areas1);
                row_out[0] = (a0 < 0.0 || a1 < 0.0) ? -1.0 : 0.5 * (a0 + a1);
            }
            for (int d = 1; d < cap; ++d) {
                const double sh = static_cast<double>(d) * z_step_norm;
                const double a0p = eval_axis(l, r, sh, poly_offsets0, poly_x0, poly_y0, bounds0, areas0);
                if (a0p < 0.0) { row_out[d] = -1.0; continue; }
                const double a0n = eval_axis(l, r, -sh, poly_offsets0, poly_x0, poly_y0, bounds0, areas0);
                if (a0n < 0.0) { row_out[d] = -1.0; continue; }
                const double a1p = eval_axis(l, r, sh, poly_offsets1, poly_x1, poly_y1, bounds1, areas1);
                if (a1p < 0.0) { row_out[d] = -1.0; continue; }
                const double a1n = eval_axis(l, r, -sh, poly_offsets1, poly_x1, poly_y1, bounds1, areas1);
                if (a1n < 0.0) { row_out[d] = -1.0; continue; }
                row_out[d] = 0.25 * (a0p + a0n + a1p + a1n);
            }
        }
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COMPACT_EXPORT int compact_search(const SearchInput* input, SearchOutput* output) noexcept {
    if (!input || !output || input->n < 1 || input->cap < 1 ||
        input->budget < 0 || input->move_count < 1 || !input->randbelow ||
        !input->random || !input->record) return 1;
    try {
        static constexpr int default_weights[4] = {40, 40, 10, 10};
        const int max_init = *std::max_element(input->initial, input->initial + input->n);
        SearchParams params{};
        params.n = input->n;
        params.cap = input->cap;
        params.budget = input->budget;
        params.flags = input->flags;
        params.quadratic_factor = input->quadratic_factor;
        params.reg = input->reg;
        params.degree_factor = input->degree_factor;
        params.gamma = 0.0;
        params.remaining_seconds = input->remaining_seconds;
        params.target_acceptance = 0.20;
        params.initial_temperature = -1.0;
        params.warm_start_reheat_ratio = 0.4;
        params.temperature_samples = 64;
        params.free_update_interval = 100;
        params.is_warm_start = (max_init + 1 < input->cap) ? 1 : 0;
        params.initial = input->initial;
        params.adj_offsets = input->adj_offsets;
        params.adj = input->adj;
        params.group_offsets = input->group_offsets;
        params.incidence = input->incidence;
        params.group_count = input->group_count;
        params.pair_count = input->pair_count;
        params.left = input->left;
        params.right = input->right;
        params.weights = input->weights;
        params.move_count = input->move_count;
        params.moves = input->moves;
        params.move_weights.reserve(input->move_count);
        for (int i = 0; i < input->move_count; ++i) {
            const int move_id = input->moves[i];
            params.move_weights.push_back((0 <= move_id && move_id < 4) ? default_weights[move_id] : 1);
        }
        params.component_count = input->component_count;
        params.component_offsets = input->component_offsets;
        params.free_edges = input->free_edges;
        params.randbelow = input->randbelow;
        params.random = input->random;
        params.record = input->record;

        SearchOutputV4 v4_out{};
        v4_out.layers = output->layers;
        v4_out.attempted = output->attempted;
        v4_out.evaluated = output->evaluated;
        v4_out.accepted = output->accepted;
        Search(params, v4_out).run();
        output->iterations = v4_out.iterations;
        output->updates = v4_out.updates;
        output->timed_out = v4_out.timed_out;
        output->value = v4_out.value;
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COMPACT_EXPORT int compact_search_v2(const SearchInputV2* input, SearchOutputV2* output) noexcept {
    if (!input || !output || input->n < 1 || input->cap < 1 ||
        input->budget < 0 || input->move_count < 1 || !input->moves ||
        !input->move_weights || !input->randbelow || !input->random ||
        !input->record || input->temperature_samples < 1) return 1;
    try {
        SearchParams params{};
        params.n = input->n;
        params.cap = input->cap;
        params.budget = input->budget;
        params.flags = input->flags;
        params.quadratic_factor = input->quadratic_factor;
        params.reg = input->reg;
        params.degree_factor = input->degree_factor;
        params.gamma = input->gamma;
        params.remaining_seconds = input->remaining_seconds;
        params.target_acceptance = input->target_acceptance;
        params.initial_temperature = input->initial_temperature;
        params.warm_start_reheat_ratio = input->warm_start_reheat_ratio;
        params.temperature_samples = input->temperature_samples;
        params.free_update_interval = input->free_update_interval;
        params.is_warm_start = input->is_warm_start;
        params.initial = input->initial;
        params.adj_offsets = input->adj_offsets;
        params.adj = input->adj;
        params.group_offsets = input->group_offsets;
        params.incidence = input->incidence;
        params.group_count = input->group_count;
        params.pair_count = input->pair_count;
        params.left = input->left;
        params.right = input->right;
        params.weights = input->weights;
        params.move_count = input->move_count;
        params.moves = input->moves;
        params.move_weights.assign(input->move_weights, input->move_weights + input->move_count);
        params.component_count = input->component_count;
        params.component_offsets = input->component_offsets;
        params.free_edges = input->free_edges;
        params.pen_vertex_count = input->pen_vertex_count;
        params.pen_inc_offsets = input->pen_inc_offsets;
        params.pen_inc_edges = input->pen_inc_edges;
        params.pen_nm_offsets = input->pen_nm_offsets;
        params.pen_nm_edges = input->pen_nm_edges;
        params.randbelow = input->randbelow;
        params.random = input->random;
        params.record = input->record;

        SearchOutputV4 v4_out{};
        v4_out.layers = output->layers;
        v4_out.attempted = output->attempted;
        v4_out.evaluated = output->evaluated;
        v4_out.accepted = output->accepted;
        Search(params, v4_out).run();
        output->iterations = v4_out.iterations;
        output->updates = v4_out.updates;
        output->timed_out = v4_out.timed_out;
        output->value = v4_out.value;
        output->start_temperature = v4_out.start_temperature;
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COMPACT_EXPORT int compact_search_v3(const SearchInputV3* input, SearchOutputV2* output) noexcept {
    if (!input || !output || input->n < 1 || input->cap < 1 ||
        input->budget < 0 || input->move_count < 1 || !input->moves ||
        !input->move_weights || !input->randbelow || !input->random ||
        !input->record || input->temperature_samples < 1) return 1;
    if (input->proj_weight > 0.0 && input->proj_pair_count > 0 &&
        (!input->proj_adj_offsets || !input->proj_adj_neighbors ||
         !input->proj_adj_row || !input->proj_table || input->proj_stride < 1)) {
        return 1;
    }
    try {
        SearchParams params{};
        params.n = input->n;
        params.cap = input->cap;
        params.budget = input->budget;
        params.flags = input->flags;
        params.quadratic_factor = input->quadratic_factor;
        params.reg = input->reg;
        params.degree_factor = input->degree_factor;
        params.gamma = input->gamma;
        params.remaining_seconds = input->remaining_seconds;
        params.target_acceptance = input->target_acceptance;
        params.initial_temperature = input->initial_temperature;
        params.warm_start_reheat_ratio = input->warm_start_reheat_ratio;
        params.temperature_samples = input->temperature_samples;
        params.free_update_interval = input->free_update_interval;
        params.is_warm_start = input->is_warm_start;
        params.initial = input->initial;
        params.adj_offsets = input->adj_offsets;
        params.adj = input->adj;
        params.group_offsets = input->group_offsets;
        params.incidence = input->incidence;
        params.group_count = input->group_count;
        params.pair_count = input->pair_count;
        params.left = input->left;
        params.right = input->right;
        params.weights = input->weights;
        params.move_count = input->move_count;
        params.moves = input->moves;
        params.move_weights.assign(input->move_weights, input->move_weights + input->move_count);
        params.component_count = input->component_count;
        params.component_offsets = input->component_offsets;
        params.free_edges = input->free_edges;
        params.pen_vertex_count = input->pen_vertex_count;
        params.pen_inc_offsets = input->pen_inc_offsets;
        params.pen_inc_edges = input->pen_inc_edges;
        params.pen_nm_offsets = input->pen_nm_offsets;
        params.pen_nm_edges = input->pen_nm_edges;
        params.penetration_mode = input->penetration_mode;
        params.proj_weight = input->proj_weight;
        params.proj_mode = input->proj_mode;
        params.proj_stride = input->proj_stride;
        params.proj_offset = input->proj_offset;
        params.proj_pair_count = input->proj_pair_count;
        params.proj_adj_offsets = input->proj_adj_offsets;
        params.proj_adj_neighbors = input->proj_adj_neighbors;
        params.proj_adj_row = input->proj_adj_row;
        params.proj_adj_is_left = input->proj_adj_is_left;
        params.proj_table = input->proj_table;
        params.randbelow = input->randbelow;
        params.random = input->random;
        params.record = input->record;

        SearchOutputV4 v4_out{};
        v4_out.layers = output->layers;
        v4_out.attempted = output->attempted;
        v4_out.evaluated = output->evaluated;
        v4_out.accepted = output->accepted;
        Search(params, v4_out).run();
        output->iterations = v4_out.iterations;
        output->updates = v4_out.updates;
        output->timed_out = v4_out.timed_out;
        output->value = v4_out.value;
        output->start_temperature = v4_out.start_temperature;
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COMPACT_EXPORT int compact_search_v4(const SearchInputV4* input, SearchOutputV4* output) noexcept {
    if (!input || !output || input->n < 1 || input->cap < 1 ||
        input->budget < 0 || input->move_count < 1 || !input->moves ||
        !input->move_weights || !input->randbelow || !input->random ||
        !input->record || input->temperature_samples < 1) return 1;
    if (input->proj_weight > 0.0 && input->proj_pair_count > 0 &&
        (!input->proj_adj_offsets || !input->proj_adj_neighbors ||
         !input->proj_adj_row || !input->proj_table || input->proj_stride < 1)) {
        return 1;
    }
    if (input->canopy_weight > 0.0 && input->canopy_pair_count > 0) {
        if (!input->canopy_adj_offsets || !input->canopy_adj_neighbors ||
            !input->canopy_adj_row || !input->canopy_adj_is_left ||
            !input->canopy_w_pos || !input->canopy_w_neg || !input->canopy_table ||
            input->canopy_stride < input->cap) {
            return 1;
        }
        if (input->canopy_eta > 0.0 && !input->edge_inv_proj_area) {
            return 1;
        }
    }
    if (input->canopy_weight < 0.0 || input->canopy_eta < 0.0 ||
        input->guided_prob < 0.0 || input->guided_prob > 1.0) {
        return 1;
    }
    try {
        SearchParams params{};
        params.n = input->n;
        params.cap = input->cap;
        params.budget = input->budget;
        params.flags = input->flags;
        params.quadratic_factor = input->quadratic_factor;
        params.reg = input->reg;
        params.degree_factor = input->degree_factor;
        params.gamma = input->gamma;
        params.remaining_seconds = input->remaining_seconds;
        params.target_acceptance = input->target_acceptance;
        params.initial_temperature = input->initial_temperature;
        params.warm_start_reheat_ratio = input->warm_start_reheat_ratio;
        params.temperature_samples = input->temperature_samples;
        params.free_update_interval = input->free_update_interval;
        params.is_warm_start = input->is_warm_start;
        params.initial = input->initial;
        params.adj_offsets = input->adj_offsets;
        params.adj = input->adj;
        params.group_offsets = input->group_offsets;
        params.incidence = input->incidence;
        params.group_count = input->group_count;
        params.pair_count = input->pair_count;
        params.left = input->left;
        params.right = input->right;
        params.weights = input->weights;
        params.move_count = input->move_count;
        params.moves = input->moves;
        params.move_weights.assign(input->move_weights, input->move_weights + input->move_count);
        params.component_count = input->component_count;
        params.component_offsets = input->component_offsets;
        params.free_edges = input->free_edges;
        params.pen_vertex_count = input->pen_vertex_count;
        params.pen_inc_offsets = input->pen_inc_offsets;
        params.pen_inc_edges = input->pen_inc_edges;
        params.pen_nm_offsets = input->pen_nm_offsets;
        params.pen_nm_edges = input->pen_nm_edges;
        params.penetration_mode = input->penetration_mode;
        params.proj_weight = input->proj_weight;
        params.proj_mode = input->proj_mode;
        params.proj_stride = input->proj_stride;
        params.proj_offset = input->proj_offset;
        params.proj_pair_count = input->proj_pair_count;
        params.proj_adj_offsets = input->proj_adj_offsets;
        params.proj_adj_neighbors = input->proj_adj_neighbors;
        params.proj_adj_row = input->proj_adj_row;
        params.proj_adj_is_left = input->proj_adj_is_left;
        params.proj_table = input->proj_table;
        params.canopy_weight = input->canopy_weight;
        params.canopy_eta = input->canopy_eta;
        params.canopy_stride = input->canopy_stride;
        params.canopy_pair_count = input->canopy_pair_count;
        params.canopy_adj_offsets = input->canopy_adj_offsets;
        params.canopy_adj_neighbors = input->canopy_adj_neighbors;
        params.canopy_adj_row = input->canopy_adj_row;
        params.canopy_adj_is_left = input->canopy_adj_is_left;
        params.canopy_w_pos = input->canopy_w_pos;
        params.canopy_w_neg = input->canopy_w_neg;
        params.edge_inv_proj_area = input->edge_inv_proj_area;
        params.canopy_table = input->canopy_table;
        params.guided_prob = input->guided_prob;
        params.guided_ops_mask = input->guided_ops_mask;
        params.guided_refresh_accepts = input->guided_refresh_accepts;
        params.guided_refresh_iters = input->guided_refresh_iters;
        params.guided_top_m = input->guided_top_m;
        params.randbelow = input->randbelow;
        params.random = input->random;
        params.record = input->record;

        Search(params, *output).run();
        return 0;
    } catch (...) {
        return 2;
    }
}
