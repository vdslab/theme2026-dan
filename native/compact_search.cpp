#include "compact_search.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
using Layers = std::vector<std::int32_t>;
constexpr double tolerance = 1e-9;
constexpr int move_retry_limit = 4;

// Deterministic xoshiro256++ PRNG seeded via splitmix64.
struct Xoshiro256pp {
    std::uint64_t s[4]{};

    static inline std::uint64_t rotl(std::uint64_t x, int k) noexcept {
        return (x << k) | (x >> (64 - k));
    }

    static inline std::uint64_t splitmix64(std::uint64_t& x) noexcept {
        std::uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    explicit Xoshiro256pp(std::uint64_t seed = 0) noexcept {
        std::uint64_t sm = seed;
        s[0] = splitmix64(sm);
        s[1] = splitmix64(sm);
        s[2] = splitmix64(sm);
        s[3] = splitmix64(sm);
    }

    inline std::uint64_t next() noexcept {
        const std::uint64_t result = rotl(s[0] + s[3], 23) + s[0];
        const std::uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }

    inline double next_double() noexcept {
        return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
    }

    inline std::uint32_t randbelow(std::uint32_t limit) noexcept {
        if (limit <= 1u) return 0u;
        std::uint32_t x = static_cast<std::uint32_t>(next());
        std::uint64_t m = static_cast<std::uint64_t>(x) * static_cast<std::uint64_t>(limit);
        std::uint32_t l = static_cast<std::uint32_t>(m);
        if (l < limit) {
            const std::uint32_t t = (0u - limit) % limit;
            while (l < t) {
                x = static_cast<std::uint32_t>(next());
                m = static_cast<std::uint64_t>(x) * static_cast<std::uint64_t>(limit);
                l = static_cast<std::uint32_t>(m);
            }
        }
        return static_cast<std::uint32_t>(m >> 32);
    }
};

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
    bool is_v5 = false;
    double pillar_scale = 1.0;
    double quadratic_factor, reg, degree_factor, gamma, remaining_seconds;
    double target_acceptance, initial_temperature, warm_start_reheat_ratio;
    std::int32_t temperature_samples, free_update_interval, is_warm_start;
    std::int32_t temperature_walk_samples = 0;
    std::int32_t strict_fixed_k = 0;
    std::int32_t adaptive_t0 = 0;
    std::int32_t use_internal_rng = 0;
    std::int32_t eval_only = 0;
    std::uint64_t rng_seed = 0;
    std::int32_t verify_drift_interval = 1024;
    std::int32_t record_capacity = 0;
    std::int32_t curve_sample_every = 0;
    std::int32_t curve_capacity = 0;
    const std::int32_t *initial, *adj_offsets, *adj, *group_offsets, *incidence;
    std::int32_t group_count, pair_count;
    const std::int32_t *left, *right;
    const double* weights;
    std::int32_t move_count;
    const std::int32_t* moves;
    std::vector<std::int32_t> move_weights;
    std::vector<double> move_weights_d;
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
    // Secondary asymmetric canopy coverage (e.g. 18 deg for two-elevation)
    double sec_canopy_weight = 0.0;
    double sec_canopy_eta = 0.0;
    std::int32_t sec_canopy_stride = 0, sec_canopy_pair_count = 0;
    const std::int32_t *sec_canopy_adj_offsets = nullptr, *sec_canopy_adj_neighbors = nullptr;
    const std::int32_t *sec_canopy_adj_row = nullptr, *sec_canopy_adj_is_left = nullptr;
    const double *sec_canopy_w_pos = nullptr, *sec_canopy_w_neg = nullptr, *sec_edge_inv_proj_area = nullptr;
    const double *sec_canopy_table = nullptr;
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
    std::vector<CompProjInt> sec_canopy_int;
    std::vector<CompProjExt> sec_canopy_ext;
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
    double sec_canopy_sum = 0.0;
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
    double d_sec_canopy_sum = 0.0;

    void reset() noexcept {
        d_pillar = 0;
        d_degree_span = 0;
        d_shared_energy = 0.0;
        d_layer_sum = 0;
        d_layer_sq_sum = 0;
        d_pen_count = 0;
        d_proj_sum = 0;
        d_canopy_sum = 0.0;
        d_sec_canopy_sum = 0.0;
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
    Search(const SearchParams& input, SearchOutputV4& output, SearchOutputV5* output_v5 = nullptr)
        : in(input), out(output), out_v5(output_v5), started(Clock::now()),
          rng(input.rng_seed), labels(in.cap), seen(in.n),
          blocked_stamp(in.cap, 0), layer_counts(in.cap, 0),
          shift_tmp_counts(in.cap, 0), comp_layer_cnt(in.cap, 0),
          comp_layer_stamp(in.cap, 0),
          total_move_weight(0), total_move_weight_d(0.0),
          proj_scale((in.proj_weight > 0.0 && in.proj_pair_count > 0)
                         ? (in.proj_mode == 0 ? 0.25 * in.proj_weight : in.proj_weight)
                         : 0.0),
          has_proj(in.proj_weight > 0.0 && in.proj_pair_count > 0),
          has_canopy(in.canopy_weight > 0.0 && in.canopy_pair_count > 0),
          has_sec_canopy(in.sec_canopy_weight > 0.0 && in.sec_canopy_pair_count > 0),
          has_guided(in.guided_prob > 0.0 && (in.guided_ops_mask & 7) != 0),
          guided_refresh_accepts(in.guided_refresh_accepts > 0 ? in.guided_refresh_accepts : 256),
          guided_refresh_iters(in.guided_refresh_iters > 0 ? in.guided_refresh_iters : 500),
          guided_top_m(in.guided_top_m > 0 ? in.guided_top_m : 64),
          drift_interval(in.verify_drift_interval > 0 ? in.verify_drift_interval : 1024),
          edge_stamp(in.n, 0), group_stamp(in.group_count, 0),
          pen_stamp(in.pen_vertex_count, 0), new_layer_of(in.n, 0) {
        if (in.is_v5) {
            for (std::size_t i = 0; i < in.move_weights_d.size(); ++i)
                total_move_weight_d += in.move_weights_d[i];
        } else {
            for (int i = 0; i < in.move_count; ++i)
                total_move_weight += in.move_weights[i];
        }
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
        if (has_sec_canopy && has_guided && (in.guided_ops_mask & 1)) {
            sec_canopy_pair_left.assign(in.sec_canopy_pair_count, -1);
            sec_canopy_pair_right.assign(in.sec_canopy_pair_count, -1);
            for (int u = 0; u < in.n; ++u) {
                for (int k = in.sec_canopy_adj_offsets[u]; k < in.sec_canopy_adj_offsets[u + 1]; ++k) {
                    if (in.sec_canopy_adj_is_left[k]) {
                        const int row = in.sec_canopy_adj_row[k];
                        sec_canopy_pair_left[row] = u;
                        sec_canopy_pair_right[row] = in.sec_canopy_adj_neighbors[k];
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

            if (has_sec_canopy) {
                for (int edge : rec.comp) {
                    for (int k = in.sec_canopy_adj_offsets[edge]; k < in.sec_canopy_adj_offsets[edge + 1]; ++k) {
                        const int nb = in.sec_canopy_adj_neighbors[k];
                        const int row = in.sec_canopy_adj_row[k];
                        const int is_left = in.sec_canopy_adj_is_left[k];
                        if (comp_set.count(nb)) {
                            if (edge < nb)
                                rec.sec_canopy_int.push_back({edge, nb, row, is_left});
                        } else {
                            rec.sec_canopy_ext.push_back({edge, nb, row, is_left});
                        }
                    }
                }
            }

            comp_records.push_back(std::move(rec));
        }
    }

    void eval_only(DecompositionTerms& terms) const {
        Layers init(in.initial, in.initial + in.n);
        const CostState st = compute_state(init);
        fill_decomposition(st, terms);
    }

    void run() {
        std::fill_n(out.attempted, 4, 0);
        std::fill_n(out.evaluated, 4, 0);
        std::fill_n(out.accepted, 4, 0);
        if (out.guided_attempted) std::fill_n(out.guided_attempted, 3, 0);
        if (out.guided_evaluated) std::fill_n(out.guided_evaluated, 3, 0);
        if (out.guided_accepted) std::fill_n(out.guided_accepted, 3, 0);
        if (out_v5) {
            if (out_v5->empty_rejects) std::fill_n(out_v5->empty_rejects, 4, 0);
            if (out_v5->improvements) std::fill_n(out_v5->improvements, 4, 0);
            if (out_v5->guided_empty_rejects) std::fill_n(out_v5->guided_empty_rejects, 3, 0);
            if (out_v5->guided_improvements) std::fill_n(out_v5->guided_improvements, 3, 0);
            out_v5->empty_layer_rejects = 0;
            out_v5->traj_count = 0;
            out_v5->curve_count = 0;
        }
        out.iterations = 0;
        out.updates = 0;
        out.start_temperature = 0.0;

        Layers best(in.initial, in.initial + in.n);
        CostState init_state = compute_state(best);
        double best_value = assemble_cost(init_state);
        if (out_v5) {
            fill_decomposition(init_state, out_v5->init_terms);
            out_v5->init_value = out_v5->init_terms.total;
            best_value = out_v5->init_terms.total;
        }
        record(best, best_value);

        if (in.eval_only) {
            if (out_v5) {
                out_v5->best_terms = out_v5->init_terms;
            }
            std::copy(best.begin(), best.end(), out.layers);
            out.value = best_value;
            out.timed_out = 0;
            return;
        }

        if ((in.flags & 2) && !in.strict_fixed_k) {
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
        std::fill(layer_counts.begin(), layer_counts.end(), 0);
        for (int z : current) ++layer_counts[z];

        CostState cur_state = compute_state(current);
        double current_value = assemble_cost(cur_state);
        if (has_guided && in.budget > 0) {
            refresh_hotspots(current);
        }
        const double start_temperature = in.budget > 0
            ? calibrate_temperature(current, layer_counts, cur_state, current_value)
            : 0.0;
        out.start_temperature = start_temperature;
        // Adaptive random walk refreshes hotspots on its walk state; restore onto current.
        if (has_guided && in.budget > 0 && in.adaptive_t0) {
            refresh_hotspots(current);
        }

        const bool sample_curve = out_v5 && in.curve_sample_every > 0 && in.curve_capacity > 0;
        if (sample_curve) {
            record_curve(0, current_value, best_value, start_temperature, 0, 0, 0, 0, 0, 0);
        }
        int w_att = 0, w_ev = 0, w_acc = 0, w_up_ev = 0, w_up_acc = 0, w_imp = 0;
        int last_curved_iter = 0;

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
            bool rejected_empty = false;
            int applied_kind = 0; // 0: single, 1: kempe/swap, 2: shift
            int std_move = -1;
            int guided_op = -1;

            if (has_guided && next_random() < in.guided_prob) {
                guided_op = pick_active_guided_op();
            }

            ++w_att;
            if (guided_op >= 0) {
                if (out.guided_attempted) ++out.guided_attempted[guided_op];
                ok = propose_guided_op(
                    guided_op, current, layer_counts, cur_state, sdelta,
                    applied_kind, single_edge, single_target,
                    subset_source, subset_target, cand_value, rejected_empty
                );
                if (rejected_empty && out_v5) {
                    ++out_v5->empty_layer_rejects;
                    if (out_v5->guided_empty_rejects) ++out_v5->guided_empty_rejects[guided_op];
                }
            } else {
                std_move = pick_weighted_move();
                ++out.attempted[std_move];
                if (std_move == 0) {
                    applied_kind = 0;
                    ok = propose_single_move(
                        current, layer_counts, cur_state, sdelta,
                        single_edge, single_target, cand_value, rejected_empty
                    );
                } else if (std_move == 1 || std_move == 2) {
                    applied_kind = 1;
                    ok = propose_swap_or_kempe(
                        current, layer_counts, std_move, cur_state, sdelta,
                        subset_source, subset_target, cand_value, rejected_empty
                    );
                } else {
                    applied_kind = 2;
                    ok = propose_shift(
                        current, cur_state, sdelta, subset_source, subset_target, cand_value
                    );
                }
                if (rejected_empty && out_v5) {
                    ++out_v5->empty_layer_rejects;
                    if (out_v5->empty_rejects && 0 <= std_move && std_move < 4)
                        ++out_v5->empty_rejects[std_move];
                }
            }

            const double progress = static_cast<double>(index) / std::max(1, in.budget - 1);
            const double temperature = start_temperature * std::pow(0.001, progress);

            if (ok) {
                ++w_ev;
                if (guided_op >= 0) {
                    if (out.guided_evaluated) ++out.guided_evaluated[guided_op];
                } else {
                    ++out.evaluated[std_move];
                }
                const double delta = cand_value - current_value;
                const bool is_uphill = delta > 0.0;
                if (is_uphill) ++w_up_ev;
                if (delta <= 0.0 || accept_uphill(delta, temperature)) {
                    ++w_acc;
                    if (is_uphill) ++w_up_acc;
                    if (guided_op >= 0) {
                        if (out.guided_accepted) ++out.guided_accepted[guided_op];
                    } else {
                        ++out.accepted[std_move];
                    }
                    if (applied_kind == 0) {
                        const int old_l = current[single_edge];
                        current[single_edge] = single_target;
                        --layer_counts[old_l];
                        ++layer_counts[single_target];
                    } else if (applied_kind == 1) {
                        for (int u : chain) {
                            const int old_u = current[u];
                            const int new_u = (old_u == subset_source) ? subset_target : subset_source;
                            current[u] = new_u;
                            --layer_counts[old_u];
                            ++layer_counts[new_u];
                        }
                    } else {
                        for (int u : chain)
                            current[u] = new_layer_of[u];
                        apply_shift_counts(layer_counts, subset_source, subset_target);
                    }
                    apply_delta(cur_state, sdelta);
                    ++accept_counter;
                    ++accepts_since_refresh;
                    if (accept_counter % drift_interval == 0 &&
                        (in.quadratic_factor || has_canopy || has_sec_canopy)) {
                        cur_state = compute_state(current);
                        if (in.strict_fixed_k && !verify_layer_counts(current, layer_counts)) {
                            throw std::runtime_error("Incremental layer_counts invariant violated.");
                        }
                    }
                    current_value = assemble_cost(cur_state);
                    if (in.strict_fixed_k) {
                        if (current_value < best_value - tolerance) {
                            best = current;
                            best_value = current_value;
                            ++w_imp;
                            if (out_v5) {
                                if (guided_op >= 0 && out_v5->guided_improvements)
                                    ++out_v5->guided_improvements[guided_op];
                                else if (guided_op < 0 && out_v5->improvements && 0 <= std_move && std_move < 4)
                                    ++out_v5->improvements[std_move];
                            }
                            record(best, best_value);
                        }
                    } else {
                        double comp_val = current_value;
                        if (has_layer_gap(current)) {
                            compacted = current;
                            compact(compacted);
                            comp_val = cost(compacted);
                            if (better(compacted, comp_val, best, best_value)) {
                                best = compacted;
                                best_value = comp_val;
                                ++w_imp;
                                if (out_v5) {
                                    if (guided_op >= 0 && out_v5->guided_improvements)
                                        ++out_v5->guided_improvements[guided_op];
                                    else if (guided_op < 0 && out_v5->improvements && 0 <= std_move && std_move < 4)
                                        ++out_v5->improvements[std_move];
                                }
                                record(best, best_value);
                            }
                        } else if (better(current, comp_val, best, best_value)) {
                            best = current;
                            best_value = cost(best);
                            ++w_imp;
                            if (out_v5) {
                                if (guided_op >= 0 && out_v5->guided_improvements)
                                    ++out_v5->guided_improvements[guided_op];
                                else if (guided_op < 0 && out_v5->improvements && 0 <= std_move && std_move < 4)
                                    ++out_v5->improvements[std_move];
                            }
                            record(best, best_value);
                        }
                    }
                }
            }

            if ((in.flags & 2) && in.free_update_interval > 0 && (index + 1) % in.free_update_interval == 0) {
                int step_upd = sweep_free_edges_once(current, layer_counts);
                if (!in.strict_fixed_k && (index + 1) % (10 * in.free_update_interval) == 0)
                    step_upd += shift_free_components(current, layer_counts);
                else if (in.strict_fixed_k && (index + 1) % (10 * in.free_update_interval) == 0)
                    step_upd += shift_free_components(current, layer_counts);
                if (step_upd > 0) {
                    out.updates += step_upd;
                    cur_state = compute_state(current);
                    current_value = assemble_cost(cur_state);
                    if (has_guided) accepts_since_refresh = guided_refresh_accepts;
                    if (in.strict_fixed_k) {
                        if (current_value < best_value - tolerance) {
                            best = current;
                            best_value = current_value;
                            ++w_imp;
                            record(best, best_value);
                        }
                    } else if (has_layer_gap(current)) {
                        compacted = current;
                        compact(compacted);
                        const double comp_val = cost(compacted);
                        if (better(compacted, comp_val, best, best_value)) {
                            best = compacted;
                            best_value = comp_val;
                            ++w_imp;
                            record(best, best_value);
                        }
                    } else if (better(current, current_value, best, best_value)) {
                        best = current;
                        best_value = current_value;
                        ++w_imp;
                        record(best, best_value);
                    }
                }
            }

            if (sample_curve && ((index + 1) % in.curve_sample_every == 0 || (index + 1) == in.budget)) {
                record_curve(index + 1, current_value, best_value, temperature,
                             w_att, w_ev, w_acc, w_up_ev, w_up_acc, w_imp);
                last_curved_iter = index + 1;
                w_att = w_ev = w_acc = w_up_ev = w_up_acc = w_imp = 0;
            }
        }

        if (sample_curve && out.iterations > 0 && last_curved_iter != out.iterations) {
            const double progress = static_cast<double>(out.iterations - 1) / std::max(1, in.budget - 1);
            const double temperature = start_temperature * std::pow(0.001, progress);
            record_curve(out.iterations, current_value, best_value, temperature,
                         w_att, w_ev, w_acc, w_up_ev, w_up_acc, w_imp);
        }

        if ((in.flags & 2) && !in.strict_fixed_k && out.iterations) {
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
        const CostState best_state = compute_state(best);
        if (out_v5) {
            fill_decomposition(best_state, out_v5->best_terms);
            out.value = out_v5->best_terms.total;
            if (in.strict_fixed_k) {
                std::fill(layer_counts.begin(), layer_counts.end(), 0);
                for (int z : best) ++layer_counts[z];
                for (int l = 0; l < in.cap; ++l) {
                    if (layer_counts[l] < 1) {
                        throw std::runtime_error("Final strict_fixed_k layout has an empty layer.");
                    }
                }
            }
        } else {
            out.value = assemble_cost(best_state);
        }
        out.timed_out = expired();
    }

private:
    const SearchParams& in;
    SearchOutputV4& out;
    SearchOutputV5* out_v5;
    Clock::time_point started;
    mutable Xoshiro256pp rng;
    Layers constrained, labels, seen, chain, blocked_stamp, legal_targets;
    Layers layer_counts, shift_tmp_counts, comp_layer_cnt, comp_layer_stamp;
    std::int32_t comp_stamp = 0;
    std::int32_t stamp = 0;
    std::int32_t total_move_weight;
    double total_move_weight_d;
    double proj_scale;
    bool has_proj;
    bool has_canopy;
    bool has_sec_canopy;
    bool has_guided;
    int guided_refresh_accepts;
    int guided_refresh_iters;
    int guided_top_m;
    int drift_interval;
    std::vector<std::vector<std::pair<int, double>>> all_pair_neighbors;
    std::vector<Layers> all_edge_groups, all_pen_inc, all_pen_nm;
    std::vector<CompRecord> comp_records;

    // Guided SA hotspot buffers (reused across refreshes).
    std::vector<int> canopy_pair_left, canopy_pair_right;
    std::vector<int> sec_canopy_pair_left, sec_canopy_pair_right;
    std::vector<CanopyHotspot> canopy_hotspots;
    std::vector<double> canopy_prefix;
    std::vector<HubHotspot> hub_hotspots;
    std::vector<double> hub_prefix;
    std::vector<PiercingEvent> active_piercings;
    std::vector<int> tmp_lo_edges, tmp_hi_edges, tmp_evade_top, tmp_evade_bot;
    std::unordered_map<std::uint64_t, double> dual_pair_accum;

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
        if (in.use_internal_rng) {
            return static_cast<int>(rng.randbelow(static_cast<std::uint32_t>(limit)));
        }
        const auto value = in.randbelow(static_cast<std::uint32_t>(limit));
        if (value >= static_cast<std::uint32_t>(limit))
            throw std::runtime_error("Integer random callback failed.");
        return static_cast<int>(value);
    }

    double next_random() const {
        if (in.use_internal_rng) return rng.next_double();
        const double value = in.random();
        if (!(0 <= value && value < 1))
            throw std::runtime_error("Unit random callback failed.");
        return value;
    }

    int draw_with(Xoshiro256pp* custom_rng, int limit) const {
        if (custom_rng) return static_cast<int>(custom_rng->randbelow(static_cast<std::uint32_t>(limit)));
        return draw(limit);
    }

    double next_random_with(Xoshiro256pp* custom_rng) const {
        if (custom_rng) return custom_rng->next_double();
        return next_random();
    }

    int pick_weighted_move(Xoshiro256pp* custom_rng = nullptr) const {
        if (in.is_v5) {
            const double r = next_random_with(custom_rng) * total_move_weight_d;
            double cumulative = 0.0;
            for (int i = 0; i < in.move_count; ++i) {
                cumulative += in.move_weights_d[i];
                if (r < cumulative) return in.moves[i];
            }
            return in.moves[in.move_count - 1];
        }
        int r = draw_with(custom_rng, total_move_weight);
        int cumulative = 0;
        for (int i = 0; i < in.move_count; ++i) {
            cumulative += in.move_weights[i];
            if (r < cumulative) return in.moves[i];
        }
        return in.moves[in.move_count - 1];
    }

    bool accept_uphill(double delta, double temperature) const {
        return next_random() < std::exp(-delta / std::max(temperature, 1e-18));
    }

    int count(const Layers& layers) const {
        if (in.strict_fixed_k) return in.cap;
        return *std::max_element(layers.begin(), layers.end()) + 1;
    }

    void record(const Layers& layers, double value) const {
        const int layer_cnt = count(layers);
        const double sec = elapsed();
        if (out_v5 && out_v5->traj_iter && in.record_capacity > 0 &&
            out_v5->traj_count < in.record_capacity) {
            const int idx = out_v5->traj_count++;
            out_v5->traj_iter[idx] = out.iterations;
            if (out_v5->traj_layers) out_v5->traj_layers[idx] = layer_cnt;
            if (out_v5->traj_value) out_v5->traj_value[idx] = value;
            if (out_v5->traj_elapsed) out_v5->traj_elapsed[idx] = sec;
        }
        if (in.record) {
            in.record(out.iterations, layer_cnt, value, sec);
        }
    }

    void record_curve(
        int iter, double cur_val, double best_val, double temp,
        int w_att, int w_ev, int w_acc, int w_up_ev, int w_up_acc, int w_imp
    ) const {
        if (!out_v5 || !out_v5->curve_iter || out_v5->curve_count >= in.curve_capacity) return;
        const int idx = out_v5->curve_count++;
        out_v5->curve_iter[idx] = iter;
        if (out_v5->curve_current_value) out_v5->curve_current_value[idx] = cur_val;
        if (out_v5->curve_best_value) out_v5->curve_best_value[idx] = best_val;
        if (out_v5->curve_temperature) out_v5->curve_temperature[idx] = temp;
        if (out_v5->curve_elapsed) out_v5->curve_elapsed[idx] = elapsed();
        if (out_v5->curve_w_attempted) out_v5->curve_w_attempted[idx] = w_att;
        if (out_v5->curve_w_evaluated) out_v5->curve_w_evaluated[idx] = w_ev;
        if (out_v5->curve_w_accepted) out_v5->curve_w_accepted[idx] = w_acc;
        if (out_v5->curve_w_uphill_eval) out_v5->curve_w_uphill_eval[idx] = w_up_ev;
        if (out_v5->curve_w_uphill_acc) out_v5->curve_w_uphill_acc[idx] = w_up_acc;
        if (out_v5->curve_w_improvements) out_v5->curve_w_improvements[idx] = w_imp;
    }

    void apply_shift_counts(Layers& counts, int source, int target) {
        if (source == target) return;
        const int src_cnt = counts[source];
        if (source < target) {
            for (int l = source; l < target; ++l) counts[l] = counts[l + 1];
        } else {
            for (int l = source; l > target; --l) counts[l] = counts[l - 1];
        }
        counts[target] = src_cnt;
    }

    bool verify_layer_counts(const Layers& layers, const Layers& counts) {
        std::fill(shift_tmp_counts.begin(), shift_tmp_counts.end(), 0);
        for (int z : layers) {
            if (z < 0 || z >= in.cap) return false;
            ++shift_tmp_counts[z];
        }
        for (int l = 0; l < in.cap; ++l) {
            if (shift_tmp_counts[l] != counts[l] || counts[l] < 1) return false;
        }
        return true;
    }

    bool chain_would_empty(const Layers& current, int source, int target, const Layers& counts) const noexcept {
        if (!in.strict_fixed_k) return false;
        int n_src = 0, n_tgt = 0;
        for (int u : chain) {
            const int z = current[u];
            if (z == source) ++n_src;
            else if (z == target) ++n_tgt;
        }
        return (counts[source] - n_src + n_tgt < 1) || (counts[target] - n_tgt + n_src < 1);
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

    std::pair<int, int> sample_layers(Xoshiro256pp* custom_rng = nullptr) const {
        const int source = draw_with(custom_rng, in.cap);
        if (in.cap <= 21) {
            const int pick = draw_with(custom_rng, in.cap - 1);
            return {source, pick == source ? in.cap - 1 : pick};
        }
        int target = draw_with(custom_rng, in.cap);
        while (target == source) target = draw_with(custom_rng, in.cap);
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

    inline int proj_lookup(int row, int zu, int znb, int is_left) const noexcept {
        const int* trow = in.proj_table + static_cast<std::size_t>(row) * in.proj_stride;
        if (in.proj_mode == 0) {
            const int d = std::abs(zu - znb);
            return (d < in.proj_stride) ? trow[d] : 0;
        }
        const int sign = is_left ? 1 : -1;
        const int idx = sign * (zu - znb) + in.proj_offset;
        return (0 <= idx && idx < in.proj_stride) ? trow[idx] : 0;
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

    inline double sec_canopy_pair_cost(int u, int zu, int nb, int znb, int row, int is_left) const noexcept {
        if (zu == znb) return 0.0;
        const bool u_above = (zu > znb);
        const int d = u_above ? (zu - znb) : (znb - zu);
        const double w = (u_above == (is_left != 0))
            ? in.sec_canopy_w_pos[row]
            : in.sec_canopy_w_neg[row];
        if (w == 0.0) return 0.0;
        const double area = in.sec_canopy_table[static_cast<std::size_t>(row) * in.sec_canopy_stride + d];
        if (area <= 0.0) return 0.0;
        const double lin = w * area;
        if (in.sec_canopy_eta > 0.0) {
            const int low_edge = u_above ? nb : u;
            const double rho = area * in.sec_edge_inv_proj_area[low_edge];
            return lin * (1.0 + in.sec_canopy_eta * rho);
        }
        return lin;
    }

    inline double squared_gaps_d(std::int64_t layer_sum, std::int64_t layer_sq_sum) const noexcept {
#if defined(__SIZEOF_INT128__)
        const __int128 n128 = static_cast<__int128>(in.n);
        const __int128 s128 = static_cast<__int128>(layer_sum);
        const __int128 q128 = static_cast<__int128>(layer_sq_sum);
        return static_cast<double>(n128 * q128 - s128 * s128);
#else
        const double n_d = static_cast<double>(in.n);
        const double sum_d = static_cast<double>(layer_sum);
        const double sq_d = static_cast<double>(layer_sq_sum);
        return n_d * sq_d - sum_d * sum_d;
#endif
    }

    void fill_decomposition(const CostState& s, DecompositionTerms& out_t) const noexcept {
        out_t.raw_b_int = static_cast<double>(s.pillar);
        out_t.t_pillar = in.pillar_scale * out_t.raw_b_int;
        out_t.t_degree_span = in.degree_factor * static_cast<double>(s.degree_span);
        double energy = 0.0;
        if (in.quadratic_factor) {
            energy = s.shared_energy;
            if (in.reg) energy += in.reg * squared_gaps_d(s.layer_sum, s.layer_sq_sum);
        }
        out_t.raw_quad_energy = energy;
        out_t.t_quad = in.quadratic_factor * energy;
        out_t.raw_pen = s.pen_count;
        out_t.t_pen = in.gamma * static_cast<double>(s.pen_count);
        out_t.raw_omega_prim = has_canopy ? s.canopy_sum : 0.0;
        out_t.t_canopy_prim = has_canopy ? (in.canopy_weight * s.canopy_sum) : 0.0;
        out_t.raw_omega_sec = has_sec_canopy ? s.sec_canopy_sum : 0.0;
        out_t.t_canopy_sec = has_sec_canopy ? (in.sec_canopy_weight * s.sec_canopy_sum) : 0.0;
        out_t.raw_xing = has_proj ? s.proj_sum : 0;
        out_t.t_xing = has_proj ? (proj_scale * static_cast<double>(s.proj_sum)) : 0.0;
        out_t.total = out_t.t_pillar + out_t.t_degree_span + out_t.t_quad
            + out_t.t_pen + out_t.t_canopy_prim + out_t.t_canopy_sec + out_t.t_xing;
    }

    double assemble_cost(const CostState& s) const {
        double energy = s.shared_energy;
        if (in.quadratic_factor && in.reg) {
            energy += in.reg * squared_gaps_d(s.layer_sum, s.layer_sq_sum);
        }
        return in.pillar_scale * static_cast<double>(s.pillar)
            + in.degree_factor * static_cast<double>(s.degree_span)
            + in.quadratic_factor * energy
            + in.gamma * static_cast<double>(s.pen_count)
            + (has_canopy ? in.canopy_weight * s.canopy_sum : 0.0)
            + (has_sec_canopy ? in.sec_canopy_weight * s.sec_canopy_sum : 0.0)
            + (has_proj ? proj_scale * static_cast<double>(s.proj_sum) : 0.0);
    }

    double assemble_cost_with_delta(const CostState& s, const StateDelta& d) const {
        double energy = s.shared_energy + d.d_shared_energy;
        if (in.quadratic_factor && in.reg) {
            energy += in.reg * squared_gaps_d(s.layer_sum + d.d_layer_sum, s.layer_sq_sum + d.d_layer_sq_sum);
        }
        return in.pillar_scale * static_cast<double>(s.pillar + d.d_pillar)
            + in.degree_factor * static_cast<double>(s.degree_span + d.d_degree_span)
            + in.quadratic_factor * energy
            + in.gamma * static_cast<double>(s.pen_count + d.d_pen_count)
            + (has_canopy ? in.canopy_weight * (s.canopy_sum + d.d_canopy_sum) : 0.0)
            + (has_sec_canopy ? in.sec_canopy_weight * (s.sec_canopy_sum + d.d_sec_canopy_sum) : 0.0)
            + (has_proj ? proj_scale * static_cast<double>(s.proj_sum + d.d_proj_sum) : 0.0);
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
        s.sec_canopy_sum += d.d_sec_canopy_sum;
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
            for (int u = 0; u < in.n; ++u) {
                const int zu = layers[u];
                for (int k = in.proj_adj_offsets[u]; k < in.proj_adj_offsets[u + 1]; ++k) {
                    const int nb = in.proj_adj_neighbors[k];
                    if (u < nb) {
                        const int is_left = (in.proj_mode == 1 && in.proj_adj_is_left) ? in.proj_adj_is_left[k] : 1;
                        s.proj_sum += proj_lookup(in.proj_adj_row[k], zu, layers[nb], is_left);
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
        if (has_sec_canopy) {
            for (int u = 0; u < in.n; ++u) {
                const int zu = layers[u];
                for (int k = in.sec_canopy_adj_offsets[u]; k < in.sec_canopy_adj_offsets[u + 1]; ++k) {
                    const int nb = in.sec_canopy_adj_neighbors[k];
                    if (u < nb) {
                        s.sec_canopy_sum += sec_canopy_pair_cost(
                            u, zu, nb, layers[nb],
                            in.sec_canopy_adj_row[k], in.sec_canopy_adj_is_left[k]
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
            for (int k = in.proj_adj_offsets[chosen_edge]; k < in.proj_adj_offsets[chosen_edge + 1]; ++k) {
                const int nb_z = current[in.proj_adj_neighbors[k]];
                const int row = in.proj_adj_row[k];
                const int is_left = (in.proj_mode == 1 && in.proj_adj_is_left) ? in.proj_adj_is_left[k] : 1;
                d.d_proj_sum += proj_lookup(row, chosen_target, nb_z, is_left)
                    - proj_lookup(row, old_z, nb_z, is_left);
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
        if (has_sec_canopy) {
            for (int k = in.sec_canopy_adj_offsets[chosen_edge]; k < in.sec_canopy_adj_offsets[chosen_edge + 1]; ++k) {
                const int nb = in.sec_canopy_adj_neighbors[k];
                const int nb_z = current[nb];
                const int row = in.sec_canopy_adj_row[k];
                const int is_left = in.sec_canopy_adj_is_left[k];
                d.d_sec_canopy_sum += sec_canopy_pair_cost(chosen_edge, chosen_target, nb, nb_z, row, is_left)
                    - sec_canopy_pair_cost(chosen_edge, old_z, nb, nb_z, row, is_left);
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
                for (int k = in.proj_adj_offsets[u]; k < in.proj_adj_offsets[u + 1]; ++k) {
                    const int nb = in.proj_adj_neighbors[k];
                    const int row = in.proj_adj_row[k];
                    const int is_left = (in.proj_mode == 1 && in.proj_adj_is_left) ? in.proj_adj_is_left[k] : 1;
                    if (edge_stamp[nb] == est) {
                        if (in.proj_mode == 0 || u > nb) continue;
                        const int old_nb = current[nb];
                        const int new_nb = (old_nb == source) ? target : source;
                        d.d_proj_sum += proj_lookup(row, new_u, new_nb, is_left)
                            - proj_lookup(row, old_u, old_nb, is_left);
                    } else {
                        const int nb_z = current[nb];
                        d.d_proj_sum += proj_lookup(row, new_u, nb_z, is_left)
                            - proj_lookup(row, old_u, nb_z, is_left);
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
            if (has_sec_canopy) {
                for (int k = in.sec_canopy_adj_offsets[u]; k < in.sec_canopy_adj_offsets[u + 1]; ++k) {
                    const int nb = in.sec_canopy_adj_neighbors[k];
                    const int row = in.sec_canopy_adj_row[k];
                    const int is_left = in.sec_canopy_adj_is_left[k];
                    if (edge_stamp[nb] == est) {
                        if (u > nb) continue;
                        const int old_nb = current[nb];
                        const int new_nb = (old_nb == source) ? target : source;
                        d.d_sec_canopy_sum += sec_canopy_pair_cost(u, new_u, nb, new_nb, row, is_left)
                            - sec_canopy_pair_cost(u, old_u, nb, old_nb, row, is_left);
                    } else {
                        const int nb_z = current[nb];
                        d.d_sec_canopy_sum += sec_canopy_pair_cost(u, new_u, nb, nb_z, row, is_left)
                            - sec_canopy_pair_cost(u, old_u, nb, nb_z, row, is_left);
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
        const Layers& current, const Layers& counts, const CostState& cur_state,
        StateDelta& d, int& out_edge, int& out_target, double& out_value,
        bool& rejected_empty, Xoshiro256pp* custom_rng = nullptr
    ) {
        rejected_empty = false;
        if (in.cap < 2 || constrained.empty()) return false;
        const int max_tries = std::min(move_retry_limit, static_cast<int>(constrained.size()));
        bool found = false;
        int chosen_edge = -1, chosen_target = 0;
        for (int tries = 0; tries < max_tries; ++tries) {
            const int edge = constrained[draw_with(custom_rng, static_cast<int>(constrained.size()))];
            stamp_blocked_neighbors(current, edge);
            legal_targets.clear();
            for (int level = 0; level < in.cap; ++level) {
                if (blocked_stamp[level] != stamp)
                    legal_targets.push_back(level);
            }
            if (!legal_targets.empty()) {
                chosen_edge = edge;
                chosen_target = legal_targets[draw_with(custom_rng, static_cast<int>(legal_targets.size()))];
                found = true;
                break;
            }
        }
        if (!found) return false;
        if (chosen_target == current[chosen_edge]) return false;
        if (in.strict_fixed_k && counts[current[chosen_edge]] <= 1) {
            rejected_empty = true;
            return false;
        }

        evaluate_single_move(current, cur_state, chosen_edge, chosen_target, d, out_value);
        out_edge = chosen_edge;
        out_target = chosen_target;
        return true;
    }

    bool propose_swap_or_kempe(
        const Layers& current, const Layers& counts, int move, const CostState& cur_state,
        StateDelta& d, int& out_source, int& out_target, double& out_value,
        bool& rejected_empty, Xoshiro256pp* custom_rng = nullptr
    ) {
        rejected_empty = false;
        if (in.cap < 2) return false;
        int source = 0, target = 0;
        const int est = next_edge_stamp();
        chain.clear();

        if (move == 2) {
            auto [s, t] = sample_layers(custom_rng);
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
            const int edge = constrained[draw_with(custom_rng, static_cast<int>(constrained.size()))];
            source = current[edge];
            target = draw_with(custom_rng, in.cap - 1);
            if (target >= source) ++target;
            build_kempe_chain(current, edge, source, target, est);
        }

        if (chain_would_empty(current, source, target, counts)) {
            rejected_empty = true;
            return false;
        }

        evaluate_kempe_or_swap(current, cur_state, source, target, est, d, out_value);
        out_source = source;
        out_target = target;
        return true;
    }

    bool propose_shift(
        const Layers& current, const CostState& cur_state,
        StateDelta& d, int& out_source, int& out_target, double& out_value,
        Xoshiro256pp* custom_rng = nullptr
    ) {
        if (in.cap < 2) return false;
        auto [source, target] = sample_layers(custom_rng);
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
                for (int k = in.proj_adj_offsets[u]; k < in.proj_adj_offsets[u + 1]; ++k) {
                    const int nb = in.proj_adj_neighbors[k];
                    const int row = in.proj_adj_row[k];
                    const int is_left = (in.proj_mode == 1 && in.proj_adj_is_left) ? in.proj_adj_is_left[k] : 1;
                    if (edge_stamp[nb] == est) {
                        if (u > nb) continue;
                        const int old_nb = current[nb];
                        if (old_u != source && old_nb != source) continue;
                        const int new_nb = new_layer_of[nb];
                        d.d_proj_sum += proj_lookup(row, new_u, new_nb, is_left)
                            - proj_lookup(row, old_u, old_nb, is_left);
                    } else {
                        const int nb_z = current[nb];
                        d.d_proj_sum += proj_lookup(row, new_u, nb_z, is_left)
                            - proj_lookup(row, old_u, nb_z, is_left);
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
            if (has_sec_canopy) {
                for (int k = in.sec_canopy_adj_offsets[u]; k < in.sec_canopy_adj_offsets[u + 1]; ++k) {
                    const int nb = in.sec_canopy_adj_neighbors[k];
                    const int row = in.sec_canopy_adj_row[k];
                    const int is_left = in.sec_canopy_adj_is_left[k];
                    if (edge_stamp[nb] == est) {
                        if (u > nb) continue;
                        const int old_nb = current[nb];
                        if (old_u != source && old_nb != source) continue;
                        const int new_nb = new_layer_of[nb];
                        d.d_sec_canopy_sum += sec_canopy_pair_cost(u, new_u, nb, new_nb, row, is_left)
                            - sec_canopy_pair_cost(u, old_u, nb, old_nb, row, is_left);
                    } else {
                        const int nb_z = current[nb];
                        d.d_sec_canopy_sum += sec_canopy_pair_cost(u, new_u, nb, nb_z, row, is_left)
                            - sec_canopy_pair_cost(u, old_u, nb, nb_z, row, is_left);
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
        if ((has_canopy || has_sec_canopy) && (in.guided_ops_mask & 1)) {
            auto cmp = [](const CanopyHotspot& a, const CanopyHotspot& b) {
                return a.weight > b.weight; // min-heap by weight
            };
            const std::size_t top_m = static_cast<std::size_t>(guided_top_m);
            if (has_canopy && has_sec_canopy) {
                dual_pair_accum.clear();
                for (int r = 0; r < in.canopy_pair_count; ++r) {
                    const int u = canopy_pair_left[r];
                    const int v = canopy_pair_right[r];
                    if (u < 0 || v < 0) continue;
                    const int zu = current[u], zv = current[v];
                    if (zu == zv) continue;
                    const double c = in.canopy_weight * canopy_pair_cost(u, zu, v, zv, r, 1);
                    if (c <= 1e-12) continue;
                    const int top_e = (zu > zv) ? u : v;
                    const int bot_e = (zu > zv) ? v : u;
                    const std::uint64_t key = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(top_e)) << 32)
                        | static_cast<std::uint32_t>(bot_e);
                    dual_pair_accum[key] += c;
                }
                for (int r = 0; r < in.sec_canopy_pair_count; ++r) {
                    const int u = sec_canopy_pair_left[r];
                    const int v = sec_canopy_pair_right[r];
                    if (u < 0 || v < 0) continue;
                    const int zu = current[u], zv = current[v];
                    if (zu == zv) continue;
                    const double c = in.sec_canopy_weight * sec_canopy_pair_cost(u, zu, v, zv, r, 1);
                    if (c <= 1e-12) continue;
                    const int top_e = (zu > zv) ? u : v;
                    const int bot_e = (zu > zv) ? v : u;
                    const std::uint64_t key = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(top_e)) << 32)
                        | static_cast<std::uint32_t>(bot_e);
                    dual_pair_accum[key] += c;
                }
                for (const auto& kv : dual_pair_accum) {
                    const int top_e = static_cast<int>(kv.first >> 32);
                    const int bot_e = static_cast<int>(kv.first & 0xffffffffULL);
                    const double c = kv.second;
                    if (canopy_hotspots.size() < top_m) {
                        canopy_hotspots.push_back({top_e, bot_e, c});
                        std::push_heap(canopy_hotspots.begin(), canopy_hotspots.end(), cmp);
                    } else if (c > canopy_hotspots.front().weight) {
                        std::pop_heap(canopy_hotspots.begin(), canopy_hotspots.end(), cmp);
                        canopy_hotspots.back() = {top_e, bot_e, c};
                        std::push_heap(canopy_hotspots.begin(), canopy_hotspots.end(), cmp);
                    }
                }
            } else if (has_canopy) {
                for (int r = 0; r < in.canopy_pair_count; ++r) {
                    const int u = canopy_pair_left[r];
                    const int v = canopy_pair_right[r];
                    if (u < 0 || v < 0) continue;
                    const int zu = current[u], zv = current[v];
                    if (zu == zv) continue;
                    const double c = in.canopy_weight * canopy_pair_cost(u, zu, v, zv, r, 1);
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
            } else {
                for (int r = 0; r < in.sec_canopy_pair_count; ++r) {
                    const int u = sec_canopy_pair_left[r];
                    const int v = sec_canopy_pair_right[r];
                    if (u < 0 || v < 0) continue;
                    const int zu = current[u], zv = current[v];
                    if (zu == zv) continue;
                    const double c = in.sec_canopy_weight * sec_canopy_pair_cost(u, zu, v, zv, r, 1);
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

    int sample_weighted_index(const std::vector<double>& prefix, Xoshiro256pp* custom_rng = nullptr) const {
        const double total = prefix.back();
        const double r = next_random_with(custom_rng) * total;
        auto it = std::upper_bound(prefix.begin(), prefix.end(), r);
        int idx = static_cast<int>(it - prefix.begin());
        if (idx >= static_cast<int>(prefix.size()))
            idx = static_cast<int>(prefix.size()) - 1;
        return idx;
    }

    int pick_active_guided_op(Xoshiro256pp* custom_rng = nullptr) const {
        int active_ops[3];
        int count = 0;
        if ((in.guided_ops_mask & 1) && !canopy_hotspots.empty()) active_ops[count++] = 0;
        if ((in.guided_ops_mask & 2) && !hub_hotspots.empty()) active_ops[count++] = 1;
        if ((in.guided_ops_mask & 4) && !active_piercings.empty()) active_ops[count++] = 2;
        if (count == 0) return -1;
        return active_ops[count == 1 ? 0 : draw_with(custom_rng, count)];
    }

    bool propose_canopy_flip(
        const Layers& current, const Layers& counts, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value,
        bool& rejected_empty, Xoshiro256pp* custom_rng = nullptr
    ) {
        rejected_empty = false;
        if (in.cap < 2 || canopy_hotspots.empty()) return false;
        for (int tries = 0; tries < move_retry_limit; ++tries) {
            const auto& h = canopy_hotspots[sample_weighted_index(canopy_prefix, custom_rng)];
            int top_e = h.top_edge, bot_e = h.bot_edge;
            int z_top = current[top_e], z_bot = current[bot_e];
            if (z_top == z_bot) continue;
            if (z_top < z_bot) {
                std::swap(top_e, bot_e);
                std::swap(z_top, z_bot);
            }

            // 50% Kempe chain inversion between z_top and z_bot, 50% evasion single-edge move.
            const bool try_evade = (next_random_with(custom_rng) < 0.5);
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
                    const bool move_top = (has_top && has_bot) ? (next_random_with(custom_rng) < 0.5) : has_top;
                    const int chosen_edge = move_top ? top_e : bot_e;
                    const auto& cands = move_top ? tmp_evade_top : tmp_evade_bot;
                    const int chosen_target = cands[draw_with(custom_rng, static_cast<int>(cands.size()))];
                    if (chosen_target != current[chosen_edge]) {
                        if (in.strict_fixed_k && counts[current[chosen_edge]] <= 1) {
                            rejected_empty = true;
                            return false;
                        }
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
            if (chain_would_empty(current, z_top, z_bot, counts)) {
                rejected_empty = true;
                return false;
            }
            evaluate_kempe_or_swap(current, cur_state, z_top, z_bot, est, d, out_value);
            applied_kind = 1;
            out_source = z_top;
            out_subset_target = z_bot;
            return true;
        }
        return false;
    }

    bool propose_hub_squeeze(
        const Layers& current, const Layers& counts, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value,
        bool& rejected_empty, Xoshiro256pp* custom_rng = nullptr
    ) {
        rejected_empty = false;
        if (in.cap < 2 || hub_hotspots.empty()) return false;
        for (int tries = 0; tries < move_retry_limit; ++tries) {
            const int g = hub_hotspots[sample_weighted_index(hub_prefix, custom_rng)].group;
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
                pick_hi = (next_random_with(custom_rng) < 0.75);
            } else if (tmp_lo_edges.size() == 1 && tmp_hi_edges.size() > 1) {
                pick_hi = (next_random_with(custom_rng) < 0.25);
            } else {
                pick_hi = (next_random_with(custom_rng) < 0.5);
            }
            const auto& side_edges = pick_hi ? tmp_hi_edges : tmp_lo_edges;
            const int edge = side_edges[draw_with(custom_rng, static_cast<int>(side_edges.size()))];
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
            if (!legal_targets.empty() && next_random_with(custom_rng) < 0.70) {
                const int target = legal_targets[draw_with(custom_rng, static_cast<int>(legal_targets.size()))];
                if (target != old_z) {
                    if (in.strict_fixed_k && counts[old_z] <= 1) {
                        rejected_empty = true;
                        return false;
                    }
                    evaluate_single_move(current, cur_state, edge, target, d, out_value);
                    applied_kind = 0;
                    out_edge = edge;
                    out_single_target = target;
                    return true;
                }
            }

            const int target = range_lo + draw_with(custom_rng, range_hi - range_lo + 1);
            if (target == old_z) continue;
            const int est = next_edge_stamp();
            build_kempe_chain(current, edge, old_z, target, est);
            if (chain_would_empty(current, old_z, target, counts)) {
                rejected_empty = true;
                return false;
            }
            evaluate_kempe_or_swap(current, cur_state, old_z, target, est, d, out_value);
            applied_kind = 1;
            out_source = old_z;
            out_subset_target = target;
            return true;
        }
        return false;
    }

    bool propose_piercing_escape(
        const Layers& current, const Layers& counts, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value,
        bool& rejected_empty, Xoshiro256pp* custom_rng = nullptr
    ) {
        rejected_empty = false;
        if (in.cap < 2 || active_piercings.empty()) return false;
        for (int tries = 0; tries < move_retry_limit; ++tries) {
            const auto& ev = active_piercings[draw_with(custom_rng, static_cast<int>(active_piercings.size()))];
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
            const bool try_evacuate = (next_random_with(custom_rng) < 0.70);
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
                    int target = legal_targets[draw_with(custom_rng, static_cast<int>(legal_targets.size()))];
                    if ((best_below >= 0 || best_above >= 0) && next_random_with(custom_rng) < 0.70) {
                        if (best_below >= 0 && best_above >= 0) {
                            target = (next_random_with(custom_rng) < 0.5) ? best_below : best_above;
                        } else {
                            target = (best_below >= 0) ? best_below : best_above;
                        }
                    }
                    if (in.strict_fixed_k && counts[z_f] <= 1) {
                        rejected_empty = true;
                        return false;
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
                        ? ((next_random_with(custom_rng) < 0.5) ? near_below : near_above)
                        : ((near_below >= 0) ? near_below : near_above);
                    const int est = next_edge_stamp();
                    build_kempe_chain(current, f, z_f, target, est);
                    if (chain_would_empty(current, z_f, target, counts)) {
                        rejected_empty = true;
                        return false;
                    }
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
            const bool pick_hi = (next_random_with(custom_rng) < 0.5);
            const auto& side_edges = pick_hi ? tmp_hi_edges : tmp_lo_edges;
            const int edge = side_edges[draw_with(custom_rng, static_cast<int>(side_edges.size()))];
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
                const int target = legal_targets[draw_with(custom_rng, static_cast<int>(legal_targets.size()))];
                if (target != old_z) {
                    if (in.strict_fixed_k && counts[old_z] <= 1) {
                        rejected_empty = true;
                        return false;
                    }
                    evaluate_single_move(current, cur_state, edge, target, d, out_value);
                    applied_kind = 0;
                    out_edge = edge;
                    out_single_target = target;
                    return true;
                }
            }
            const int target = range_lo + draw_with(custom_rng, range_hi - range_lo + 1);
            if (target == old_z) continue;
            const int est = next_edge_stamp();
            build_kempe_chain(current, edge, old_z, target, est);
            if (chain_would_empty(current, old_z, target, counts)) {
                rejected_empty = true;
                return false;
            }
            evaluate_kempe_or_swap(current, cur_state, old_z, target, est, d, out_value);
            applied_kind = 1;
            out_source = old_z;
            out_subset_target = target;
            return true;
        }
        return false;
    }

    bool propose_guided_op(
        int op, const Layers& current, const Layers& counts, const CostState& cur_state,
        StateDelta& d, int& applied_kind,
        int& out_edge, int& out_single_target,
        int& out_source, int& out_subset_target, double& out_value,
        bool& rejected_empty, Xoshiro256pp* custom_rng = nullptr
    ) {
        if (op == 0) {
            return propose_canopy_flip(
                current, counts, cur_state, d, applied_kind,
                out_edge, out_single_target, out_source, out_subset_target, out_value,
                rejected_empty, custom_rng
            );
        }
        if (op == 1) {
            return propose_hub_squeeze(
                current, counts, cur_state, d, applied_kind,
                out_edge, out_single_target, out_source, out_subset_target, out_value,
                rejected_empty, custom_rng
            );
        }
        return propose_piercing_escape(
            current, counts, cur_state, d, applied_kind,
            out_edge, out_single_target, out_source, out_subset_target, out_value,
            rejected_empty, custom_rng
        );
    }

    double solve_temp_for_mean_exp(const std::vector<double>& pos_deltas, double target_acc) const {
        if (pos_deltas.empty()) return 1e-3;
        const double max_delta = *std::max_element(pos_deltas.begin(), pos_deltas.end());
        double lo = 1e-9;
        double hi = max_delta / std::max(1e-9, -std::log(target_acc)) * 2.0 + 1.0;
        const double denom = static_cast<double>(pos_deltas.size());
        const int iters = in.is_v5 ? 56 : 48;
        for (int iter = 0; iter < iters; ++iter) {
            const double mid = 0.5 * (lo + hi);
            double acc = 0.0;
            for (double d : pos_deltas) acc += std::exp(-d / mid);
            acc /= denom;
            if (acc < target_acc) lo = mid;
            else hi = mid;
        }
        return std::max(1e-3, 0.5 * (lo + hi));
    }

    double calibrate_temperature(
        const Layers& current, const Layers& counts, const CostState& cur_state, double current_value
    ) {
        const double reheat = in.is_warm_start ? in.warm_start_reheat_ratio : 1.0;
        if (in.initial_temperature > 0.0)
            return std::max(1e-3, in.initial_temperature * reheat);
        const double target_acc = std::clamp(in.target_acceptance * reheat, 1e-6, 1.0 - 1e-6);

        if (in.adaptive_t0) {
            const int walk_samples = in.temperature_walk_samples > 0
                ? in.temperature_walk_samples
                : std::max(128, in.temperature_samples);
            Xoshiro256pp rw_rng(in.rng_seed + 10000ULL);
            Xoshiro256pp* p_rng = in.use_internal_rng ? &rw_rng : nullptr;
            Layers w_cur = current;
            Layers w_cnt = counts;
            CostState w_state = cur_state;
            double w_val = current_value;
            if (has_guided) refresh_hotspots(w_cur);
            std::vector<double> pos_deltas;
            pos_deltas.reserve(walk_samples);
            const int max_attempts = std::max(128, 6 * walk_samples);
            StateDelta sdelta;
            int e = 0, t = 0, s = 0, tgt = 0, ak = 0;
            for (int step = 0; step < max_attempts && !expired(); ++step) {
                if (has_guided && step > 0 && step % 32 == 0) refresh_hotspots(w_cur);
                double cand_val = w_val;
                bool ok = false;
                bool rej = false;
                int guided_op = -1;
                if (has_guided && next_random_with(p_rng) < in.guided_prob) {
                    guided_op = pick_active_guided_op(p_rng);
                }
                if (guided_op >= 0) {
                    ok = propose_guided_op(
                        guided_op, w_cur, w_cnt, w_state, sdelta, ak, e, t, s, tgt, cand_val, rej, p_rng
                    );
                } else {
                    const int move = pick_weighted_move(p_rng);
                    if (move == 0) {
                        ak = 0;
                        ok = propose_single_move(w_cur, w_cnt, w_state, sdelta, e, t, cand_val, rej, p_rng);
                    } else if (move == 1 || move == 2) {
                        ak = 1;
                        ok = propose_swap_or_kempe(w_cur, w_cnt, move, w_state, sdelta, s, tgt, cand_val, rej, p_rng);
                    } else {
                        ak = 2;
                        ok = propose_shift(w_cur, w_state, sdelta, s, tgt, cand_val, p_rng);
                    }
                }
                if (!ok) continue;
                const double delta = cand_val - w_val;
                bool take = false;
                if (delta > tolerance) {
                    pos_deltas.push_back(delta);
                    if (static_cast<int>(pos_deltas.size()) >= 16) {
                        const double t_est = solve_temp_for_mean_exp(pos_deltas, target_acc);
                        if (next_random_with(p_rng) < std::exp(-delta / std::max(t_est, 1e-12))) {
                            take = true;
                        }
                    }
                } else {
                    take = true;
                }
                if (take) {
                    if (ak == 0) {
                        const int old_l = w_cur[e];
                        w_cur[e] = t;
                        --w_cnt[old_l];
                        ++w_cnt[t];
                    } else if (ak == 1) {
                        for (int u : chain) {
                            const int old_u = w_cur[u];
                            const int new_u = (old_u == s) ? tgt : s;
                            w_cur[u] = new_u;
                            --w_cnt[old_u];
                            ++w_cnt[new_u];
                        }
                    } else {
                        for (int u : chain) w_cur[u] = new_layer_of[u];
                        apply_shift_counts(w_cnt, s, tgt);
                    }
                    apply_delta(w_state, sdelta);
                    w_val = assemble_cost(w_state);
                }
                if (static_cast<int>(pos_deltas.size()) >= walk_samples) break;
            }
            return solve_temp_for_mean_exp(pos_deltas, target_acc);
        }

        const int max_attempts = std::max(64, 4 * in.temperature_samples);
        std::vector<double> pos_deltas;
        pos_deltas.reserve(in.temperature_samples);
        StateDelta sdelta;
        int e = 0, t = 0, s = 0, tgt = 0, ak = 0;
        for (int attempt = 0; attempt < max_attempts && !expired(); ++attempt) {
            double cand_val = current_value;
            bool ok = false;
            bool rej = false;
            int guided_op = -1;
            if (has_guided && next_random() < in.guided_prob) {
                guided_op = pick_active_guided_op();
            }
            if (guided_op >= 0) {
                ok = propose_guided_op(
                    guided_op, current, counts, cur_state, sdelta, ak, e, t, s, tgt, cand_val, rej
                );
            } else {
                const int move = pick_weighted_move();
                if (move == 0) {
                    ok = propose_single_move(current, counts, cur_state, sdelta, e, t, cand_val, rej);
                } else if (move == 1 || move == 2) {
                    ok = propose_swap_or_kempe(current, counts, move, cur_state, sdelta, s, tgt, cand_val, rej);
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
        return solve_temp_for_mean_exp(pos_deltas, target_acc);
    }

    int sweep_free_edges_once(Layers& layers, Layers& counts) {
        int updates = 0;
        std::vector<double> deltas(in.cap);
        std::vector<int> prefix(in.cap + 1);
        double total = 0;
        for (int layer : layers) total += layer;
        for (int component = 0; component < in.component_count; ++component) {
            for (int k = in.component_offsets[component]; k < in.component_offsets[component + 1]; ++k) {
                if (expired()) return updates;
                const int edge = in.free_edges[k], old = layers[edge];
                if (in.strict_fixed_k && counts[old] <= 1) continue;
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
                            deltas[target] += in.pillar_scale * (span - old_span);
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
                    for (int pk = in.proj_adj_offsets[edge]; pk < in.proj_adj_offsets[edge + 1]; ++pk) {
                        const int nb_z = layers[in.proj_adj_neighbors[pk]];
                        const int row = in.proj_adj_row[pk];
                        const int is_left = (in.proj_mode == 1 && in.proj_adj_is_left) ? in.proj_adj_is_left[pk] : 1;
                        const int old_cnt = proj_lookup(row, old, nb_z, is_left);
                        for (int target = 0; target < in.cap; ++target) {
                            const int new_cnt = proj_lookup(row, target, nb_z, is_left);
                            if (new_cnt != old_cnt)
                                deltas[target] += proj_scale * (new_cnt - old_cnt);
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
                if (has_sec_canopy) {
                    for (int ck = in.sec_canopy_adj_offsets[edge]; ck < in.sec_canopy_adj_offsets[edge + 1]; ++ck) {
                        const int nb = in.sec_canopy_adj_neighbors[ck];
                        const int nb_z = layers[nb];
                        const int row = in.sec_canopy_adj_row[ck];
                        const int is_left = in.sec_canopy_adj_is_left[ck];
                        const double old_c = sec_canopy_pair_cost(edge, old, nb, nb_z, row, is_left);
                        for (int target = 0; target < in.cap; ++target) {
                            const double new_c = sec_canopy_pair_cost(edge, target, nb, nb_z, row, is_left);
                            if (new_c != old_c)
                                deltas[target] += in.sec_canopy_weight * (new_c - old_c);
                        }
                    }
                }
                const auto best = std::min_element(deltas.begin(), deltas.end());
                if (*best < -tolerance) {
                    const int target = static_cast<int>(best - deltas.begin());
                    if (target != old) {
                        layers[edge] = target;
                        --counts[old];
                        ++counts[target];
                        total += target - old;
                        ++updates;
                    }
                }
            }
        }
        return updates;
    }

    int shift_free_components(Layers& layers, Layers& counts) {
        int updates = 0;
        double total_sum = 0;
        for (int layer : layers) total_sum += layer;
        std::vector<double> deltas(in.cap);
        for (const auto& rec : comp_records) {
            if (expired()) return updates;
            int required_target = -1;
            if (in.strict_fixed_k) {
                if (++comp_stamp == 0) {
                    std::fill(comp_layer_stamp.begin(), comp_layer_stamp.end(), 0);
                    comp_stamp = 1;
                }
                int sat_count = 0;
                for (int e : rec.comp) {
                    const int l = layers[e];
                    if (comp_layer_stamp[l] != comp_stamp) {
                        comp_layer_stamp[l] = comp_stamp;
                        comp_layer_cnt[l] = 0;
                    }
                    if (++comp_layer_cnt[l] == counts[l]) {
                        required_target = l;
                        if (++sat_count >= 2) break;
                    }
                }
                if (sat_count >= 2) continue;
            }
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
                            deltas[t] += in.pillar_scale * (new_span - old_span);
                            if (in.degree_factor)
                                deltas[t] += in.degree_factor * sg.degree * (new_span * new_span - old_span * old_span);
                        }
                    } else {
                        const double old_span = comp_high - comp_low;
                        const double penalty = -in.pillar_scale * old_span
                            - in.degree_factor * sg.degree * old_span * old_span;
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
                for (const auto& ip : rec.proj_int) {
                    const int old_cnt = proj_lookup(ip.row, layers[ip.left], layers[ip.right], ip.is_left);
                    const int new_cnt = proj_lookup(ip.row, 0, 0, ip.is_left);
                    if (new_cnt != old_cnt) {
                        const double diff = proj_scale * (new_cnt - old_cnt);
                        for (int t = 0; t < in.cap; ++t) deltas[t] += diff;
                    }
                }
                for (const auto& ep : rec.proj_ext) {
                    const int ext_z = layers[ep.ext_edge];
                    const int old_cnt = proj_lookup(ep.row, layers[ep.comp_edge], ext_z, ep.is_left);
                    for (int t = 0; t < in.cap; ++t) {
                        const int new_cnt = proj_lookup(ep.row, t, ext_z, ep.is_left);
                        if (new_cnt != old_cnt)
                            deltas[t] += proj_scale * (new_cnt - old_cnt);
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
            if (has_sec_canopy) {
                for (const auto& ip : rec.sec_canopy_int) {
                    const double old_c = sec_canopy_pair_cost(
                        ip.left, layers[ip.left], ip.right, layers[ip.right], ip.row, ip.is_left
                    );
                    if (old_c != 0.0) {
                        const double diff = -in.sec_canopy_weight * old_c;
                        for (int t = 0; t < in.cap; ++t) deltas[t] += diff;
                    }
                }
                for (const auto& ep : rec.sec_canopy_ext) {
                    const int ext_z = layers[ep.ext_edge];
                    const double old_c = sec_canopy_pair_cost(
                        ep.comp_edge, layers[ep.comp_edge], ep.ext_edge, ext_z, ep.row, ep.is_left
                    );
                    for (int t = 0; t < in.cap; ++t) {
                        const double new_c = sec_canopy_pair_cost(
                            ep.comp_edge, t, ep.ext_edge, ext_z, ep.row, ep.is_left
                        );
                        if (new_c != old_c)
                            deltas[t] += in.sec_canopy_weight * (new_c - old_c);
                    }
                }
            }
            int target = -1;
            double best_delta = 0.0;
            if (required_target >= 0) {
                target = required_target;
                best_delta = deltas[target];
            } else {
                const auto best = std::min_element(deltas.begin(), deltas.end());
                target = static_cast<int>(best - deltas.begin());
                best_delta = *best;
            }
            if (best_delta < -tolerance) {
                double old_sum = 0;
                int changed = 0;
                for (int e : rec.comp) {
                    const int old_l = layers[e];
                    old_sum += old_l;
                    if (old_l != target) {
                        ++changed;
                        --counts[old_l];
                        ++counts[target];
                        layers[e] = target;
                    }
                }
                total_sum += static_cast<double>(rec.comp.size()) * target - old_sum;
                updates += changed;
            }
        }
        return updates;
    }

    void place_free_edges(Layers& layers, bool compact_result) {
        std::fill(layer_counts.begin(), layer_counts.end(), 0);
        for (int z : layers) ++layer_counts[z];
        while (!expired()) {
            const int sweep_upd = sweep_free_edges_once(layers, layer_counts);
            const int comp_upd = shift_free_components(layers, layer_counts);
            out.updates += sweep_upd + comp_upd;
            const bool moved = (sweep_upd + comp_upd) > 0;
            if (compact_result) {
                const bool compressed = compact(layers);
                if (compressed) {
                    std::fill(layer_counts.begin(), layer_counts.end(), 0);
                    for (int z : layers) ++layer_counts[z];
                }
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

extern "C" COMPACT_EXPORT int compact_search_v5_abi_version() noexcept {
    return 5;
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

namespace {
int validate_and_fill_v5_params(const SearchInputV5* input, SearchParams& params, bool eval_only_call) {
    if (!input || input->n < 1 || input->cap < 1 || !input->initial ||
        !input->adj_offsets || !input->group_offsets || input->group_count < 0 ||
        input->pair_count < 0 || input->component_count < 0 || input->pen_vertex_count < 0) {
        return 1;
    }
    if (!std::isfinite(input->pillar_scale) || input->pillar_scale < 0.0 ||
        ((input->flags & 1) && input->pillar_scale <= 0.0)) {
        return 1;
    }
    if (!std::isfinite(input->quadratic_factor) || !std::isfinite(input->reg) ||
        !std::isfinite(input->degree_factor) || !std::isfinite(input->gamma) ||
        !std::isfinite(input->proj_weight) || input->proj_weight < 0.0 ||
        !std::isfinite(input->canopy_weight) || input->canopy_weight < 0.0 ||
        !std::isfinite(input->canopy_eta) || input->canopy_eta < 0.0 ||
        !std::isfinite(input->sec_canopy_weight) || input->sec_canopy_weight < 0.0 ||
        !std::isfinite(input->sec_canopy_eta) || input->sec_canopy_eta < 0.0 ||
        !std::isfinite(input->guided_prob) || input->guided_prob < 0.0 || input->guided_prob > 1.0) {
        return 1;
    }
    if (input->group_count > 0 && !input->incidence) return 1;
    if (input->pair_count > 0 && (!input->left || !input->right || !input->weights)) return 1;
    if (input->component_count > 0 && (!input->component_offsets || !input->free_edges)) return 1;
    if (input->gamma > 0.0 && input->pen_vertex_count > 0 &&
        (!input->pen_inc_offsets || !input->pen_inc_edges || !input->pen_nm_offsets || !input->pen_nm_edges)) {
        return 1;
    }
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
        if (input->canopy_eta > 0.0 && !input->edge_inv_proj_area) return 1;
    }
    if (input->sec_canopy_weight > 0.0 && input->sec_canopy_pair_count > 0) {
        if (!input->sec_canopy_adj_offsets || !input->sec_canopy_adj_neighbors ||
            !input->sec_canopy_adj_row || !input->sec_canopy_adj_is_left ||
            !input->sec_canopy_w_pos || !input->sec_canopy_w_neg || !input->sec_canopy_table ||
            input->sec_canopy_stride < input->cap) {
            return 1;
        }
        if (input->sec_canopy_eta > 0.0 && !input->sec_edge_inv_proj_area) return 1;
    }
    for (int e = 0; e < input->n; ++e) {
        const int z = input->initial[e];
        if (z < 0 || z >= input->cap) return 1;
    }
    if (input->strict_fixed_k && !eval_only_call) {
        std::vector<int> cnt(input->cap, 0);
        for (int e = 0; e < input->n; ++e) ++cnt[input->initial[e]];
        for (int l = 0; l < input->cap; ++l) {
            if (cnt[l] < 1) return 1;
        }
    }
    if (!eval_only_call) {
        if (input->budget < 0) return 1;
        if (input->budget > 0) {
            if (input->move_count < 1 || !input->moves || !input->move_weights) return 1;
            double total_w = 0.0;
            for (int i = 0; i < input->move_count; ++i) {
                if (!std::isfinite(input->move_weights[i]) || input->move_weights[i] < 0.0) return 1;
                total_w += input->move_weights[i];
            }
            if (total_w <= 0.0) return 1;
            if (!input->use_internal_rng && (!input->randbelow || !input->random)) return 1;
            if (input->initial_temperature <= 0.0) {
                if (input->temperature_samples < 1) return 1;
                if (!std::isfinite(input->target_acceptance) ||
                    input->target_acceptance <= 0.0 || input->target_acceptance >= 1.0) return 1;
            }
        }
    }

    params = SearchParams{};
    params.n = input->n;
    params.cap = input->cap;
    params.budget = input->budget;
    params.flags = input->flags;
    params.is_v5 = true;
    params.pillar_scale = input->pillar_scale;
    params.quadratic_factor = input->quadratic_factor;
    params.reg = input->reg;
    params.degree_factor = input->degree_factor;
    params.gamma = input->gamma;
    params.remaining_seconds = input->remaining_seconds;
    params.target_acceptance = input->target_acceptance;
    params.initial_temperature = input->initial_temperature;
    params.warm_start_reheat_ratio = input->warm_start_reheat_ratio;
    params.temperature_samples = input->temperature_samples;
    params.temperature_walk_samples = input->temperature_walk_samples;
    params.free_update_interval = input->free_update_interval;
    params.is_warm_start = input->is_warm_start;
    params.strict_fixed_k = input->strict_fixed_k;
    params.adaptive_t0 = input->adaptive_t0;
    params.use_internal_rng = input->use_internal_rng;
    params.eval_only = eval_only_call ? 1 : input->eval_only;
    params.rng_seed = input->rng_seed;
    params.verify_drift_interval = input->verify_drift_interval > 0 ? input->verify_drift_interval : 1024;
    params.record_capacity = input->record_capacity;
    params.curve_sample_every = input->curve_sample_every;
    params.curve_capacity = input->curve_capacity;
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
    if (input->move_count > 0 && input->move_weights) {
        params.move_weights_d.assign(input->move_weights, input->move_weights + input->move_count);
    }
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
    params.sec_canopy_weight = input->sec_canopy_weight;
    params.sec_canopy_eta = input->sec_canopy_eta;
    params.sec_canopy_stride = input->sec_canopy_stride;
    params.sec_canopy_pair_count = input->sec_canopy_pair_count;
    params.sec_canopy_adj_offsets = input->sec_canopy_adj_offsets;
    params.sec_canopy_adj_neighbors = input->sec_canopy_adj_neighbors;
    params.sec_canopy_adj_row = input->sec_canopy_adj_row;
    params.sec_canopy_adj_is_left = input->sec_canopy_adj_is_left;
    params.sec_canopy_w_pos = input->sec_canopy_w_pos;
    params.sec_canopy_w_neg = input->sec_canopy_w_neg;
    params.sec_edge_inv_proj_area = input->sec_edge_inv_proj_area;
    params.sec_canopy_table = input->sec_canopy_table;
    params.guided_prob = input->guided_prob;
    params.guided_ops_mask = input->guided_ops_mask;
    params.guided_refresh_accepts = input->guided_refresh_accepts;
    params.guided_refresh_iters = input->guided_refresh_iters;
    params.guided_top_m = input->guided_top_m;
    params.randbelow = input->randbelow;
    params.random = input->random;
    params.record = input->record;
    return 0;
}
} // namespace

extern "C" COMPACT_EXPORT int compact_eval_v5(
    const SearchInputV5* input, DecompositionTerms* out_terms
) noexcept {
    if (!out_terms) return 1;
    try {
        SearchParams params{};
        if (validate_and_fill_v5_params(input, params, true) != 0) return 1;
        SearchOutputV4 dummy{};
        Search(params, dummy, nullptr).eval_only(*out_terms);
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COMPACT_EXPORT int compact_search_v5(
    const SearchInputV5* input, SearchOutputV5* output
) noexcept {
    if (!output || !output->layers || !output->attempted || !output->evaluated || !output->accepted) {
        return 1;
    }
    try {
        SearchParams params{};
        if (validate_and_fill_v5_params(input, params, input && input->eval_only != 0) != 0) {
            return 1;
        }
        SearchOutputV4 v4_out{};
        v4_out.layers = output->layers;
        v4_out.attempted = output->attempted;
        v4_out.evaluated = output->evaluated;
        v4_out.accepted = output->accepted;
        v4_out.guided_attempted = output->guided_attempted;
        v4_out.guided_evaluated = output->guided_evaluated;
        v4_out.guided_accepted = output->guided_accepted;
        Search(params, v4_out, output).run();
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
