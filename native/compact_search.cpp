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

#if defined(_WIN32)
#define COMPACT_EXPORT __declspec(dllexport)
#else
#define COMPACT_EXPORT
#endif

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

struct SearchOutputV2 {
    std::int32_t* layers;
    std::int32_t iterations, updates, timed_out;
    double value, start_temperature;
    std::int32_t *attempted, *evaluated, *accepted;
};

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
};

struct CostState {
    std::int64_t pillar = 0;
    std::int64_t degree_span = 0;
    double shared_energy = 0.0;
    std::int64_t layer_sum = 0;
    std::int64_t layer_sq_sum = 0;
    std::int64_t pen_count = 0;
    std::int64_t proj_sum = 0;
};

struct StateDelta {
    std::int64_t d_pillar = 0;
    std::int64_t d_degree_span = 0;
    double d_shared_energy = 0.0;
    std::int64_t d_layer_sum = 0;
    std::int64_t d_layer_sq_sum = 0;
    std::int64_t d_pen_count = 0;
    std::int64_t d_proj_sum = 0;

    void reset() noexcept {
        d_pillar = 0;
        d_degree_span = 0;
        d_shared_energy = 0.0;
        d_layer_sum = 0;
        d_layer_sq_sum = 0;
        d_pen_count = 0;
        d_proj_sum = 0;
    }
};

class Search {
public:
    Search(const SearchParams& input, SearchOutputV2& output)
        : in(input), out(output), started(Clock::now()), labels(in.cap), seen(in.n),
          blocked_stamp(in.cap, 0), total_move_weight(0),
          proj_scale((in.proj_weight > 0.0 && in.proj_pair_count > 0)
                         ? (in.proj_mode == 0 ? 0.25 * in.proj_weight : in.proj_weight)
                         : 0.0),
          has_proj(in.proj_weight > 0.0 && in.proj_pair_count > 0),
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

            comp_records.push_back(std::move(rec));
        }
    }

    void run() {
        std::fill_n(out.attempted, 4, 0);
        std::fill_n(out.evaluated, 4, 0);
        std::fill_n(out.accepted, 4, 0);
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
        const double start_temperature = in.budget > 0
            ? calibrate_temperature(current, cur_state, current_value)
            : 0.0;
        out.start_temperature = start_temperature;

        StateDelta sdelta;
        int single_edge = -1, single_target = 0;
        int subset_source = 0, subset_target = 0;
        int accept_counter = 0;

        for (int index = 0; index < in.budget && !expired(); ++index) {
            ++out.iterations;
            const int move = pick_weighted_move();
            ++out.attempted[move];
            double cand_value = current_value;
            bool ok = false;
            if (move == 0) {
                ok = propose_single_move(current, cur_state, sdelta, single_edge, single_target, cand_value);
            } else if (move == 1 || move == 2) {
                ok = propose_swap_or_kempe(current, move, cur_state, sdelta, subset_source, subset_target, cand_value);
            } else {
                ok = propose_shift(current, cur_state, sdelta, subset_source, subset_target, cand_value);
            }
            if (ok) {
                ++out.evaluated[move];
                const double delta = cand_value - current_value;
                const double progress = static_cast<double>(index) / std::max(1, in.budget - 1);
                const double temperature = start_temperature * std::pow(0.001, progress);
                if (delta <= 0 || accept_uphill(delta, temperature)) {
                    ++out.accepted[move];
                    if (move == 0) {
                        current[single_edge] = single_target;
                    } else if (move == 1 || move == 2) {
                        for (int u : chain)
                            current[u] = (current[u] == subset_source) ? subset_target : subset_source;
                    } else {
                        for (int u : chain)
                            current[u] = new_layer_of[u];
                    }
                    apply_delta(cur_state, sdelta);
                    ++accept_counter;
                    if ((accept_counter & 1023) == 0 && in.quadratic_factor) {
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
    SearchOutputV2& out;
    Clock::time_point started;
    Layers constrained, labels, seen, chain, blocked_stamp, legal_targets;
    std::int32_t stamp = 0;
    std::int32_t total_move_weight;
    double proj_scale;
    bool has_proj;
    std::vector<std::vector<std::pair<int, double>>> all_pair_neighbors;
    std::vector<Layers> all_edge_groups, all_pen_inc, all_pen_nm;
    std::vector<CompRecord> comp_records;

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
            + proj_scale * static_cast<double>(s.proj_sum);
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
            + proj_scale * static_cast<double>(s.proj_sum + d.d_proj_sum);
    }

    void apply_delta(CostState& s, const StateDelta& d) const noexcept {
        s.pillar += d.d_pillar;
        s.degree_span += d.d_degree_span;
        s.shared_energy += d.d_shared_energy;
        s.layer_sum += d.d_layer_sum;
        s.layer_sq_sum += d.d_layer_sq_sum;
        s.pen_count += d.d_pen_count;
        s.proj_sum += d.d_proj_sum;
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
        return s;
    }

    double cost(const Layers& layers) const {
        return assemble_cost(compute_state(layers));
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
            const int source = current[edge];
            ++stamp;
            if (stamp == 0) {
                std::fill(blocked_stamp.begin(), blocked_stamp.end(), 0);
                stamp = 1;
            }
            blocked_stamp[source] = stamp;
            for (int k = in.adj_offsets[edge]; k < in.adj_offsets[edge + 1]; ++k)
                blocked_stamp[current[in.adj[k]]] = stamp;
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
        const int old_z = current[chosen_edge];
        if (chosen_target == old_z) return false;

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

        out_edge = chosen_edge;
        out_target = chosen_target;
        out_value = assemble_cost_with_delta(cur_state, d);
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
            chain.push_back(edge);
            edge_stamp[edge] = est;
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

        out_source = source;
        out_target = target;
        out_value = assemble_cost_with_delta(cur_state, d);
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

    double calibrate_temperature(const Layers& current, const CostState& cur_state, double current_value) {
        const double reheat = in.is_warm_start ? in.warm_start_reheat_ratio : 1.0;
        if (in.initial_temperature > 0.0)
            return std::max(1e-3, in.initial_temperature * reheat);
        const int max_attempts = std::max(64, 4 * in.temperature_samples);
        std::vector<double> pos_deltas;
        pos_deltas.reserve(in.temperature_samples);
        StateDelta sdelta;
        int e = 0, t = 0, s = 0, tgt = 0;
        for (int attempt = 0; attempt < max_attempts && !expired(); ++attempt) {
            const int move = pick_weighted_move();
            double cand_val = current_value;
            bool ok = false;
            if (move == 0) {
                ok = propose_single_move(current, cur_state, sdelta, e, t, cand_val);
            } else if (move == 1 || move == 2) {
                ok = propose_swap_or_kempe(current, move, cur_state, sdelta, s, tgt, cand_val);
            } else {
                ok = propose_shift(current, cur_state, sdelta, s, tgt, cand_val);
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

        SearchOutputV2 v2_out{};
        v2_out.layers = output->layers;
        v2_out.attempted = output->attempted;
        v2_out.evaluated = output->evaluated;
        v2_out.accepted = output->accepted;
        Search(params, v2_out).run();
        output->iterations = v2_out.iterations;
        output->updates = v2_out.updates;
        output->timed_out = v2_out.timed_out;
        output->value = v2_out.value;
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

        Search(params, *output).run();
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

        Search(params, *output).run();
        return 0;
    } catch (...) {
        return 2;
    }
}
