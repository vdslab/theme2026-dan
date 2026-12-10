// C++17 native co-optimization kernel for 2.5D XY-Z Co-Optimization (Phase 2).
//
// Implements the Phase-1 mathematical formulation from experiments/free_xy_coopt_01/coopt_v2.py:
//   - Scale-invariant E_shape = w_pr * PR + w_pa * PA + w_conv * convexity + area_floor
//   - E_sep: Multi-direction (8-axis) log-sum-exp convex-hull separation for 0-shared pairs
//            and exact-bound separation for overlapping same-layer shared pairs
//   - E_{FI+P}: Uncapped pre-intrusion margin barrier with 3D Z-pillar boost and fan-in damping
//   - E_coh: Inter-layer shared-vertex centroid cohesion
//   - E_{proj,4dir}: 4-direction (45, 225, 135, 315 deg at 35 deg elevation) oblique projection separation
//   - E_scale + E_edge2 + E_anchor (mental-map preservation)
//   - O(m) spatial-hash grid pruning for constraint refresh
//   - Strict zero-self-crossing / zero-degenerate-pinch geometry guards & Armijo line search
//   - L-BFGS (Jacobi-preconditioned) / BB-Jacobi / Adam-momentum + optional lightweight 2-opt

#include "coopt_25d_kernel.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kProjElevationDeg = 35.0;
constexpr double kSinPitch = 0.5735764363510460;   // sin(35 deg)
constexpr double kProjZStepNorm = 0.8191520442889918 / 100.0; // cos(35 deg) / 100.0
constexpr double kSqrtHalf = 0.70710678118654752440; // sin(45 deg) = cos(45 deg)

// 8 separating axes covering [0, pi) evenly: angle = k * pi / 8
constexpr double kLseAxesX[8] = {
    1.0,
    0.9238795325112867,
    0.7071067811865476,
    0.3826834323650898,
    0.0,
    -0.3826834323650897,
    -0.7071067811865475,
    -0.9238795325112867,
};
constexpr double kLseAxesY[8] = {
    0.0,
    0.3826834323650898,
    0.7071067811865475,
    0.9238795325112867,
    1.0,
    0.9238795325112867,
    0.7071067811865476,
    0.3826834323650898,
};

// Precomputed 2x2 oblique projection matrices matching coopt_v2.py (_PROJ_MAT_45, _PROJ_MAT_135):
//   mat = [[-sin(yaw), cos(yaw)], [-cos(yaw)*sin(pitch), -sin(yaw)*sin(pitch)]]
constexpr double kProjMat45[2][2] = {
    {-kSqrtHalf, kSqrtHalf},
    {-kSqrtHalf * kSinPitch, -kSqrtHalf * kSinPitch},
};
constexpr double kProjMat135[2][2] = {
    {-kSqrtHalf, -kSqrtHalf},
    {kSqrtHalf * kSinPitch, -kSqrtHalf * kSinPitch},
};

struct Pt {
    double x;
    double y;
};

struct Tri {
    Pt a, b, c;
    double xmin, ymin, xmax, ymax;
};

inline double cross2(const Pt& o, const Pt& a, const Pt& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

inline double dist_sq(const Pt& a, const Pt& b) {
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    return dx * dx + dy * dy;
}

// Fast double-precision exp(x) for x <= 0.0 (< 1e-14 relative error on [-36, 0]).
// Avoids MinGW/Windows libc std::exp overhead in tight LSE loops.
inline double fast_exp_neg(double x) noexcept {
    if (x >= 0.0) return 1.0;
    if (x <= -36.0) return 0.0;
    constexpr double kInvLn2 = 1.44269504088896340736;
    constexpr double kLn2 = 0.69314718055994530942;
    double kf = std::floor(x * kInvLn2 + 0.5);
    int k = static_cast<int>(kf);
    double r = x - kf * kLn2;
    double p = 1.0 + r * (1.0 + r * (0.5 + r * (
        0.16666666666666666 + r * (
        0.041666666666666664 + r * (
        0.008333333333333333 + r * (
        0.001388888888888889 + r * (
        0.0001984126984126984 + r * (
        2.48015873015873e-5 + r * (
        2.7557319223985893e-6 + r * (
        2.755731922398589e-7 + r * 2.505210838544172e-8))))))))));
    std::uint64_t bits = static_cast<std::uint64_t>(k + 1023) << 52;
    double scale;
    std::memcpy(&scale, &bits, sizeof(double));
    return p * scale;
}

inline double rel_area_tolerance(double span) {
    double s = std::max(span, 0.0);
    return std::max(1e-18, std::min(1e-9, 1e-12 * s * s));
}

inline double point_segment_dist_sq(const Pt& p, const Pt& a, const Pt& b) {
    double vx = b.x - a.x;
    double vy = b.y - a.y;
    double wx = p.x - a.x;
    double wy = p.y - a.y;
    double len2 = vx * vx + vy * vy;
    if (len2 <= 1e-30) {
        return wx * wx + wy * wy;
    }
    double t = (wx * vx + wy * vy) / len2;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    double dx = a.x + t * vx - p.x;
    double dy = a.y + t * vy - p.y;
    return dx * dx + dy * dy;
}

inline bool segments_intersect_or_touch(const Pt& a, const Pt& b, const Pt& c, const Pt& d, double touch_eps) {
    double ab_xmin = std::min(a.x, b.x) - touch_eps;
    double ab_xmax = std::max(a.x, b.x) + touch_eps;
    double cd_xmin = std::min(c.x, d.x);
    double cd_xmax = std::max(c.x, d.x);
    if (ab_xmax < cd_xmin || cd_xmax < ab_xmin) return false;

    double ab_ymin = std::min(a.y, b.y) - touch_eps;
    double ab_ymax = std::max(a.y, b.y) + touch_eps;
    double cd_ymin = std::min(c.y, d.y);
    double cd_ymax = std::max(c.y, d.y);
    if (ab_ymax < cd_ymin || cd_ymax < ab_ymin) return false;

    double o1 = cross2(a, b, c);
    double o2 = cross2(a, b, d);
    double o3 = cross2(c, d, a);
    double o4 = cross2(c, d, b);

    if (((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) &&
        ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0))) {
        return true;
    }

    double touch_sq = touch_eps * touch_eps;
    if (point_segment_dist_sq(c, a, b) <= touch_sq) return true;
    if (point_segment_dist_sq(d, a, b) <= touch_sq) return true;
    if (point_segment_dist_sq(a, c, d) <= touch_sq) return true;
    if (point_segment_dist_sq(b, c, d) <= touch_sq) return true;
    return false;
}

inline double ring_signed_area(const std::vector<Pt>& pts) {
    const size_t n = pts.size();
    if (n < 3) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Pt& p = pts[i];
        const Pt& q = pts[(i + 1) % n];
        s += p.x * q.y - p.y * q.x;
    }
    return 0.5 * s;
}

inline double ring_signed_area_idx(const std::vector<int32_t>& ring, const std::vector<double>& x, const std::vector<double>& y) {
    const size_t n = ring.size();
    if (n < 3) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        int32_t u = ring[i];
        int32_t v = ring[(i + 1) % n];
        s += x[u] * y[v] - y[u] * x[v];
    }
    return 0.5 * s;
}

// Strict geometry check: rejects orientation flip, tiny/collapsed area, zero-length edges,
// duplicate/pinch non-adjacent vertices, and self-intersecting/touching segments.
inline bool is_ring_valid_and_simple(
    const std::vector<Pt>& pts,
    double ref_sa_sign,
    double min_area_thresh
) {
    const size_t k = pts.size();
    if (k < 3) return false;

    double xmin = pts[0].x, xmax = pts[0].x;
    double ymin = pts[0].y, ymax = pts[0].y;
    for (size_t i = 1; i < k; ++i) {
        if (pts[i].x < xmin) xmin = pts[i].x;
        if (pts[i].x > xmax) xmax = pts[i].x;
        if (pts[i].y < ymin) ymin = pts[i].y;
        if (pts[i].y > ymax) ymax = pts[i].y;
    }
    double local_span = std::max(xmax - xmin, ymax - ymin);
    if (local_span <= 1e-12) return false;

    double area_floor = std::max(min_area_thresh, rel_area_tolerance(local_span));
    double sa = ring_signed_area(pts);
    if (ref_sa_sign != 0.0 && sa * ref_sa_sign <= 0.0) return false;
    if (std::abs(sa) <= area_floor) return false;

    double min_len = std::max(1e-12, 1e-7 * local_span);
    double min_len_sq = min_len * min_len;
    double touch_eps = std::max(1e-13, std::min(1e-9, 1e-6 * local_span));

    // Reject duplicate / degenerate-pinch vertices anywhere in the ring
    for (size_t i = 0; i < k; ++i) {
        const Pt& p = pts[i];
        const Pt& q = pts[(i + 1) % k];
        if (dist_sq(p, q) <= min_len_sq) return false;
        for (size_t j = i + 2; j < k; ++j) {
            if (dist_sq(p, pts[j]) <= min_len_sq) return false;
        }
    }

    if (k == 3) return true;

    for (size_t i = 0; i < k; ++i) {
        const Pt& a = pts[i];
        const Pt& b = pts[(i + 1) % k];
        for (size_t j = i + 2; j < k; ++j) {
            if (i == 0 && j == k - 1) continue;
            if (segments_intersect_or_touch(a, b, pts[j], pts[(j + 1) % k], touch_eps)) {
                return false;
            }
        }
    }
    return true;
}

// Convex hull indices in CCW order matching solve_polygon_layout.hull_indices
inline void compute_hull_indices(const std::vector<Pt>& pts, std::vector<int32_t>& out_hull) {
    out_hull.clear();
    const int32_t k = static_cast<int32_t>(pts.size());
    if (k < 3) {
        for (int32_t i = 0; i < k; ++i) out_hull.push_back(i);
        return;
    }

    std::vector<int32_t> order(k);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
        if (pts[a].x != pts[b].x) return pts[a].x < pts[b].x;
        if (pts[a].y != pts[b].y) return pts[a].y < pts[b].y;
        return a < b;
    });

    // Deduplicate identical coordinates (preserving earliest index via stable-like key)
    std::vector<int32_t> uniq;
    uniq.reserve(k);
    for (int32_t idx : order) {
        if (uniq.empty() || pts[uniq.back()].x != pts[idx].x || pts[uniq.back()].y != pts[idx].y) {
            uniq.push_back(idx);
        }
    }
    if (uniq.size() < 3) {
        out_hull = std::move(uniq);
        return;
    }

    auto turn = [&](int32_t a, int32_t b, int32_t c) {
        return (pts[b].x - pts[a].x) * (pts[c].y - pts[a].y) -
               (pts[b].y - pts[a].y) * (pts[c].x - pts[a].x);
    };

    std::vector<int32_t> lower, upper;
    lower.reserve(uniq.size());
    upper.reserve(uniq.size());
    for (int32_t idx : uniq) {
        while (lower.size() > 1 && turn(lower[lower.size() - 2], lower.back(), idx) <= 0.0) {
            lower.pop_back();
        }
        lower.push_back(idx);
    }
    for (auto it = uniq.rbegin(); it != uniq.rend(); ++it) {
        int32_t idx = *it;
        while (upper.size() > 1 && turn(upper[upper.size() - 2], upper.back(), idx) <= 0.0) {
            upper.pop_back();
        }
        upper.push_back(idx);
    }
    if (!lower.empty()) out_hull.insert(out_hull.end(), lower.begin(), lower.end() - 1);
    if (!upper.empty()) out_hull.insert(out_hull.end(), upper.begin(), upper.end() - 1);
}

inline bool point_in_tri_inclusive(const Pt& p, const Pt& a, const Pt& b, const Pt& c) {
    double c1 = cross2(a, b, p);
    double c2 = cross2(b, c, p);
    double c3 = cross2(c, a, p);
    return (c1 >= -1e-13 && c2 >= -1e-13 && c3 >= -1e-13);
}

inline bool triangulate_simple_ring(const std::vector<Pt>& raw_pts, double expected_area, std::vector<Tri>& out_tris) {
    out_tris.clear();
    const size_t n = raw_pts.size();
    if (n < 3 || expected_area <= 1e-18) return false;

    std::vector<Pt> pts;
    pts.reserve(n);
    if (ring_signed_area(raw_pts) >= 0.0) {
        pts = raw_pts;
    } else {
        pts.assign(raw_pts.rbegin(), raw_pts.rend());
    }

    if (n == 3) {
        Tri t;
        t.a = pts[0]; t.b = pts[1]; t.c = pts[2];
        t.xmin = std::min({t.a.x, t.b.x, t.c.x});
        t.xmax = std::max({t.a.x, t.b.x, t.c.x});
        t.ymin = std::min({t.a.y, t.b.y, t.c.y});
        t.ymax = std::max({t.a.y, t.b.y, t.c.y});
        out_tris.push_back(t);
        return true;
    }

    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    out_tris.reserve(n - 2);

    double area_sum = 0.0;
    int guard = static_cast<int>(n * n + 16);
    double eps_scale = std::max(1e-16, 1e-12 * expected_area);
    while (idx.size() > 3 && guard-- > 0) {
        const size_t m = idx.size();
        int ear_pos = -1;
        bool collinear_ear = false;

        for (size_t i = 0; i < m; ++i) {
            int ip = idx[(i + m - 1) % m];
            int ic = idx[i];
            int in = idx[(i + 1) % m];
            const Pt& a = pts[ip];
            const Pt& b = pts[ic];
            const Pt& c = pts[in];
            double cr = cross2(a, b, c);
            if (cr <= eps_scale) continue;
            bool blocked = false;
            double txmin = std::min({a.x, b.x, c.x}) - 1e-12;
            double txmax = std::max({a.x, b.x, c.x}) + 1e-12;
            double tymin = std::min({a.y, b.y, c.y}) - 1e-12;
            double tymax = std::max({a.y, b.y, c.y}) + 1e-12;
            for (size_t j = 0; j < m; ++j) {
                int iw = idx[j];
                if (iw == ip || iw == ic || iw == in) continue;
                const Pt& w = pts[iw];
                if (w.x < txmin || w.x > txmax || w.y < tymin || w.y > tymax) continue;
                if (point_in_tri_inclusive(w, a, b, c)) {
                    blocked = true;
                    break;
                }
            }
            if (!blocked) {
                ear_pos = static_cast<int>(i);
                break;
            }
        }

        if (ear_pos < 0) {
            for (size_t i = 0; i < m; ++i) {
                int ip = idx[(i + m - 1) % m];
                int ic = idx[i];
                int in = idx[(i + 1) % m];
                double cr = cross2(pts[ip], pts[ic], pts[in]);
                if (std::abs(cr) <= eps_scale * 100.0) {
                    ear_pos = static_cast<int>(i);
                    collinear_ear = true;
                    break;
                }
            }
        }

        if (ear_pos < 0) return false;
        int ip = idx[(ear_pos + m - 1) % m];
        int ic = idx[ear_pos];
        int in = idx[(ear_pos + 1) % m];
        if (!collinear_ear) {
            Tri t;
            t.a = pts[ip]; t.b = pts[ic]; t.c = pts[in];
            t.xmin = std::min({t.a.x, t.b.x, t.c.x});
            t.xmax = std::max({t.a.x, t.b.x, t.c.x});
            t.ymin = std::min({t.a.y, t.b.y, t.c.y});
            t.ymax = std::max({t.a.y, t.b.y, t.c.y});
            area_sum += 0.5 * cross2(t.a, t.b, t.c);
            out_tris.push_back(t);
        }
        idx.erase(idx.begin() + ear_pos);
    }

    if (idx.size() == 3) {
        Tri t;
        t.a = pts[idx[0]]; t.b = pts[idx[1]]; t.c = pts[idx[2]];
        double cr = cross2(t.a, t.b, t.c);
        if (cr < -eps_scale * 100.0) return false;
        if (cr > eps_scale) {
            t.xmin = std::min({t.a.x, t.b.x, t.c.x});
            t.xmax = std::max({t.a.x, t.b.x, t.c.x});
            t.ymin = std::min({t.a.y, t.b.y, t.c.y});
            t.ymax = std::max({t.a.y, t.b.y, t.c.y});
            area_sum += 0.5 * cr;
            out_tris.push_back(t);
        }
    } else {
        return false;
    }

    if (std::abs(area_sum - expected_area) > 1e-4 * std::max(1e-12, expected_area)) {
        return false;
    }
    return !out_tris.empty();
}

inline double tri_tri_intersect_area(const Tri& t1, const Tri& t2) {
    if (t1.xmax <= t2.xmin || t2.xmax <= t1.xmin || t1.ymax <= t2.ymin || t2.ymax <= t1.ymin) {
        return 0.0;
    }
    // Fast 1-sided separating-axis test on the 3 CCW edges of t2:
    // if all 3 vertices of t1 lie strictly on the outside (cross2 <= 0) of any edge of t2, area is 0.
    if (cross2(t2.a, t2.b, t1.a) <= 0.0 && cross2(t2.a, t2.b, t1.b) <= 0.0 && cross2(t2.a, t2.b, t1.c) <= 0.0) return 0.0;
    if (cross2(t2.b, t2.c, t1.a) <= 0.0 && cross2(t2.b, t2.c, t1.b) <= 0.0 && cross2(t2.b, t2.c, t1.c) <= 0.0) return 0.0;
    if (cross2(t2.c, t2.a, t1.a) <= 0.0 && cross2(t2.c, t2.a, t1.b) <= 0.0 && cross2(t2.c, t2.a, t1.c) <= 0.0) return 0.0;
    // Also test the 3 CCW edges of t1 against t2.
    if (cross2(t1.a, t1.b, t2.a) <= 0.0 && cross2(t1.a, t1.b, t2.b) <= 0.0 && cross2(t1.a, t1.b, t2.c) <= 0.0) return 0.0;
    if (cross2(t1.b, t1.c, t2.a) <= 0.0 && cross2(t1.b, t1.c, t2.b) <= 0.0 && cross2(t1.b, t1.c, t2.c) <= 0.0) return 0.0;
    if (cross2(t1.c, t1.a, t2.a) <= 0.0 && cross2(t1.c, t1.a, t2.b) <= 0.0 && cross2(t1.c, t1.a, t2.c) <= 0.0) return 0.0;

    Pt bufA[12];
    Pt bufB[12];
    bufA[0] = t1.a;
    bufA[1] = t1.b;
    bufA[2] = t1.c;
    int n_in = 3;

    const Pt clip_pts[3] = {t2.a, t2.b, t2.c};
    Pt* cur = bufA;
    Pt* nxt = bufB;

    for (int e = 0; e < 3; ++e) {
        const Pt& p0 = clip_pts[e];
        const Pt& p1 = clip_pts[(e + 1) % 3];
        int n_out = 0;
        Pt prev = cur[n_in - 1];
        double prev_side = cross2(p0, p1, prev);
        bool prev_in = (prev_side >= 0.0);

        for (int i = 0; i < n_in; ++i) {
            const Pt& curr = cur[i];
            double curr_side = cross2(p0, p1, curr);
            bool curr_in = (curr_side >= 0.0);
            if (curr_in != prev_in) {
                double denom = prev_side - curr_side;
                if (std::abs(denom) > 1e-30) {
                    double t = prev_side / denom;
                    nxt[n_out++] = {prev.x + t * (curr.x - prev.x), prev.y + t * (curr.y - prev.y)};
                }
            }
            if (curr_in) {
                nxt[n_out++] = curr;
            }
            prev = curr;
            prev_side = curr_side;
            prev_in = curr_in;
        }
        if (n_out < 3) return 0.0;
        n_in = n_out;
        std::swap(cur, nxt);
    }

    double s = 0.0;
    for (int i = 0; i < n_in; ++i) {
        const Pt& p = cur[i];
        const Pt& q = cur[(i + 1) % n_in];
        s += p.x * q.y - p.y * q.x;
    }
    return 0.5 * std::max(0.0, s);
}

inline double poly_overlap_area_bounded(
    double ax0, double ay0, double ax1, double ay1, const std::vector<Tri>& tris1,
    double bx0, double by0, double bx1, double by1, const std::vector<Tri>& tris2,
    double stop_thresh
) {
    double ix0 = std::max(ax0, bx0);
    double ix1 = std::min(ax1, bx1);
    if (ix1 <= ix0) return 0.0;
    double iy0 = std::max(ay0, by0);
    double iy1 = std::min(ay1, by1);
    if (iy1 <= iy0) return 0.0;

    double total = 0.0;
    for (const auto& t1 : tris1) {
        if (t1.xmax <= ix0 || ix1 <= t1.xmin || t1.ymax <= iy0 || iy1 <= t1.ymin) continue;
        for (const auto& t2 : tris2) {
            if (t2.xmax <= ix0 || ix1 <= t2.xmin || t2.ymax <= iy0 || iy1 <= t2.ymin) continue;
            total += tri_tri_intersect_area(t1, t2);
            if (stop_thresh > 0.0 && total > stop_thresh) return total;
        }
    }
    return total;
}

inline double tri_tri_intersect_area_shifted(const Tri& t1, double sh, const Tri& t2) {
    if (t1.xmax <= t2.xmin || t2.xmax <= t1.xmin || (t1.ymax + sh) <= t2.ymin || t2.ymax <= (t1.ymin + sh)) {
        return 0.0;
    }
    Tri shifted;
    shifted.a = {t1.a.x, t1.a.y + sh};
    shifted.b = {t1.b.x, t1.b.y + sh};
    shifted.c = {t1.c.x, t1.c.y + sh};
    shifted.xmin = t1.xmin;
    shifted.xmax = t1.xmax;
    shifted.ymin = t1.ymin + sh;
    shifted.ymax = t1.ymax + sh;
    return tri_tri_intersect_area(shifted, t2);
}

inline double poly_overlap_area_shifted(
    double ax0, double ay0, double ax1, double ay1, const std::vector<Tri>& tris1,
    double bx0, double by0, double bx1, double by1, const std::vector<Tri>& tris2,
    double sh,
    double stop_thresh
) {
    double ix0 = std::max(ax0, bx0);
    double ix1 = std::min(ax1, bx1);
    if (ix1 <= ix0) return 0.0;
    double iy0 = std::max(ay0 + sh, by0);
    double iy1 = std::min(ay1 + sh, by1);
    if (iy1 <= iy0) return 0.0;

    double total = 0.0;
    for (const auto& t1 : tris1) {
        if (t1.xmax <= ix0 || ix1 <= t1.xmin || (t1.ymax + sh) <= iy0 || iy1 <= (t1.ymin + sh)) continue;
        for (const auto& t2 : tris2) {
            if (t2.xmax <= ix0 || ix1 <= t2.xmin || t2.ymax <= iy0 || iy1 <= t2.ymin) continue;
            total += tri_tri_intersect_area_shifted(t1, sh, t2);
            if (stop_thresh > 0.0 && total > stop_thresh) return total;
        }
    }
    return total;
}

// Fast exact simplicity test for polygon ring (no self-crossing or near-touching non-adjacent edges).
inline bool is_ring_simple_no_self_cross(const std::vector<Pt>& pts, double local_span) {
    const size_t k = pts.size();
    if (k < 3) return false;
    if (k == 3) return true;
    double touch_eps = std::max(1e-14, 1e-11 * std::max(local_span, 1e-12));
    for (size_t i = 0; i < k; ++i) {
        const Pt& a = pts[i];
        const Pt& b = pts[(i + 1) % k];
        for (size_t j = i + 2; j < k; ++j) {
            if (i == 0 && j == k - 1) continue;
            if (segments_intersect_or_touch(a, b, pts[j], pts[(j + 1) % k], touch_eps)) {
                return false;
            }
        }
    }
    return true;
}

// Returns: 1 = strictly inside, 0 = strictly outside, -1 = within boundary_tol (uncertain).
inline int point_in_ring_status(
    const Pt& p,
    const std::vector<Pt>& ring,
    double bxmin, double bymin, double bxmax, double bymax,
    double boundary_tol
) {
    if (p.x < bxmin - boundary_tol || p.x > bxmax + boundary_tol ||
        p.y < bymin - boundary_tol || p.y > bymax + boundary_tol) {
        return 0;
    }
    const double tol_sq = boundary_tol * boundary_tol;
    const size_t n = ring.size();
    bool inside = false;
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = ring[i];
        const Pt& b = ring[(i + 1) % n];
        if (point_segment_dist_sq(p, a, b) <= tol_sq) {
            return -1;
        }
        if ((a.y > p.y) != (b.y > p.y)) {
            double x_int = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if (p.x < x_int) inside = !inside;
        }
    }
    return inside ? 1 : 0;
}

inline bool point_in_ring_ray(const Pt& p, const std::vector<Pt>& ring, double bxmin, double bymin, double bxmax, double bymax) {
    constexpr double kPad = 1e-12;
    if (p.x < bxmin - kPad || p.x > bxmax + kPad || p.y < bymin - kPad || p.y > bymax + kPad) {
        return false;
    }
    const size_t n = ring.size();
    bool inside = false;
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = ring[i];
        const Pt& b = ring[(i + 1) % n];
        if (point_segment_dist_sq(p, a, b) <= 1e-24) {
            return true; // boundary covered
        }
        if ((a.y > p.y) != (b.y > p.y)) {
            double x_int = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if (p.x < x_int) inside = !inside;
        }
    }
    return inside;
}

// Starrize ring around convex hull area centroid (matching solve_polygon_layout.starrize).
inline std::vector<int32_t> starrize_ring_nodes(
    const std::vector<int32_t>& ring,
    const std::vector<double>& x,
    const std::vector<double>& y
) {
    const size_t n = ring.size();
    if (n < 3) return ring;

    std::vector<Pt> pts(n);
    for (size_t i = 0; i < n; ++i) {
        pts[i] = {x[ring[i]], y[ring[i]]};
    }
    std::vector<int32_t> hull;
    compute_hull_indices(pts, hull);

    double cx = 0.0, cy = 0.0;
    if (hull.size() >= 3) {
        double twice_area = 0.0;
        double sx = 0.0, sy = 0.0;
        for (size_t i = 0; i < hull.size(); ++i) {
            const Pt& pa = pts[hull[i]];
            const Pt& pb = pts[hull[(i + 1) % hull.size()]];
            double cr = pa.x * pb.y - pb.x * pa.y;
            twice_area += cr;
            sx += (pa.x + pb.x) * cr;
            sy += (pa.y + pb.y) * cr;
        }
        if (std::abs(twice_area) > 1e-12) {
            cx = sx / (3.0 * twice_area);
            cy = sy / (3.0 * twice_area);
        } else {
            for (const auto& p : pts) { cx += p.x; cy += p.y; }
            cx /= static_cast<double>(n);
            cy /= static_cast<double>(n);
        }
    } else {
        for (const auto& p : pts) { cx += p.x; cy += p.y; }
        cx /= static_cast<double>(n);
        cy /= static_cast<double>(n);
    }

    std::vector<int32_t> sorted = ring;
    std::sort(sorted.begin(), sorted.end(), [&](int32_t ua, int32_t ub) {
        double dxa = x[ua] - cx, dya = y[ua] - cy;
        double dxb = x[ub] - cx, dyb = y[ub] - cy;
        double aa = std::atan2(dya, dxa);
        double ab = std::atan2(dyb, dxb);
        if (aa != ab) return aa < ab;
        double ra = dxa * dxa + dya * dya;
        double rb = dxb * dxb + dyb * dyb;
        if (ra != rb) return ra < rb;
        return ua < ub;
    });
    return sorted;
}

inline std::vector<int32_t> uncross_ring_2opt(
    const std::vector<int32_t>& ring_in,
    const std::vector<double>& x,
    const std::vector<double>& y,
    int max_passes = 8
) {
    std::vector<int32_t> ring = ring_in;
    const size_t n = ring.size();
    if (n <= 3) return ring;

    for (int pass = 0; pass < max_passes; ++pass) {
        bool changed = false;
        for (size_t i = 0; i < n; ++i) {
            Pt a{x[ring[i]], y[ring[i]]};
            Pt b{x[ring[(i + 1) % n]], y[ring[(i + 1) % n]]};
            for (size_t j = i + 2; j < n; ++j) {
                if (i == 0 && j == n - 1) continue;
                Pt c{x[ring[j]], y[ring[j]]};
                Pt d{x[ring[(j + 1) % n]], y[ring[(j + 1) % n]]};
                if (segments_intersect_or_touch(a, b, c, d, 0.0)) {
                    std::reverse(ring.begin() + static_cast<std::ptrdiff_t>(i + 1),
                                 ring.begin() + static_cast<std::ptrdiff_t>(j + 1));
                    changed = true;
                    a = {x[ring[i]], y[ring[i]]};
                    b = {x[ring[(i + 1) % n]], y[ring[(i + 1) % n]]};
                }
            }
        }
        if (!changed) break;
    }
    if (ring_signed_area_idx(ring, x, y) < 0.0) {
        std::reverse(ring.begin(), ring.end());
    }
    return ring;
}

inline double ring_reg_ratio_idx(const std::vector<int32_t>& ring, const std::vector<double>& x, const std::vector<double>& y) {
    const size_t k = ring.size();
    if (k < 3) return 1.0;
    double sa = 0.0;
    double perim = 0.0;
    for (size_t i = 0; i < k; ++i) {
        int32_t u = ring[i];
        int32_t v = ring[(i + 1) % k];
        sa += x[u] * y[v] - y[u] * x[v];
        double dx = x[v] - x[u];
        double dy = y[v] - y[u];
        perim += std::sqrt(dx * dx + dy * dy);
    }
    double area = 0.5 * std::abs(sa);
    double denom = std::max(4.0 * static_cast<double>(k) * std::tan(kPi / static_cast<double>(k)) * area, 1e-15);
    return (perim * perim) / denom;
}

inline std::vector<int32_t> safe_starrize_ring(
    const std::vector<int32_t>& ring,
    const std::vector<double>& x,
    const std::vector<double>& y,
    double min_area
) {
    auto check = [&](const std::vector<int32_t>& r) {
        std::vector<Pt> pts(r.size());
        for (size_t i = 0; i < r.size(); ++i) pts[i] = {x[r[i]], y[r[i]]};
        return is_ring_valid_and_simple(pts, 0.0, min_area);
    };

    std::vector<int32_t> cand = starrize_ring_nodes(ring, x, y);
    if (ring_signed_area_idx(cand, x, y) < 0.0) {
        std::reverse(cand.begin(), cand.end());
    }
    if (check(cand)) return cand;

    const size_t n = ring.size();
    double cx = 0.0, cy = 0.0;
    for (int32_t u : ring) { cx += x[u]; cy += y[u]; }
    cx /= static_cast<double>(n);
    cy /= static_cast<double>(n);

    std::vector<int32_t> cand2 = ring;
    std::sort(cand2.begin(), cand2.end(), [&](int32_t ua, int32_t ub) {
        double dxa = x[ua] - cx, dya = y[ua] - cy;
        double dxb = x[ub] - cx, dyb = y[ub] - cy;
        double aa = std::atan2(dya, dxa);
        double ab = std::atan2(dyb, dxb);
        if (aa != ab) return aa < ab;
        double ra = dxa * dxa + dya * dya;
        double rb = dxb * dxb + dyb * dyb;
        if (ra != rb) return ra < rb;
        return ua < ub;
    });
    if (ring_signed_area_idx(cand2, x, y) < 0.0) {
        std::reverse(cand2.begin(), cand2.end());
    }
    if (check(cand2)) return cand2;

    std::vector<int32_t> cand3 = uncross_ring_2opt(cand, x, y);
    if (check(cand3)) return cand3;
    return cand;
}

// Lightweight boundary 2-opt: uncrosses any crossing edges and greedily accepts
// perimeter-reducing 2-opt swaps that preserve validity and improve regularity.
inline int32_t lightweight_2opt_ring(
    std::vector<int32_t>& ring,
    const std::vector<double>& x,
    const std::vector<double>& y,
    double ref_sa_sign,
    double min_area
) {
    const size_t k = ring.size();
    if (k < 4 || k > 48) return 0;

    int32_t swaps = 0;
    std::vector<Pt> pts(k);
    auto fill_pts = [&](const std::vector<int32_t>& r) {
        for (size_t i = 0; i < k; ++i) pts[i] = {x[r[i]], y[r[i]]};
    };

    fill_pts(ring);
    if (!is_ring_valid_and_simple(pts, ref_sa_sign, min_area)) {
        std::vector<int32_t> uncrossed = uncross_ring_2opt(ring, x, y, 6);
        if (ref_sa_sign != 0.0 && ring_signed_area_idx(uncrossed, x, y) * ref_sa_sign < 0.0) {
            std::reverse(uncrossed.begin(), uncrossed.end());
        }
        fill_pts(uncrossed);
        if (is_ring_valid_and_simple(pts, ref_sa_sign, min_area)) {
            ring = std::move(uncrossed);
            swaps++;
        } else {
            return 0;
        }
    }

    double cur_reg = ring_reg_ratio_idx(ring, x, y);
    if (cur_reg <= 1.05) return swaps;

    std::vector<int32_t> trial = ring;
    for (int pass = 0; pass < 3; ++pass) {
        bool improved = false;
        for (size_t i = 0; i < k; ++i) {
            int32_t u0 = ring[i];
            int32_t u1 = ring[(i + 1) % k];
            double dx0 = x[u1] - x[u0], dy0 = y[u1] - y[u0];
            double len0 = std::sqrt(dx0 * dx0 + dy0 * dy0);
            for (size_t j = i + 2; j < k; ++j) {
                if (i == 0 && j == k - 1) continue;
                int32_t v0 = ring[j];
                int32_t v1 = ring[(j + 1) % k];
                double dx1 = x[v1] - x[v0], dy1 = y[v1] - y[v0];
                double len1 = std::sqrt(dx1 * dx1 + dy1 * dy1);
                double ndx0 = x[v0] - x[u0], ndy0 = y[v0] - y[u0];
                double ndx1 = x[v1] - x[u1], ndy1 = y[v1] - y[u1];
                double new_len = std::sqrt(ndx0 * ndx0 + ndy0 * ndy0) + std::sqrt(ndx1 * ndx1 + ndy1 * ndy1);
                if (new_len + 1e-10 >= len0 + len1) continue;

                trial = ring;
                std::reverse(trial.begin() + static_cast<std::ptrdiff_t>(i + 1),
                             trial.begin() + static_cast<std::ptrdiff_t>(j + 1));
                fill_pts(trial);
                if (!is_ring_valid_and_simple(pts, ref_sa_sign, min_area)) continue;
                double new_reg = ring_reg_ratio_idx(trial, x, y);
                if (new_reg < cur_reg - 1e-6) {
                    ring = std::move(trial);
                    cur_reg = new_reg;
                    swaps++;
                    improved = true;
                    break;
                }
            }
            if (improved) break;
        }
        if (!improved) break;
    }
    return swaps;
}

// ============================================================================
// O(m) Spatial Hash Grid for 2D AABBs and Points
// ============================================================================

class SpatialHashGrid2D {
public:
    struct Entry {
        int32_t cx;
        int32_t cy;
        int32_t id;
        int32_t next;
    };

    double cell_size = 1.0;
    double inv_cell = 1.0;
    uint32_t mask = 0;
    std::vector<int32_t> buckets;
    std::vector<Entry> entries;
    std::vector<int32_t> large_ids;
    std::vector<int32_t> visit_stamp;
    int32_t cur_stamp = 1;

    static inline uint32_t hash_cell(int32_t cx, int32_t cy) {
        uint64_t ux = static_cast<uint32_t>(cx);
        uint64_t uy = static_cast<uint32_t>(cy);
        uint64_t h = ux * 0x9E3779B97F4A7C15ULL ^ (uy * 0xBF58476D1CE4E5B9ULL);
        h ^= h >> 30;
        h *= 0xBF58476D1CE4E5B9ULL;
        h ^= h >> 27;
        return static_cast<uint32_t>(h);
    }

    void init_buckets(int32_t num_items, double cs) {
        cell_size = std::max(cs, 1e-9);
        inv_cell = 1.0 / cell_size;
        size_t pow2 = 256;
        size_t target = static_cast<size_t>(std::max(num_items, 1)) * 4;
        while (pow2 < target) pow2 <<= 1;
        mask = static_cast<uint32_t>(pow2 - 1);
        buckets.assign(pow2, -1);
        entries.clear();
        entries.reserve(static_cast<size_t>(num_items) * 2);
        large_ids.clear();
        visit_stamp.assign(static_cast<size_t>(num_items), 0);
        cur_stamp = 1;
    }

    inline int32_t cell_coord(double v) const {
        double scaled = v * inv_cell;
        // Clamp to safe int32 range for extreme coordinates
        if (scaled > 1e8) return 100000000;
        if (scaled < -1e8) return -100000000;
        return static_cast<int32_t>(std::floor(scaled));
    }

    inline void insert_cell(int32_t cx, int32_t cy, int32_t id) {
        uint32_t b = hash_cell(cx, cy) & mask;
        int32_t idx = static_cast<int32_t>(entries.size());
        entries.push_back({cx, cy, id, buckets[b]});
        buckets[b] = idx;
    }

    void build_boxes(
        int32_t m,
        const std::vector<double>& xmin,
        const std::vector<double>& ymin,
        const std::vector<double>& xmax,
        const std::vector<double>& ymax,
        double cs
    ) {
        init_buckets(m, cs);
        for (int32_t i = 0; i < m; ++i) {
            int32_t ix0 = cell_coord(xmin[i]);
            int32_t ix1 = cell_coord(xmax[i]);
            int32_t iy0 = cell_coord(ymin[i]);
            int32_t iy1 = cell_coord(ymax[i]);
            int64_t nx = static_cast<int64_t>(ix1) - ix0 + 1;
            int64_t ny = static_cast<int64_t>(iy1) - iy0 + 1;
            if (nx * ny > 64) {
                large_ids.push_back(i);
                continue;
            }
            for (int32_t ix = ix0; ix <= ix1; ++ix) {
                for (int32_t iy = iy0; iy <= iy1; ++iy) {
                    insert_cell(ix, iy, i);
                }
            }
        }
    }

    void build_points(int32_t n, const std::vector<double>& px, const std::vector<double>& py, double cs) {
        init_buckets(n, cs);
        for (int32_t i = 0; i < n; ++i) {
            insert_cell(cell_coord(px[i]), cell_coord(py[i]), i);
        }
    }

    inline int32_t next_stamp(int32_t max_items) {
        ++cur_stamp;
        if (cur_stamp >= 2000000000) {
            std::fill(visit_stamp.begin(), visit_stamp.begin() + max_items, 0);
            cur_stamp = 1;
        }
        return cur_stamp;
    }

    // Query all b > a whose AABB intersects AABB(a)
    void query_box_pairs_above(
        int32_t a,
        int32_t total_boxes,
        const std::vector<double>& xmin,
        const std::vector<double>& ymin,
        const std::vector<double>& xmax,
        const std::vector<double>& ymax,
        std::vector<int32_t>& out_b
    ) {
        out_b.clear();
        double ax0 = xmin[a], ay0 = ymin[a], ax1 = xmax[a], ay1 = ymax[a];
        int32_t ix0 = cell_coord(ax0);
        int32_t ix1 = cell_coord(ax1);
        int32_t iy0 = cell_coord(ay0);
        int32_t iy1 = cell_coord(ay1);
        int64_t nx = static_cast<int64_t>(ix1) - ix0 + 1;
        int64_t ny = static_cast<int64_t>(iy1) - iy0 + 1;

        if (nx * ny > 64) {
            for (int32_t b = a + 1; b < total_boxes; ++b) {
                if (xmax[b] >= ax0 && ax1 >= xmin[b] && ymax[b] >= ay0 && ay1 >= ymin[b]) {
                    out_b.push_back(b);
                }
            }
            return;
        }

        int32_t st = next_stamp(total_boxes);
        for (int32_t ix = ix0; ix <= ix1; ++ix) {
            for (int32_t iy = iy0; iy <= iy1; ++iy) {
                uint32_t bkt = hash_cell(ix, iy) & mask;
                for (int32_t e = buckets[bkt]; e != -1; e = entries[e].next) {
                    const Entry& ent = entries[e];
                    if (ent.cx != ix || ent.cy != iy) continue;
                    int32_t b = ent.id;
                    if (b <= a || visit_stamp[b] == st) continue;
                    visit_stamp[b] = st;
                    if (xmax[b] >= ax0 && ax1 >= xmin[b] && ymax[b] >= ay0 && ay1 >= ymin[b]) {
                        out_b.push_back(b);
                    }
                }
            }
        }
        for (int32_t b : large_ids) {
            if (b <= a || visit_stamp[b] == st) continue;
            visit_stamp[b] = st;
            if (xmax[b] >= ax0 && ax1 >= xmin[b] && ymax[b] >= ay0 && ay1 >= ymin[b]) {
                out_b.push_back(b);
            }
        }
    }

    // Query all points inside AABB [qx0, qx1] x [qy0, qy1]
    void query_points_in_box(
        double qx0, double qy0, double qx1, double qy1,
        int32_t total_points,
        const std::vector<double>& px,
        const std::vector<double>& py,
        std::vector<int32_t>& out_pts
    ) {
        out_pts.clear();
        int32_t ix0 = cell_coord(qx0);
        int32_t ix1 = cell_coord(qx1);
        int32_t iy0 = cell_coord(qy0);
        int32_t iy1 = cell_coord(qy1);
        int64_t nx = static_cast<int64_t>(ix1) - ix0 + 1;
        int64_t ny = static_cast<int64_t>(iy1) - iy0 + 1;

        if (nx * ny > 128) {
            for (int32_t v = 0; v < total_points; ++v) {
                if (px[v] >= qx0 && px[v] <= qx1 && py[v] >= qy0 && py[v] <= qy1) {
                    out_pts.push_back(v);
                }
            }
            return;
        }

        int32_t st = next_stamp(total_points);
        for (int32_t ix = ix0; ix <= ix1; ++ix) {
            for (int32_t iy = iy0; iy <= iy1; ++iy) {
                uint32_t bkt = hash_cell(ix, iy) & mask;
                for (int32_t e = buckets[bkt]; e != -1; e = entries[e].next) {
                    const Entry& ent = entries[e];
                    if (ent.cx != ix || ent.cy != iy) continue;
                    int32_t v = ent.id;
                    if (visit_stamp[v] == st) continue;
                    visit_stamp[v] = st;
                    if (px[v] >= qx0 && px[v] <= qx1 && py[v] >= qy0 && py[v] <= qy1) {
                        out_pts.push_back(v);
                    }
                }
            }
        }
    }
};

// ============================================================================
// Core Co-Optimization Engine
// ============================================================================

struct EnergyBreakdown {
    double total = 0.0;
    double e_shape = 0.0;
    double e_sep = 0.0;
    double e_fi = 0.0;
    double e_coh = 0.0;
    double e_proj = 0.0;
    double e_scale = 0.0;
    double e_edge2 = 0.0;
    double e_anchor = 0.0;
    double e_area_log = 0.0;
    double e_area_barrier = 0.0;
};

struct ActiveConstraints {
    // 1. E_sep pairs
    std::vector<int32_t> sep_ia;
    std::vector<int32_t> sep_ib;
    std::vector<double> sep_req;
    std::vector<double> sep_w;
    std::vector<uint8_t> sep_is_shared;

    // 2. E_{FI+P} pairs
    std::vector<int32_t> pen_face;
    std::vector<int32_t> pen_v;
    std::vector<int32_t> pen_ua;
    std::vector<int32_t> pen_ub;
    std::vector<double> pen_w;
    std::vector<double> pen_sign;
    std::vector<uint8_t> pen_init_inside;

    // 3. E_{proj,4dir} candidate pairs for 45, 225, 135, 315 deg
    std::vector<int32_t> proj_ia[4];
    std::vector<int32_t> proj_ib[4];

    // Per-step hot subsets (strictly covering all pairs reachable within 1 step)
    std::vector<int32_t> hot_sep_idx;
    std::vector<int32_t> hot_proj_idx[4];
};

class CooptEngine {
public:
    int32_t N = 0;
    int32_t M = 0;
    int32_t E2 = 0;
    CooptParams params{};

    std::vector<double> x0, y0;
    std::vector<std::vector<int32_t>> rings;
    std::vector<int32_t> face_layers;
    std::vector<double> face_layers_f;
    std::vector<double> face_k;
    std::vector<double> face_reg_denom;
    std::vector<double> min_face_areas;
    std::vector<double> face_area_targets;

    std::vector<int32_t> e2_u, e2_v;
    std::vector<double> e2_target;
    std::vector<int32_t> node_z_lo, node_z_hi;

    // Flat incidence arrays (rebuilt whenever rings change via starrize / 2-opt)
    std::vector<int32_t> pt_edge;
    std::vector<int32_t> pt_vert;
    std::vector<int32_t> pt_prev;
    std::vector<int32_t> pt_next;
    std::vector<double> ref_sa_signs;

    // Shared-face topology & inter-layer cohesion pairs
    std::vector<std::vector<int32_t>> shared_adj; // for each face a, sorted faces b > a sharing >=1 vertex
    std::vector<int32_t> coh_ia, coh_ib;
    std::vector<double> coh_w;
    std::vector<double> vert_face_deg;

    // Cached buffers to avoid per-step heap allocations
    ActiveConstraints active;
    SpatialHashGrid2D grid_faces;
    SpatialHashGrid2D grid_pts;
    std::vector<double> bxmin, bymin, bxmax, bymax;
    std::vector<double> pxmin, pymin, pxmax, pymax;
    std::vector<double> sa_cur, abs_area_cur, cx_cur, cy_cur;
    std::vector<double> lse_min, lse_max, lse_slow, lse_shigh, lse_sl, lse_sh;
    std::vector<double> lse_wl_raw, lse_wh_raw, lse_low_g, lse_high_g;
    std::vector<double> proj_coords_x, proj_coords_y, g_proj_x, g_proj_y;
    std::vector<double> face_g_x, face_g_y;
    std::vector<int32_t> face_member_stamp;
    std::vector<int32_t> shared_face_stamp;
    std::vector<int32_t> pen_v_deg_buf;
    std::vector<double> v_damp_buf;
    struct PenRow {
        double viol;
        double t_edge;
        double ux;
        double uy;
        bool active;
    };
    std::vector<PenRow> pen_rows_buf;
    std::vector<double> lse_slow0, lse_shigh0;
    std::vector<Pt> tmp_pts;
    std::vector<int32_t> tmp_hull;

    bool init_from_raw(
        int32_t n_nodes, int32_t m_faces, int32_t m_edges2,
        const double* in_x0, const double* in_y0,
        const int32_t* f_offsets, const int32_t* f_nodes,
        const int32_t* f_layers, const double* f_min_areas,
        const int32_t* in_e2_u, const int32_t* in_e2_v, const double* in_e2_target,
        const int32_t* z_lo, const int32_t* z_hi,
        const CooptParams& p,
        const double* f_area_targets = nullptr
    ) {
        if (n_nodes < 0 || m_faces < 0 || m_edges2 < 0) return false;
        if (n_nodes > 0 && (!in_x0 || !in_y0 || !z_lo || !z_hi)) return false;
        if (m_faces > 0 && (!f_offsets || !f_nodes || !f_layers || !f_min_areas)) return false;
        if (m_edges2 > 0 && (!in_e2_u || !in_e2_v || !in_e2_target)) return false;

        if (!std::isfinite(p.w_area_log) || p.w_area_log < 0.0) return false;
        if (!std::isfinite(p.w_area_barrier) || p.w_area_barrier < 0.0) return false;
        if (!std::isfinite(p.area_barrier_frac) || p.area_barrier_frac < 0.0) return false;
        if (!std::isfinite(p.fill_target_lo) || p.fill_target_lo < 0.0) return false;
        if (!std::isfinite(p.fill_target_hi) || p.fill_target_hi < 0.0) return false;
        if (p.fill_target_lo > 0.0 && p.fill_target_hi > 0.0 && p.fill_target_lo > p.fill_target_hi) return false;
        if (p.scale_fair_mode != COOPT_SCALE_LEGACY && p.scale_fair_mode != COOPT_SCALE_FAIR) return false;

        N = n_nodes;
        M = m_faces;
        E2 = m_edges2;
        params = p;

        x0.assign(in_x0, in_x0 + N);
        y0.assign(in_y0, in_y0 + N);
        for (int32_t i = 0; i < N; ++i) {
            if (!std::isfinite(x0[i]) || !std::isfinite(y0[i])) return false;
        }
        node_z_lo.assign(z_lo, z_lo + N);
        node_z_hi.assign(z_hi, z_hi + N);

        rings.resize(M);
        face_layers.assign(f_layers, f_layers + M);
        face_layers_f.resize(M);
        face_k.resize(M);
        face_reg_denom.resize(M);
        min_face_areas.assign(f_min_areas, f_min_areas + M);
        face_area_targets.resize(M);
        vert_face_deg.assign(N, 1.0);

        for (int32_t a = 0; a < M; ++a) {
            int32_t s = f_offsets[a];
            int32_t e = f_offsets[a + 1];
            if (s < 0 || e < s || e - s < 3) return false;
            rings[a].assign(f_nodes + s, f_nodes + e);
            for (int32_t v : rings[a]) {
                if (v < 0 || v >= N) return false;
                vert_face_deg[v] += 1.0;
            }
            double k = static_cast<double>(rings[a].size());
            face_k[a] = k;
            face_reg_denom[a] = 4.0 * k * std::tan(kPi / std::max(k, 3.0));
            face_layers_f[a] = static_cast<double>(face_layers[a]);

            double tgt_a = 0.0;
            if (f_area_targets != nullptr) {
                if (!std::isfinite(f_area_targets[a])) return false;
                tgt_a = f_area_targets[a];
            }
            if (tgt_a > 0.0) {
                face_area_targets[a] = std::max(tgt_a, 1e-15);
            } else {
                double init_a = std::abs(ring_signed_area_idx(rings[a], x0, y0));
                if (init_a > 1e-12) {
                    face_area_targets[a] = std::max(init_a, min_face_areas[a]);
                } else {
                    face_area_targets[a] = std::max(min_face_areas[a], 1e-15);
                }
            }
        }

        e2_u.assign(in_e2_u, in_e2_u + E2);
        e2_v.assign(in_e2_v, in_e2_v + E2);
        e2_target.assign(in_e2_target, in_e2_target + E2);
        for (int32_t i = 0; i < E2; ++i) {
            if (e2_u[i] < 0 || e2_u[i] >= N || e2_v[i] < 0 || e2_v[i] >= N) return false;
        }

        build_shared_and_coh_pairs();
        rebuild_flat_arrays();
        alloc_scratch();
        return true;
    }

    void build_shared_and_coh_pairs() {
        std::vector<std::vector<int32_t>> v2f(N);
        for (int32_t a = 0; a < M; ++a) {
            // Ensure unique vertex membership per face when building shared counts
            std::vector<int32_t> uniq = rings[a];
            std::sort(uniq.begin(), uniq.end());
            uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
            for (int32_t v : uniq) {
                v2f[v].push_back(a);
            }
        }

        shared_adj.assign(M, {});
        coh_ia.clear();
        coh_ib.clear();
        coh_w.clear();

        std::vector<int32_t> cnt(M, 0);
        std::vector<int32_t> touched;
        for (int32_t a = 0; a < M; ++a) {
            touched.clear();
            for (int32_t v : rings[a]) {
                for (int32_t b : v2f[v]) {
                    if (b <= a) continue;
                    if (cnt[b] == 0) touched.push_back(b);
                    cnt[b] += 1;
                }
            }
            std::sort(touched.begin(), touched.end());
            shared_adj[a] = touched;
            for (int32_t b : touched) {
                int32_t dz = std::abs(face_layers[a] - face_layers[b]);
                if (dz > 0) {
                    coh_ia.push_back(a);
                    coh_ib.push_back(b);
                    double w = (static_cast<double>(cnt[b]) / std::sqrt(face_k[a] * face_k[b])) *
                               (1.0 + 0.15 * static_cast<double>(dz));
                    coh_w.push_back(w);
                }
                cnt[b] = 0;
            }
        }
    }

    void rebuild_flat_arrays() {
        size_t total_pts = 0;
        for (int32_t a = 0; a < M; ++a) total_pts += rings[a].size();
        pt_edge.clear(); pt_edge.reserve(total_pts);
        pt_vert.clear(); pt_vert.reserve(total_pts);
        pt_prev.clear(); pt_prev.reserve(total_pts);
        pt_next.clear(); pt_next.reserve(total_pts);
        for (int32_t a = 0; a < M; ++a) {
            const auto& r = rings[a];
            const size_t k = r.size();
            for (size_t i = 0; i < k; ++i) {
                pt_edge.push_back(a);
                pt_vert.push_back(r[i]);
                pt_prev.push_back(r[(i + k - 1) % k]);
                pt_next.push_back(r[(i + 1) % k]);
            }
        }
    }

    void alloc_scratch() {
        bxmin.resize(M); bymin.resize(M); bxmax.resize(M); bymax.resize(M);
        pxmin.resize(M); pymin.resize(M); pxmax.resize(M); pymax.resize(M);
        sa_cur.resize(M); abs_area_cur.resize(M); cx_cur.resize(M); cy_cur.resize(M);
        lse_min.resize(static_cast<size_t>(M) * 8);
        lse_max.resize(static_cast<size_t>(M) * 8);
        lse_slow.resize(static_cast<size_t>(M) * 8);
        lse_shigh.resize(static_cast<size_t>(M) * 8);
        lse_slow0.resize(static_cast<size_t>(M) * 8);
        lse_shigh0.resize(static_cast<size_t>(M) * 8);
        lse_sl.resize(static_cast<size_t>(M) * 8);
        lse_sh.resize(static_cast<size_t>(M) * 8);
        lse_low_g.resize(static_cast<size_t>(M) * 8);
        lse_high_g.resize(static_cast<size_t>(M) * 8);
        lse_wl_raw.resize(pt_vert.size() * 8);
        lse_wh_raw.resize(pt_vert.size() * 8);
        proj_coords_x.resize(N); proj_coords_y.resize(N);
        g_proj_x.resize(N); g_proj_y.resize(N);
        face_g_x.resize(M); face_g_y.resize(M);
        face_member_stamp.assign(N, 0);
        shared_face_stamp.assign(M, 0);
        pen_v_deg_buf.assign(N, 0);
    }

    double compute_span(const std::vector<double>& x, const std::vector<double>& y) const {
        if (N <= 1) return 1.0;
        double xmin = x[0], xmax = x[0], ymin = y[0], ymax = y[0];
        for (int32_t i = 1; i < N; ++i) {
            if (x[i] < xmin) xmin = x[i];
            if (x[i] > xmax) xmax = x[i];
            if (y[i] < ymin) ymin = y[i];
            if (y[i] > ymax) ymax = y[i];
        }
        return std::max({xmax - xmin, ymax - ymin, 1e-12});
    }

    void update_ref_sa_signs(const std::vector<double>& x, const std::vector<double>& y) {
        ref_sa_signs.resize(M);
        for (int32_t a = 0; a < M; ++a) {
            double sa = ring_signed_area_idx(rings[a], x, y);
            ref_sa_signs[a] = (sa >= 0.0) ? 1.0 : -1.0;
        }
    }

    // Strict check: returns indices of invalid / flipped / self-crossing / pinched faces
    void find_invalid_faces(
        const std::vector<double>& x,
        const std::vector<double>& y,
        double min_area,
        bool check_ref_sign,
        std::vector<int32_t>& out_bad
    ) {
        out_bad.clear();
        for (int32_t a = 0; a < M; ++a) {
            const auto& r = rings[a];
            tmp_pts.resize(r.size());
            for (size_t i = 0; i < r.size(); ++i) {
                tmp_pts[i] = {x[r[i]], y[r[i]]};
            }
            double rsign = check_ref_sign ? ref_sa_signs[a] : 0.0;
            if (!is_ring_valid_and_simple(tmp_pts, rsign, min_area)) {
                out_bad.push_back(a);
            }
        }
    }

    void compute_lse_bounds(const std::vector<double>& cx, const std::vector<double>& cy, double tau, bool store_weights = true) {
        for (int32_t a = 0; a < M; ++a) {
            size_t base = static_cast<size_t>(a) * 8;
            for (int ax = 0; ax < 8; ++ax) {
                lse_min[base + ax] = std::numeric_limits<double>::infinity();
                lse_max[base + ax] = -std::numeric_limits<double>::infinity();
                lse_sl[base + ax] = 0.0;
                lse_sh[base + ax] = 0.0;
            }
        }
        const size_t n_inc = pt_vert.size();
        for (size_t p = 0; p < n_inc; ++p) {
            int32_t a = pt_edge[p];
            int32_t v = pt_vert[p];
            double vx = cx[v], vy = cy[v];
            size_t base = static_cast<size_t>(a) * 8;
            for (int ax = 0; ax < 8; ++ax) {
                double pr = vx * kLseAxesX[ax] + vy * kLseAxesY[ax];
                if (pr < lse_min[base + ax]) lse_min[base + ax] = pr;
                if (pr > lse_max[base + ax]) lse_max[base + ax] = pr;
            }
        }
        double inv_tau = 1.0 / tau;
        if (store_weights) {
            for (size_t p = 0; p < n_inc; ++p) {
                int32_t a = pt_edge[p];
                int32_t v = pt_vert[p];
                double vx = cx[v], vy = cy[v];
                size_t fbase = static_cast<size_t>(a) * 8;
                size_t pbase = p * 8;
                for (int ax = 0; ax < 8; ++ax) {
                    double pr = vx * kLseAxesX[ax] + vy * kLseAxesY[ax];
                    double wl = fast_exp_neg((lse_min[fbase + ax] - pr) * inv_tau);
                    double wh = fast_exp_neg((pr - lse_max[fbase + ax]) * inv_tau);
                    lse_wl_raw[pbase + ax] = wl;
                    lse_wh_raw[pbase + ax] = wh;
                    lse_sl[fbase + ax] += wl;
                    lse_sh[fbase + ax] += wh;
                }
            }
        } else {
            for (size_t p = 0; p < n_inc; ++p) {
                int32_t a = pt_edge[p];
                int32_t v = pt_vert[p];
                double vx = cx[v], vy = cy[v];
                size_t fbase = static_cast<size_t>(a) * 8;
                for (int ax = 0; ax < 8; ++ax) {
                    double pr = vx * kLseAxesX[ax] + vy * kLseAxesY[ax];
                    lse_sl[fbase + ax] += fast_exp_neg((lse_min[fbase + ax] - pr) * inv_tau);
                    lse_sh[fbase + ax] += fast_exp_neg((pr - lse_max[fbase + ax]) * inv_tau);
                }
            }
        }
        for (int32_t a = 0; a < M; ++a) {
            size_t base = static_cast<size_t>(a) * 8;
            for (int ax = 0; ax < 8; ++ax) {
                double sl = std::max(lse_sl[base + ax], 1e-18);
                double sh = std::max(lse_sh[base + ax], 1e-18);
                lse_slow0[base + ax] = lse_min[base + ax] - tau * std::log(sl);
                lse_shigh0[base + ax] = lse_max[base + ax] + tau * std::log(sh);
            }
        }
    }

    // O(m) Spatial-hash refresh of E_sep, E_{FI+P}, and E_{proj,4dir} active sets
    void refresh_active_constraints(
        const std::vector<double>& x,
        const std::vector<double>& y,
        const std::vector<double>& sa_all,
        double sep_margin,
        double pen_margin,
        double proj_margin,
        double sep_tau = 0.0,
        double prune_pad = -1.0
    ) {
        active.sep_ia.clear(); active.sep_ib.clear();
        active.sep_req.clear(); active.sep_w.clear(); active.sep_is_shared.clear();
        active.pen_face.clear(); active.pen_v.clear();
        active.pen_ua.clear(); active.pen_ub.clear();
        active.pen_w.clear(); active.pen_sign.clear(); active.pen_init_inside.clear();
        for (int d = 0; d < 4; ++d) {
            active.proj_ia[d].clear();
            active.proj_ib[d].clear();
        }
        if (M == 0) return;

        double global_span = compute_span(x, y);
        double area_tol = rel_area_tolerance(global_span);

        std::vector<double> face_extents;
        face_extents.reserve(M);
        std::vector<std::vector<Pt>> face_pts(M);
        std::vector<std::vector<Tri>> face_tris(M);
        std::vector<uint8_t> face_tris_ok(M, 0);
        std::vector<double> fx0(M), fy0(M), fx1(M), fy1(M);

        for (int32_t a = 0; a < M; ++a) {
            const auto& r = rings[a];
            const size_t k = r.size();
            face_pts[a].resize(k);
            double xlo = x[r[0]], xhi = xlo, ylo = y[r[0]], yhi = ylo;
            for (size_t i = 0; i < k; ++i) {
                double px = x[r[i]], py = y[r[i]];
                face_pts[a][i] = {px, py};
                if (px < xlo) xlo = px;
                if (px > xhi) xhi = px;
                if (py < ylo) ylo = py;
                if (py > yhi) yhi = py;
            }
            fx0[a] = xlo; fy0[a] = ylo; fx1[a] = xhi; fy1[a] = yhi;
            bxmin[a] = xlo - sep_margin; bymin[a] = ylo - sep_margin;
            bxmax[a] = xhi + sep_margin; bymax[a] = yhi + sep_margin;
            pxmin[a] = xlo - pen_margin; pymin[a] = ylo - pen_margin;
            pxmax[a] = xhi + pen_margin; pymax[a] = yhi + pen_margin;
            face_extents.push_back(std::max(xhi - xlo, yhi - ylo));
        }

        // Choose cell size using median face extent + margin for O(m) spatial hashing
        std::vector<double> sorted_ext = face_extents;
        std::nth_element(sorted_ext.begin(), sorted_ext.begin() + M / 2, sorted_ext.end());
        double med_ext = sorted_ext[M / 2];
        double cell_sep = std::max({med_ext + 2.0 * sep_margin, 2.0 * sep_margin, global_span / std::sqrt(std::max(M, 1)), 1e-4});

        std::vector<int32_t> cand_b;
        int32_t sh_stamp = 1;
        std::fill(shared_face_stamp.begin(), shared_face_stamp.end(), 0);

        // 1. E_sep pairs: 0-shared (all layers) + same-layer shared (only when area > area_tol)
        if (M >= 2) {
            bool do_prune_sep = (prune_pad >= 0.0 && sep_tau > 0.0);
            if (do_prune_sep) {
                compute_lse_bounds(x, y, sep_tau, false);
            }
            double sep_cutoff = sep_margin + prune_pad;
            grid_faces.build_boxes(M, bxmin, bymin, bxmax, bymax, cell_sep);
            for (int32_t a = 0; a < M; ++a) {
                sh_stamp++;
                if (sh_stamp >= 2000000000) {
                    std::fill(shared_face_stamp.begin(), shared_face_stamp.end(), 0);
                    sh_stamp = 1;
                }
                for (int32_t sb : shared_adj[a]) shared_face_stamp[sb] = sh_stamp;

                grid_faces.query_box_pairs_above(a, M, bxmin, bymin, bxmax, bymax, cand_b);
                size_t ba = static_cast<size_t>(a) * 8;
                for (int32_t b : cand_b) {
                    bool is_shared = (shared_face_stamp[b] == sh_stamp);
                    bool same_layer = (face_layers[a] == face_layers[b]);
                    if (!is_shared) {
                        if (do_prune_sep) {
                            size_t bb = static_cast<size_t>(b) * 8;
                            double best_gap = -std::numeric_limits<double>::infinity();
                            for (int ax = 0; ax < 8; ++ax) {
                                double gp = lse_slow0[bb + ax] - lse_shigh0[ba + ax];
                                double gn = lse_slow0[ba + ax] - lse_shigh0[bb + ax];
                                double g = (gp > gn) ? gp : gn;
                                if (g > best_gap) best_gap = g;
                                if (best_gap >= sep_cutoff) break;
                            }
                            if (best_gap >= sep_cutoff) continue;
                        }
                        active.sep_ia.push_back(a);
                        active.sep_ib.push_back(b);
                        active.sep_req.push_back(sep_margin);
                        active.sep_w.push_back(1.15);
                        active.sep_is_shared.push_back(0);
                    } else if (same_layer) {
                        // Exact polygon intersection area test (lazy triangulation)
                        if (fx1[a] <= fx0[b] || fx1[b] <= fx0[a] || fy1[a] <= fy0[b] || fy1[b] <= fy0[a]) {
                            continue;
                        }
                        if (!face_tris_ok[a]) {
                            double ar = std::abs(ring_signed_area(face_pts[a]));
                            face_tris_ok[a] = triangulate_simple_ring(face_pts[a], ar, face_tris[a]) ? 1 : 2;
                        }
                        if (!face_tris_ok[b]) {
                            double ar = std::abs(ring_signed_area(face_pts[b]));
                            face_tris_ok[b] = triangulate_simple_ring(face_pts[b], ar, face_tris[b]) ? 1 : 2;
                        }
                        bool overlap = false;
                        if (face_tris_ok[a] == 1 && face_tris_ok[b] == 1) {
                            double ov_area = poly_overlap_area_bounded(
                                fx0[a], fy0[a], fx1[a], fy1[a], face_tris[a],
                                fx0[b], fy0[b], fx1[b], fy1[b], face_tris[b],
                                area_tol
                            );
                            overlap = (ov_area > area_tol);
                        } else {
                            // Fallback conservative check if triangulation failed on near-degenerate face
                            overlap = true;
                        }
                        if (overlap) {
                            active.sep_ia.push_back(a);
                            active.sep_ib.push_back(b);
                            active.sep_req.push_back(0.0);
                            active.sep_w.push_back(1.35);
                            active.sep_is_shared.push_back(1);
                        }
                    }
                }
            }
        }

        // 2. Uncapped Pre-Intrusion Margin Barrier E_{FI+P} via O(N) point spatial hash
        if (N > 0) {
            double cell_pen = std::max({med_ext + 2.0 * pen_margin, 2.0 * pen_margin, global_span / std::sqrt(std::max(N, 1)), 1e-4});
            grid_pts.build_points(N, x, y, cell_pen);
            std::vector<int32_t> cand_pts;
            int32_t m_stamp = 1;
            std::fill(face_member_stamp.begin(), face_member_stamp.end(), 0);

            for (int32_t a = 0; a < M; ++a) {
                m_stamp++;
                if (m_stamp >= 2000000000) {
                    std::fill(face_member_stamp.begin(), face_member_stamp.end(), 0);
                    m_stamp = 1;
                }
                const auto& r = rings[a];
                for (int32_t v : r) face_member_stamp[v] = m_stamp;

                grid_pts.query_points_in_box(pxmin[a], pymin[a], pxmax[a], pymax[a], N, x, y, cand_pts);
                if (cand_pts.empty()) continue;

                const auto& fpts = face_pts[a];
                const size_t k = fpts.size();
                double sa_sign = (sa_cur[a] >= 0.0) ? 1.0 : -1.0;
                int32_t z_f = face_layers[a];

                for (int32_t vi : cand_pts) {
                    if (face_member_stamp[vi] == m_stamp) continue;

                    Pt pv{x[vi], y[vi]};
                    double best_d2 = std::numeric_limits<double>::infinity();
                    size_t best_e = 0;
                    for (size_t e = 0; e < k; ++e) {
                        double d2 = point_segment_dist_sq(pv, fpts[e], fpts[(e + 1) % k]);
                        if (d2 < best_d2) {
                            best_d2 = d2;
                            best_e = e;
                        }
                    }
                    double min_dist = std::sqrt(best_d2);
                    bool inside = (best_d2 <= 1e-24) || point_in_ring_ray(pv, fpts, fx0[a], fy0[a], fx1[a], fy1[a]);
                    if (!inside && min_dist >= pen_margin) continue;

                    bool is_3d = (node_z_lo[vi] <= z_f && z_f <= node_z_hi[vi]);
                    double wp = is_3d ? params.fi_pillar_boost : 1.0;

                    active.pen_face.push_back(a);
                    active.pen_v.push_back(vi);
                    active.pen_ua.push_back(r[best_e]);
                    active.pen_ub.push_back(r[(best_e + 1) % k]);
                    active.pen_w.push_back(wp);
                    active.pen_sign.push_back(sa_sign);
                    active.pen_init_inside.push_back(inside ? 1 : 0);
                }
            }
        }

        // 3. 4-direction oblique projection candidate 0-shared pairs (45, 225, 135, 315 deg)
        if (M >= 2 && params.w_proj > 0.0) {
            double pad = proj_margin;
            bool do_prune_proj = (prune_pad >= 0.0);
            double proj_tau = std::max(0.30 * proj_margin, 1e-4);
            double proj_cutoff = proj_margin + prune_pad;
            std::vector<double> base_x0(M), base_y0(M), base_x1(M), base_y1(M);
            for (int mat_idx = 0; mat_idx < 2; ++mat_idx) {
                const auto& mat = (mat_idx == 0) ? kProjMat45 : kProjMat135;
                for (int32_t i = 0; i < N; ++i) {
                    proj_coords_x[i] = mat[0][0] * x[i] + mat[0][1] * y[i];
                    proj_coords_y[i] = mat[1][0] * x[i] + mat[1][1] * y[i];
                }
                if (do_prune_proj) {
                    compute_lse_bounds(proj_coords_x, proj_coords_y, proj_tau, false);
                }
                for (int32_t a = 0; a < M; ++a) {
                    const auto& r = rings[a];
                    double xlo = proj_coords_x[r[0]], xhi = xlo, ylo = proj_coords_y[r[0]], yhi = ylo;
                    for (size_t i = 1; i < r.size(); ++i) {
                        double px = proj_coords_x[r[i]], py = proj_coords_y[r[i]];
                        if (px < xlo) xlo = px;
                        if (px > xhi) xhi = px;
                        if (py < ylo) ylo = py;
                        if (py > yhi) yhi = py;
                    }
                    base_x0[a] = xlo; base_y0[a] = ylo; base_x1[a] = xhi; base_y1[a] = yhi;
                }
                for (int s_idx = 0; s_idx < 2; ++s_idx) {
                    int dir_id = mat_idx * 2 + s_idx;
                    double sgn = (s_idx == 0) ? 1.0 : -1.0;
                    for (int32_t a = 0; a < M; ++a) {
                        double sh = sgn * face_layers_f[a] * kProjZStepNorm;
                        bxmin[a] = base_x0[a] - pad;
                        bxmax[a] = base_x1[a] + pad;
                        bymin[a] = base_y0[a] + sh - pad;
                        bymax[a] = base_y1[a] + sh + pad;
                        if (do_prune_proj) {
                            size_t base = static_cast<size_t>(a) * 8;
                            for (int ax = 0; ax < 8; ++ax) {
                                double sp = sh * kLseAxesY[ax];
                                lse_slow[base + ax] = lse_slow0[base + ax] + sp;
                                lse_shigh[base + ax] = lse_shigh0[base + ax] + sp;
                            }
                        }
                    }
                    grid_faces.build_boxes(M, bxmin, bymin, bxmax, bymax, cell_sep);
                    for (int32_t a = 0; a < M; ++a) {
                        sh_stamp++;
                        if (sh_stamp >= 2000000000) {
                            std::fill(shared_face_stamp.begin(), shared_face_stamp.end(), 0);
                            sh_stamp = 1;
                        }
                        for (int32_t sb : shared_adj[a]) shared_face_stamp[sb] = sh_stamp;
                        grid_faces.query_box_pairs_above(a, M, bxmin, bymin, bxmax, bymax, cand_b);
                        size_t ba = static_cast<size_t>(a) * 8;
                        for (int32_t b : cand_b) {
                            if (shared_face_stamp[b] == sh_stamp) continue;
                            if (do_prune_proj) {
                                size_t bb = static_cast<size_t>(b) * 8;
                                double best_gap = -std::numeric_limits<double>::infinity();
                                for (int ax = 0; ax < 8; ++ax) {
                                    double gp = lse_slow[bb + ax] - lse_shigh[ba + ax];
                                    double gn = lse_slow[ba + ax] - lse_shigh[bb + ax];
                                    double g = (gp > gn) ? gp : gn;
                                    if (g > best_gap) best_gap = g;
                                    if (best_gap >= proj_cutoff) break;
                                }
                                if (best_gap >= proj_cutoff) continue;
                            }
                            active.proj_ia[dir_id].push_back(a);
                            active.proj_ib[dir_id].push_back(b);
                        }
                    }
                }
            }
        }
    }

    double eval_shape_energy_and_grad(
        const std::vector<double>& x,
        const std::vector<double>& y,
        bool compute_grad,
        std::vector<double>& gx,
        std::vector<double>& gy
    ) {
        if (M == 0) return 0.0;
        std::fill(sa_cur.begin(), sa_cur.end(), 0.0);
        std::fill(cx_cur.begin(), cx_cur.end(), 0.0);
        std::fill(cy_cur.begin(), cy_cur.end(), 0.0);

        double e_pr = 0.0, e_pa = 0.0, e_floor = 0.0, e_conv = 0.0;
        constexpr double kEpsA2 = 1e-22;

        for (int32_t a = 0; a < M; ++a) {
            const auto& r = rings[a];
            const size_t k = r.size();
            double sa = 0.0, perim = 0.0, sum_len2 = 0.0, cx = 0.0, cy = 0.0;
            for (size_t i = 0; i < k; ++i) {
                int32_t u = r[i];
                int32_t v = r[(i + 1) % k];
                double px = x[u], py = y[u], qx = x[v], qy = y[v];
                sa += px * qy - py * qx;
                cx += px;
                cy += py;
                double dx = px - qx, dy = py - qy;
                double l2 = dx * dx + dy * dy;
                sum_len2 += l2;
                perim += std::sqrt(l2 + kEpsA2);
            }
            sa *= 0.5;
            sa_cur[a] = sa;
            double abs_area = std::sqrt(sa * sa + kEpsA2);
            abs_area_cur[a] = abs_area;
            double sa_sign = sa / abs_area;
            cx_cur[a] = cx / face_k[a];
            cy_cur[a] = cy / face_k[a];

            double ratio = (perim * perim) / (face_reg_denom[a] * abs_area);
            double u_val = std::max(0.0, ratio - 1.0);
            double denom_u = 1.0 + 0.12 * u_val;
            double sqrt_k = std::sqrt(face_k[a]);
            e_pr += params.w_pr * (u_val + 0.25 * (u_val * u_val) / denom_u) / sqrt_k;
            double dphi_du = (1.0 + 0.25 * (2.0 * u_val + 0.12 * u_val * u_val) / (denom_u * denom_u)) / sqrt_k;

            double safe_p2 = std::max(perim * perim, 1e-18);
            e_pa += params.w_pa * std::max(0.0, (face_k[a] * sum_len2) / safe_p2 - 1.0);

            double min_a = std::max(min_face_areas[a], 1e-15);
            double deficit_a = std::max(0.0, 1.0 - abs_area / min_a);
            e_floor += params.w_area_floor * deficit_a * deficit_a;

            if (compute_grad) {
                double g_perim = params.w_pr * dphi_du * (2.0 * ratio / std::max(perim, 1e-12));
                double g_abs_area = -params.w_pr * dphi_du * (ratio / abs_area) -
                                    2.0 * params.w_area_floor * deficit_a / min_a;
                double mean_l2_over_p = sum_len2 / std::max(perim, 1e-12);
                double pa_coeff = params.w_pa * (2.0 * face_k[a] / safe_p2);
                double ga_coeff = 0.5 * g_abs_area * sa_sign;

                for (size_t i = 0; i < k; ++i) {
                    int32_t u = r[i];
                    int32_t vn = r[(i + 1) % k];
                    int32_t vp = r[(i + k - 1) % k];
                    double dx = x[u] - x[vn], dy = y[u] - y[vn];
                    double seg_len = std::sqrt(dx * dx + dy * dy + kEpsA2);
                    double dl_tot = g_perim + pa_coeff * (seg_len - mean_l2_over_p);
                    double fx = (dl_tot / seg_len) * dx;
                    double fy = (dl_tot / seg_len) * dy;
                    gx[u] += fx; gy[u] += fy;
                    gx[vn] -= fx; gy[vn] -= fy;

                    gx[u] += ga_coeff * (y[vn] - y[vp]);
                    gy[u] += ga_coeff * (x[vp] - x[vn]);
                }
            }

            if (params.w_conv > 0.0 && k >= 4) {
                tmp_pts.resize(k);
                for (size_t i = 0; i < k; ++i) tmp_pts[i] = {x[r[i]], y[r[i]]};
                compute_hull_indices(tmp_pts, tmp_hull);
                if (tmp_hull.size() < k && tmp_hull.size() >= 3) {
                    double h_sa = 0.0;
                    const size_t hk = tmp_hull.size();
                    for (size_t i = 0; i < hk; ++i) {
                        const Pt& hp0 = tmp_pts[tmp_hull[i]];
                        const Pt& hp1 = tmp_pts[tmp_hull[(i + 1) % hk]];
                        h_sa += hp0.x * hp1.y - hp0.y * hp1.x;
                    }
                    h_sa *= 0.5;
                    double h_area = std::abs(h_sa);
                    if (h_area > 1e-15) {
                        double d_hull = std::max(0.0, 1.0 - abs_area / h_area);
                        if (d_hull > 1e-9) {
                            e_conv += params.w_conv * (d_hull + 0.5 * d_hull * d_hull);
                            if (compute_grad) {
                                double mult = params.w_conv * (1.0 + d_hull);
                                double da_f = -mult / h_area;
                                double dh_a = mult * abs_area / (h_area * h_area);
                                double coeff_f = 0.5 * da_f * sa_sign;
                                for (size_t i = 0; i < k; ++i) {
                                    int32_t u = r[i];
                                    int32_t vn = r[(i + 1) % k];
                                    int32_t vp = r[(i + k - 1) % k];
                                    gx[u] += coeff_f * (y[vn] - y[vp]);
                                    gy[u] += coeff_f * (x[vp] - x[vn]);
                                }
                                double s_h = (h_sa >= 0.0) ? 1.0 : -1.0;
                                double coeff_h = 0.5 * dh_a * s_h;
                                for (size_t i = 0; i < hk; ++i) {
                                    int32_t ug = r[tmp_hull[i]];
                                    int32_t vn = r[tmp_hull[(i + 1) % hk]];
                                    int32_t vp = r[tmp_hull[(i + hk - 1) % hk]];
                                    gx[ug] += coeff_h * (y[vn] - y[vp]);
                                    gy[ug] += coeff_h * (x[vp] - x[vn]);
                                }
                            }
                        }
                    }
                }
            }
        }
        return e_pr + e_pa + e_conv + e_floor;
    }

    // Two-stage area preservation:
    //   (1) Symmetric log-area preservation: 0.5 * w_area_log * sum_e (log(A_e / A_e*))^2
    //   (2) Strict one-sided minimum visible area log-squared barrier when A_e < area_barrier_frac * A_e*
    // Uses smooth magnitude A_e = sqrt(S_e^2 + 1e-22) already computed in sa_cur / abs_area_cur,
    // ensuring exact analytical gradients for both CCW (S_e > 0) and CW (S_e < 0) rings and safety near 0.
    void eval_area_preservation_energy_and_grad(
        const std::vector<double>& x,
        const std::vector<double>& y,
        bool compute_grad,
        std::vector<double>& gx,
        std::vector<double>& gy,
        double& out_e_area_log,
        double& out_e_area_barrier
    ) const {
        out_e_area_log = 0.0;
        out_e_area_barrier = 0.0;
        const bool do_log = (params.w_area_log > 0.0);
        const bool do_bar = (params.w_area_barrier > 0.0 && params.area_barrier_frac > 0.0);
        if (M == 0 || (!do_log && !do_bar)) return;

        for (int32_t a = 0; a < M; ++a) {
            const double sa = sa_cur[a];
            const double abs_area = abs_area_cur[a]; // sqrt(sa^2 + 1e-22) >= 1e-11
            const double target = face_area_targets[a]; // >= 1e-15
            double g_abs_area = 0.0;

            if (do_log) {
                const double log_r = std::log(abs_area / target);
                out_e_area_log += 0.5 * params.w_area_log * log_r * log_r;
                if (compute_grad) {
                    g_abs_area += params.w_area_log * (log_r / abs_area);
                }
            }

            if (do_bar) {
                const double a_min = std::max(params.area_barrier_frac * target, 1e-15);
                if (abs_area < a_min) {
                    const double deficit_log = std::log(a_min / abs_area);
                    out_e_area_barrier += 0.5 * params.w_area_barrier * deficit_log * deficit_log;
                    if (compute_grad) {
                        g_abs_area -= params.w_area_barrier * (deficit_log / abs_area);
                    }
                }
            }

            if (compute_grad && g_abs_area != 0.0) {
                const double sa_sign = sa / abs_area;
                const double ga_coeff = 0.5 * g_abs_area * sa_sign;
                const auto& r = rings[a];
                const size_t k = r.size();
                for (size_t i = 0; i < k; ++i) {
                    int32_t u = r[i];
                    int32_t vn = r[(i + 1) % k];
                    int32_t vp = r[(i + k - 1) % k];
                    gx[u] += ga_coeff * (y[vn] - y[vp]);
                    gy[u] += ga_coeff * (x[vp] - x[vn]);
                }
            }
        }
    }

    double eval_lse_separation(
        const std::vector<double>& cx,
        const std::vector<double>& cy,
        const std::vector<int32_t>& ia,
        const std::vector<int32_t>& ib,
        const double* req_sep,
        double fixed_req,
        const double* pair_w,
        double fixed_pw,
        const uint8_t* is_shared,
        double tau,
        double weight,
        double norm_scale,
        double face_z_shift_sgn,
        bool use_z_shift,
        bool compute_grad,
        std::vector<double>& gx,
        std::vector<double>& gy,
        double hot_pad = -1.0
    ) {
        const size_t npairs = ia.size();
        if (npairs == 0 || M == 0 || weight <= 0.0) return 0.0;

        for (int32_t a = 0; a < M; ++a) {
            for (int ax = 0; ax < 8; ++ax) {
                lse_min[static_cast<size_t>(a) * 8 + ax] = std::numeric_limits<double>::infinity();
                lse_max[static_cast<size_t>(a) * 8 + ax] = -std::numeric_limits<double>::infinity();
                lse_sl[static_cast<size_t>(a) * 8 + ax] = 0.0;
                lse_sh[static_cast<size_t>(a) * 8 + ax] = 0.0;
            }
        }

        const size_t n_inc = pt_vert.size();
        for (size_t p = 0; p < n_inc; ++p) {
            int32_t a = pt_edge[p];
            int32_t v = pt_vert[p];
            double vx = cx[v], vy = cy[v];
            size_t base = static_cast<size_t>(a) * 8;
            for (int ax = 0; ax < 8; ++ax) {
                double pr = vx * kLseAxesX[ax] + vy * kLseAxesY[ax];
                if (pr < lse_min[base + ax]) lse_min[base + ax] = pr;
                if (pr > lse_max[base + ax]) lse_max[base + ax] = pr;
            }
        }

        double inv_tau = 1.0 / tau;
        if (compute_grad) {
            for (size_t p = 0; p < n_inc; ++p) {
                int32_t a = pt_edge[p];
                int32_t v = pt_vert[p];
                double vx = cx[v], vy = cy[v];
                size_t fbase = static_cast<size_t>(a) * 8;
                size_t pbase = p * 8;
                for (int ax = 0; ax < 8; ++ax) {
                    double pr = vx * kLseAxesX[ax] + vy * kLseAxesY[ax];
                    double wl = fast_exp_neg((lse_min[fbase + ax] - pr) * inv_tau);
                    double wh = fast_exp_neg((pr - lse_max[fbase + ax]) * inv_tau);
                    lse_wl_raw[pbase + ax] = wl;
                    lse_wh_raw[pbase + ax] = wh;
                    lse_sl[fbase + ax] += wl;
                    lse_sh[fbase + ax] += wh;
                }
            }
        } else {
            for (size_t p = 0; p < n_inc; ++p) {
                int32_t a = pt_edge[p];
                int32_t v = pt_vert[p];
                double vx = cx[v], vy = cy[v];
                size_t fbase = static_cast<size_t>(a) * 8;
                for (int ax = 0; ax < 8; ++ax) {
                    double pr = vx * kLseAxesX[ax] + vy * kLseAxesY[ax];
                    lse_sl[fbase + ax] += fast_exp_neg((lse_min[fbase + ax] - pr) * inv_tau);
                    lse_sh[fbase + ax] += fast_exp_neg((pr - lse_max[fbase + ax]) * inv_tau);
                }
            }
        }

        for (int32_t a = 0; a < M; ++a) {
            size_t base = static_cast<size_t>(a) * 8;
            double z_sh = use_z_shift ? (face_z_shift_sgn * face_layers_f[a] * kProjZStepNorm) : 0.0;
            for (int ax = 0; ax < 8; ++ax) {
                double sl = std::max(lse_sl[base + ax], 1e-18);
                double sh = std::max(lse_sh[base + ax], 1e-18);
                double sp = z_sh * kLseAxesY[ax];
                lse_slow[base + ax] = (lse_min[base + ax] - tau * std::log(sl)) + sp;
                lse_shigh[base + ax] = (lse_max[base + ax] + tau * std::log(sh)) + sp;
                lse_min[base + ax] += sp;
                lse_max[base + ax] += sp;
                lse_low_g[base + ax] = 0.0;
                lse_high_g[base + ax] = 0.0;
            }
        }

        double inv_scale = 1.0 / std::max(norm_scale * norm_scale, 1e-12);
        double energy = 0.0;
        bool any_active = false;
        const bool build_hot = (compute_grad && hot_pad >= 0.0);
        const bool use_hot = (!compute_grad && hot_pad >= 0.0);
        if (build_hot) active.hot_sep_idx.clear();
        const size_t n_iter = use_hot ? active.hot_sep_idx.size() : npairs;

        for (size_t idx = 0; idx < n_iter; ++idx) {
            size_t k = use_hot ? static_cast<size_t>(active.hot_sep_idx[idx]) : idx;
            int32_t a = ia[k];
            int32_t b = ib[k];
            const double* sa_l = &lse_min[static_cast<size_t>(a) * 8];
            const double* sb_l = &lse_min[static_cast<size_t>(b) * 8];
            const double* sa_h = &lse_max[static_cast<size_t>(a) * 8];
            const double* sb_h = &lse_max[static_cast<size_t>(b) * 8];
            bool sh_pair = (is_shared != nullptr) && (is_shared[k] != 0);
            if (!sh_pair) {
                sa_l = &lse_slow[static_cast<size_t>(a) * 8];
                sb_l = &lse_slow[static_cast<size_t>(b) * 8];
                sa_h = &lse_shigh[static_cast<size_t>(a) * 8];
                sb_h = &lse_shigh[static_cast<size_t>(b) * 8];
            }
            double req = (req_sep != nullptr) ? req_sep[k] : fixed_req;
            double cut = build_hot ? (req + hot_pad) : req;

            double best_pos = sb_l[0] - sa_h[0];
            double best_neg = sa_l[0] - sb_h[0];
            if (best_pos >= cut || best_neg >= cut) continue;
            bool pruned_ax = false;
            for (int ax = 1; ax < 8; ++ax) {
                double gp = sb_l[ax] - sa_h[ax];
                double gn = sa_l[ax] - sb_h[ax];
                if (gp >= cut || gn >= cut) { pruned_ax = true; break; }
                best_pos = (gp > best_pos) ? gp : best_pos;
                best_neg = (gn > best_neg) ? gn : best_neg;
            }
            if (pruned_ax) continue;
            double best_gap = (best_pos >= best_neg) ? best_pos : best_neg;
            if (best_gap >= cut) continue;

            if (build_hot) active.hot_sep_idx.push_back(static_cast<int32_t>(k));

            double depth = req - best_gap;
            if (depth <= 0.0) continue;

            any_active = true;
            double pw = (pair_w != nullptr) ? pair_w[k] : fixed_pw;
            energy += weight * inv_scale * pw * depth * depth;
            if (compute_grad) {
                bool use_pos = (best_pos >= best_neg);
                int best_ax = 0;
                if (use_pos) {
                    for (int ax = 0; ax < 8; ++ax) {
                        if (sb_l[ax] - sa_h[ax] == best_pos) { best_ax = ax; break; }
                    }
                } else {
                    for (int ax = 0; ax < 8; ++ax) {
                        if (sa_l[ax] - sb_h[ax] == best_neg) { best_ax = ax; break; }
                    }
                }
                double force = 2.0 * weight * inv_scale * pw * depth;
                int32_t hi_idx = use_pos ? a : b;
                int32_t lo_idx = use_pos ? b : a;
                lse_high_g[static_cast<size_t>(hi_idx) * 8 + best_ax] += force;
                lse_low_g[static_cast<size_t>(lo_idx) * 8 + best_ax] -= force;
            }
        }

        if (!compute_grad || !any_active) return energy;

        for (size_t p = 0; p < n_inc; ++p) {
            int32_t a = pt_edge[p];
            int32_t v = pt_vert[p];
            size_t fbase = static_cast<size_t>(a) * 8;
            size_t pbase = p * 8;
            double acc_x = 0.0, acc_y = 0.0;
            for (int ax = 0; ax < 8; ++ax) {
                double lg = lse_low_g[fbase + ax];
                double hg = lse_high_g[fbase + ax];
                if (lg == 0.0 && hg == 0.0) continue;
                double sl = std::max(lse_sl[fbase + ax], 1e-18);
                double sh = std::max(lse_sh[fbase + ax], 1e-18);
                double scalar = lg * (lse_wl_raw[pbase + ax] / sl) + hg * (lse_wh_raw[pbase + ax] / sh);
                acc_x += scalar * kLseAxesX[ax];
                acc_y += scalar * kLseAxesY[ax];
            }
            gx[v] += acc_x;
            gy[v] += acc_y;
        }
        return energy;
    }

    double eval_lse_proj_dual(
        const std::vector<double>& cx,
        const std::vector<double>& cy,
        int mat_idx,
        double proj_margin,
        double tau,
        double weight,
        double norm_scale,
        bool compute_grad,
        std::vector<double>& gx,
        std::vector<double>& gy,
        double hot_pad = -1.0
    ) {
        int d0 = mat_idx * 2;
        int d1 = mat_idx * 2 + 1;
        if (M == 0 || weight <= 0.0) return 0.0;
        if (active.proj_ia[d0].empty() && active.proj_ia[d1].empty()) return 0.0;

        compute_lse_bounds(cx, cy, tau, compute_grad);
        if (compute_grad) {
            std::fill(lse_low_g.begin(), lse_low_g.end(), 0.0);
            std::fill(lse_high_g.begin(), lse_high_g.end(), 0.0);
        }

        double inv_scale = 1.0 / std::max(norm_scale * norm_scale, 1e-12);
        double total_e = 0.0;
        bool any_active = false;
        const bool build_hot = (compute_grad && hot_pad >= 0.0);
        const bool use_hot = (!compute_grad && hot_pad >= 0.0);
        const double cut = build_hot ? (proj_margin + hot_pad) : proj_margin;

        for (int s_idx = 0; s_idx < 2; ++s_idx) {
            int did = mat_idx * 2 + s_idx;
            const auto& ia = active.proj_ia[did];
            const auto& ib = active.proj_ib[did];
            const size_t npairs = ia.size();
            if (build_hot) active.hot_proj_idx[did].clear();
            const size_t n_iter = use_hot ? active.hot_proj_idx[did].size() : npairs;
            if (n_iter == 0) continue;

            double sgn = (s_idx == 0) ? 1.0 : -1.0;
            for (int32_t a = 0; a < M; ++a) {
                size_t base = static_cast<size_t>(a) * 8;
                double z_sh = sgn * face_layers_f[a] * kProjZStepNorm;
                for (int ax = 0; ax < 8; ++ax) {
                    double sp = z_sh * kLseAxesY[ax];
                    lse_slow[base + ax] = lse_slow0[base + ax] + sp;
                    lse_shigh[base + ax] = lse_shigh0[base + ax] + sp;
                }
            }

            for (size_t idx = 0; idx < n_iter; ++idx) {
                size_t k = use_hot ? static_cast<size_t>(active.hot_proj_idx[did][idx]) : idx;
                int32_t a = ia[k];
                int32_t b = ib[k];
                const double* sa_l = &lse_slow[static_cast<size_t>(a) * 8];
                const double* sb_l = &lse_slow[static_cast<size_t>(b) * 8];
                const double* sa_h = &lse_shigh[static_cast<size_t>(a) * 8];
                const double* sb_h = &lse_shigh[static_cast<size_t>(b) * 8];

                double best_pos = sb_l[0] - sa_h[0];
                double best_neg = sa_l[0] - sb_h[0];
                if (best_pos >= cut || best_neg >= cut) continue;
                bool pruned_ax = false;
                for (int ax = 1; ax < 8; ++ax) {
                    double gp = sb_l[ax] - sa_h[ax];
                    double gn = sa_l[ax] - sb_h[ax];
                    if (gp >= cut || gn >= cut) { pruned_ax = true; break; }
                    best_pos = (gp > best_pos) ? gp : best_pos;
                    best_neg = (gn > best_neg) ? gn : best_neg;
                }
                if (pruned_ax) continue;
                double best_gap = (best_pos >= best_neg) ? best_pos : best_neg;
                if (best_gap >= cut) continue;

                if (build_hot) active.hot_proj_idx[did].push_back(static_cast<int32_t>(k));

                double depth = proj_margin - best_gap;
                if (depth <= 0.0) continue;

                any_active = true;
                total_e += weight * inv_scale * depth * depth;
                if (compute_grad) {
                    bool use_pos = (best_pos >= best_neg);
                    int best_ax = 0;
                    if (use_pos) {
                        for (int ax = 0; ax < 8; ++ax) {
                            if (sb_l[ax] - sa_h[ax] == best_pos) { best_ax = ax; break; }
                        }
                    } else {
                        for (int ax = 0; ax < 8; ++ax) {
                            if (sa_l[ax] - sb_h[ax] == best_neg) { best_ax = ax; break; }
                        }
                    }
                    double force = 2.0 * weight * inv_scale * depth;
                    int32_t hi_idx = use_pos ? a : b;
                    int32_t lo_idx = use_pos ? b : a;
                    lse_high_g[static_cast<size_t>(hi_idx) * 8 + best_ax] += force;
                    lse_low_g[static_cast<size_t>(lo_idx) * 8 + best_ax] -= force;
                }
            }
        }

        if (!compute_grad || !any_active) return total_e;

        const size_t n_inc = pt_vert.size();
        for (size_t p = 0; p < n_inc; ++p) {
            int32_t a = pt_edge[p];
            int32_t v = pt_vert[p];
            size_t fbase = static_cast<size_t>(a) * 8;
            size_t pbase = p * 8;
            double acc_x = 0.0, acc_y = 0.0;
            for (int ax = 0; ax < 8; ++ax) {
                double lg = lse_low_g[fbase + ax];
                double hg = lse_high_g[fbase + ax];
                if (lg == 0.0 && hg == 0.0) continue;
                double sl = std::max(lse_sl[fbase + ax], 1e-18);
                double sh = std::max(lse_sh[fbase + ax], 1e-18);
                double scalar = lg * (lse_wl_raw[pbase + ax] / sl) + hg * (lse_wh_raw[pbase + ax] / sh);
                acc_x += scalar * kLseAxesX[ax];
                acc_y += scalar * kLseAxesY[ax];
            }
            gx[v] += acc_x;
            gy[v] += acc_y;
        }
        return total_e;
    }

    EnergyBreakdown eval_total_xy(
        const std::vector<double>& x,
        const std::vector<double>& y,
        double sep_tau,
        double pen_margin,
        double proj_margin,
        bool compute_grad,
        std::vector<double>& gx,
        std::vector<double>& gy,
        double hot_pad = -1.0
    ) {
        EnergyBreakdown eb{};
        if (compute_grad) {
            std::fill(gx.begin(), gx.end(), 0.0);
            std::fill(gy.begin(), gy.end(), 0.0);
        }

        // 1. E_shape
        eb.e_shape = eval_shape_energy_and_grad(x, y, compute_grad, gx, gy);

        // 1b. E_area (v3 symmetric log-area preservation + minimum visible area barrier)
        if (params.w_area_log > 0.0 || (params.w_area_barrier > 0.0 && params.area_barrier_frac > 0.0)) {
            eval_area_preservation_energy_and_grad(x, y, compute_grad, gx, gy, eb.e_area_log, eb.e_area_barrier);
        }

        // 2. E_sep
        eb.e_sep = eval_lse_separation(
            x, y, active.sep_ia, active.sep_ib,
            active.sep_req.data(), 0.0, active.sep_w.data(), 0.0, active.sep_is_shared.data(),
            sep_tau, params.w_sep, params.med_edge_ref, 0.0, false,
            compute_grad, gx, gy, hot_pad
        );

        // 3. E_{FI+P}
        const size_t n_pen = active.pen_v.size();
        if (n_pen > 0 && params.w_fi > 0.0) {
            std::fill(pen_v_deg_buf.begin(), pen_v_deg_buf.end(), 0);
            pen_rows_buf.resize(n_pen);
            auto& rows = pen_rows_buf;
            for (size_t i = 0; i < n_pen; ++i) {
                int32_t ua = active.pen_ua[i];
                int32_t ub = active.pen_ub[i];
                int32_t v = active.pen_v[i];
                double abx = x[ub] - x[ua], aby = y[ub] - y[ua];
                double ab_len2 = std::max(abx * abx + aby * aby, 1e-18);
                double apx = x[v] - x[ua], apy = y[v] - y[ua];
                double t_edge = std::clamp((apx * abx + apy * aby) / ab_len2, 0.0, 1.0);
                double dx = x[v] - (x[ua] + t_edge * abx);
                double dy = y[v] - (y[ua] + t_edge * aby);
                double dist = std::sqrt(dx * dx + dy * dy);

                double elen = std::sqrt(ab_len2);
                double sgn = active.pen_sign[i];
                double nx = sgn * (aby / elen);
                double ny = -sgn * (abx / elen);
                double dot_n = dx * nx + dy * ny;
                bool interior_t = (t_edge > 0.01 && t_edge < 0.99);
                bool is_inside = interior_t ? (dot_n <= 0.0) : ((active.pen_init_inside[i] != 0) && dot_n <= 0.0);
                double signed_delta = is_inside ? -dist : dist;
                double viol = std::max(0.0, pen_margin - signed_delta);
                rows[i].viol = viol;
                rows[i].t_edge = t_edge;
                rows[i].active = (viol > 0.0);
                if (viol > 0.0) {
                    pen_v_deg_buf[v] += 1;
                    if (compute_grad) {
                        double ux, uy;
                        if (dist > 1e-10) {
                            double dir = is_inside ? -1.0 : 1.0;
                            ux = dir * (dx / dist);
                            uy = dir * (dy / dist);
                        } else {
                            ux = nx;
                            uy = ny;
                        }
                        if (ux * nx + uy * ny < -0.5) {
                            ux = nx;
                            uy = ny;
                        }
                        rows[i].ux = ux;
                        rows[i].uy = uy;
                    }
                }
            }

            double inv_p2 = 1.0 / std::max(pen_margin * pen_margin, 1e-12);
            for (size_t i = 0; i < n_pen; ++i) {
                if (!rows[i].active) continue;
                int32_t v = active.pen_v[i];
                double v_damp = 1.0 / std::sqrt(std::max(static_cast<double>(pen_v_deg_buf[v]), 1.0));
                double w_eff = params.w_fi * inv_p2 * active.pen_w[i] * v_damp;
                double viol = rows[i].viol;
                eb.e_fi += 0.5 * w_eff * viol * viol;
                if (compute_grad) {
                    double mag = w_eff * viol;
                    double fx = mag * rows[i].ux;
                    double fy = mag * rows[i].uy;
                    int32_t ua = active.pen_ua[i];
                    int32_t ub = active.pen_ub[i];
                    double t = rows[i].t_edge;
                    gx[v] -= fx; gy[v] -= fy;
                    gx[ua] += fx * (1.0 - t); gy[ua] += fy * (1.0 - t);
                    gx[ub] += fx * t; gy[ub] += fy * t;
                }
            }
        }

        // 4. E_coh
        if (params.w_coh > 0.0 && !coh_ia.empty() && M > 0) {
            double inv_c2 = 1.0 / std::max(params.med_edge_ref * params.med_edge_ref, 1e-12);
            if (compute_grad) {
                std::fill(face_g_x.begin(), face_g_x.end(), 0.0);
                std::fill(face_g_y.begin(), face_g_y.end(), 0.0);
            }
            for (size_t i = 0; i < coh_ia.size(); ++i) {
                int32_t a = coh_ia[i], b = coh_ib[i];
                double dx = cx_cur[b] - cx_cur[a];
                double dy = cy_cur[b] - cy_cur[a];
                double w = coh_w[i];
                eb.e_coh += 0.5 * params.w_coh * inv_c2 * w * (dx * dx + dy * dy);
                if (compute_grad) {
                    double fcx = params.w_coh * inv_c2 * w * dx;
                    double fcy = params.w_coh * inv_c2 * w * dy;
                    face_g_x[a] -= fcx / face_k[a];
                    face_g_y[a] -= fcy / face_k[a];
                    face_g_x[b] += fcx / face_k[b];
                    face_g_y[b] += fcy / face_k[b];
                }
            }
            if (compute_grad) {
                for (size_t p = 0; p < pt_vert.size(); ++p) {
                    int32_t a = pt_edge[p];
                    int32_t v = pt_vert[p];
                    gx[v] += face_g_x[a];
                    gy[v] += face_g_y[a];
                }
            }
        }

        // 5. E_{proj,4dir}
        if (params.w_proj > 0.0 && M >= 2) {
            double proj_w_dir = 0.25 * params.w_proj;
            double proj_tau = std::max(0.30 * proj_margin, 1e-4);
            for (int mat_idx = 0; mat_idx < 2; ++mat_idx) {
                int d0 = mat_idx * 2;
                int d1 = mat_idx * 2 + 1;
                if (active.proj_ia[d0].empty() && active.proj_ia[d1].empty()) continue;
                const auto& mat = (mat_idx == 0) ? kProjMat45 : kProjMat135;
                for (int32_t i = 0; i < N; ++i) {
                    proj_coords_x[i] = mat[0][0] * x[i] + mat[0][1] * y[i];
                    proj_coords_y[i] = mat[1][0] * x[i] + mat[1][1] * y[i];
                }
                if (compute_grad) {
                    std::fill(g_proj_x.begin(), g_proj_x.end(), 0.0);
                    std::fill(g_proj_y.begin(), g_proj_y.end(), 0.0);
                }
                eb.e_proj += eval_lse_proj_dual(
                    proj_coords_x, proj_coords_y,
                    mat_idx, proj_margin, proj_tau, proj_w_dir,
                    params.med_edge_ref, compute_grad, g_proj_x, g_proj_y, hot_pad
                );
                if (compute_grad) {
                    for (int32_t i = 0; i < N; ++i) {
                        gx[i] += g_proj_x[i] * mat[0][0] + g_proj_y[i] * mat[1][0];
                        gy[i] += g_proj_x[i] * mat[0][1] + g_proj_y[i] * mat[1][1];
                    }
                }
            }
        }

        // 6. E_scale
        if (params.w_scale > 0.0 && N > 1) {
            double mx = 0.0, my = 0.0;
            for (int32_t i = 0; i < N; ++i) { mx += x[i]; my += y[i]; }
            mx /= static_cast<double>(N);
            my /= static_cast<double>(N);

            if (params.scale_fair_mode == COOPT_SCALE_LEGACY) {
                double r2_sum = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    double dx = x[i] - mx, dy = y[i] - my;
                    r2_sum += dx * dx + dy * dy;
                }
                double rms_cur = std::sqrt(std::max(r2_sum / static_cast<double>(N), 1e-18));
                double log_ratio = std::log(rms_cur / std::max(params.rms_ref, 1e-12));
                double excess_hi = std::max(0.0, log_ratio - std::log(1.18));
                double excess_lo = std::min(0.0, log_ratio - std::log(0.85));
                double scale_err = (excess_hi > 0.0) ? excess_hi : excess_lo;
                if (scale_err != 0.0) {
                    double scale_w = params.w_scale * ((scale_err > 0.0) ? 2.4 : 1.2);
                    eb.e_scale += 0.5 * scale_w * scale_err * scale_err;
                    if (compute_grad) {
                        double coeff = (scale_w * scale_err) / std::max(r2_sum, 1e-18);
                        for (int32_t i = 0; i < N; ++i) {
                            gx[i] += coeff * (x[i] - mx);
                            gy[i] += coeff * (y[i] - my);
                        }
                    }
                }

                constexpr double kRLimit = 0.78;
                for (int32_t i = 0; i < N; ++i) {
                    double dx = x[i] - mx, dy = y[i] - my;
                    double rn = std::sqrt(dx * dx + dy * dy);
                    if (rn > kRLimit) {
                        double exc = rn - kRLimit;
                        eb.e_scale += 0.5 * params.w_scale * exc * exc;
                        if (compute_grad) {
                            double pull = params.w_scale * exc / std::max(rn, 1e-12);
                            gx[i] += pull * dx;
                            gy[i] += pull * dy;
                        }
                    }
                }
            } else {
                // v3 scale_fair_mode == 1:
                // Symmetric RMS preservation (1.5 : 1.5, deadband +-log(1.18)), no kRLimit inward pull,
                // plus optional smooth scale-invariant fill-density range preservation.
                double sx2 = 0.0, sy2 = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    double dx = x[i] - mx, dy = y[i] - my;
                    sx2 += dx * dx;
                    sy2 += dy * dy;
                }
                const double inv_n = 1.0 / static_cast<double>(N);
                constexpr double kEpsR2 = 1e-18;
                const double r2_sum = sx2 + sy2;
                const double r2_mean = r2_sum * inv_n + kEpsR2;
                const double rms_cur = std::sqrt(r2_mean);
                const double log_ratio = std::log(rms_cur / std::max(params.rms_ref, 1e-12));
                const double deadband = std::log(1.18);
                double scale_err = 0.0;
                if (log_ratio > deadband) {
                    scale_err = log_ratio - deadband;
                } else if (log_ratio < -deadband) {
                    scale_err = log_ratio + deadband;
                }
                if (scale_err != 0.0) {
                    const double scale_w = 1.5 * params.w_scale;
                    eb.e_scale += 0.5 * scale_w * scale_err * scale_err;
                    if (compute_grad) {
                        const double denom = r2_sum + static_cast<double>(N) * kEpsR2;
                        const double coeff = (scale_w * scale_err) / denom;
                        for (int32_t i = 0; i < N; ++i) {
                            gx[i] += coeff * (x[i] - mx);
                            gy[i] += coeff * (y[i] - my);
                        }
                    }
                }

                const bool use_fill_lo = (params.fill_target_lo > 0.0);
                const bool use_fill_hi = (params.fill_target_hi > 0.0);
                if ((use_fill_lo || use_fill_hi) && M > 0) {
                    double area_sum = 0.0;
                    for (int32_t a = 0; a < M; ++a) area_sum += abs_area_cur[a];
                    constexpr double kEpsVar = 1e-12;
                    const double vx = sx2 * inv_n + kEpsVar;
                    const double vy = sy2 * inv_n + kEpsVar;
                    const double smooth_bbox = 12.0 * std::sqrt(vx * vy);
                    const double fill_cur = area_sum / smooth_bbox;
                    if (area_sum > 1e-15 && fill_cur > 1e-15) {
                        double fill_err = 0.0;
                        if (use_fill_lo && fill_cur < params.fill_target_lo) {
                            fill_err = std::log(fill_cur / params.fill_target_lo);
                        } else if (use_fill_hi && fill_cur > params.fill_target_hi) {
                            fill_err = std::log(fill_cur / params.fill_target_hi);
                        }
                        if (fill_err != 0.0) {
                            const double fill_w = 1.5 * params.w_scale;
                            eb.e_scale += 0.5 * fill_w * fill_err * fill_err;
                            if (compute_grad) {
                                const double g_log_fill = fill_w * fill_err;
                                const double g_area_each = g_log_fill / area_sum;
                                for (int32_t a = 0; a < M; ++a) {
                                    const double sa_sign = sa_cur[a] / abs_area_cur[a];
                                    const double ga_coeff = 0.5 * g_area_each * sa_sign;
                                    const auto& r = rings[a];
                                    const size_t k = r.size();
                                    for (size_t i = 0; i < k; ++i) {
                                        int32_t u = r[i];
                                        int32_t vn = r[(i + 1) % k];
                                        int32_t vp = r[(i + k - 1) % k];
                                        gx[u] += ga_coeff * (y[vn] - y[vp]);
                                        gy[u] += ga_coeff * (x[vp] - x[vn]);
                                    }
                                }
                                const double cx_coeff = -g_log_fill / (static_cast<double>(N) * vx);
                                const double cy_coeff = -g_log_fill / (static_cast<double>(N) * vy);
                                for (int32_t i = 0; i < N; ++i) {
                                    gx[i] += cx_coeff * (x[i] - mx);
                                    gy[i] += cy_coeff * (y[i] - my);
                                }
                            }
                        }
                    }
                }
            }
        }

        // Binary edge springs E_edge2
        if (params.w_edge2 > 0.0 && E2 > 0) {
            for (int32_t i = 0; i < E2; ++i) {
                int32_t u = e2_u[i], v = e2_v[i];
                double dx = x[v] - x[u], dy = y[v] - y[u];
                double d = std::sqrt(dx * dx + dy * dy);
                double hi_lim = 1.35 * e2_target[i];
                double lo_lim = 0.45 * e2_target[i];
                double factor = 0.0;
                if (d > hi_lim) {
                    double exc = d - hi_lim;
                    eb.e_edge2 += 0.5 * params.w_edge2 * exc * exc;
                    if (compute_grad) factor = params.w_edge2 * exc / std::max(d, 1e-12);
                } else if (d < lo_lim && d > 1e-12) {
                    double exc = lo_lim - d;
                    eb.e_edge2 += 0.5 * params.w_edge2 * exc * exc;
                    if (compute_grad) factor = params.w_edge2 * (d - lo_lim) / std::max(d, 1e-12);
                }
                if (compute_grad && factor != 0.0) {
                    gx[u] -= factor * dx; gy[u] -= factor * dy;
                    gx[v] += factor * dx; gy[v] += factor * dy;
                }
            }
        }

        // 7. E_anchor
        if (params.mu > 0.0) {
            for (int32_t i = 0; i < N; ++i) {
                double dx = x[i] - x0[i], dy = y[i] - y0[i];
                eb.e_anchor += params.mu * (dx * dx + dy * dy);
                if (compute_grad) {
                    gx[i] += 2.0 * params.mu * dx;
                    gy[i] += 2.0 * params.mu * dy;
                }
            }
        }

        eb.total = eb.e_shape + eb.e_sep + eb.e_fi + eb.e_coh + eb.e_proj + eb.e_scale + eb.e_edge2 + eb.e_anchor;
        if (eb.e_area_log != 0.0 || eb.e_area_barrier != 0.0) {
            eb.total += eb.e_area_log + eb.e_area_barrier;
        }
        return eb;
    }

    void enforce_min_distance(std::vector<double>& x, std::vector<double>& y, double d_min, int max_iters = 8) {
        if (N <= 1 || d_min <= 0.0) return;
        std::vector<double> dx_acc(N), dy_acc(N);
        std::vector<int32_t> nbrs;
        for (int it = 0; it < max_iters; ++it) {
            grid_pts.build_points(N, x, y, std::max(d_min, 1e-6));
            std::fill(dx_acc.begin(), dx_acc.end(), 0.0);
            std::fill(dy_acc.begin(), dy_acc.end(), 0.0);
            bool any_close = false;
            double d_min_sq = d_min * d_min;

            for (int32_t u = 0; u < N; ++u) {
                grid_pts.query_points_in_box(
                    x[u] - d_min, y[u] - d_min, x[u] + d_min, y[u] + d_min,
                    N, x, y, nbrs
                );
                for (int32_t v : nbrs) {
                    if (v <= u) continue;
                    double dx = x[v] - x[u], dy = y[v] - y[u];
                    double d2 = dx * dx + dy * dy;
                    if (d2 >= d_min_sq) continue;
                    any_close = true;
                    double dist = std::sqrt(d2);
                    double ux, uy, need;
                    if (dist < 1e-12) {
                        uint64_t h = (static_cast<uint64_t>(u) * 2654435761ULL +
                                      static_cast<uint64_t>(v) * 2246822519ULL +
                                      static_cast<uint64_t>(it) * 97ULL) % 3600ULL;
                        double angle = static_cast<double>(h) * (2.0 * kPi / 3600.0);
                        ux = std::cos(angle);
                        uy = std::sin(angle);
                        need = 0.55 * d_min;
                    } else {
                        ux = dx / dist;
                        uy = dy / dist;
                        need = 0.52 * (d_min - dist);
                    }
                    dx_acc[u] -= ux * need; dy_acc[u] -= uy * need;
                    dx_acc[v] += ux * need; dy_acc[v] += uy * need;
                }
            }
            if (!any_close) break;
            for (int32_t i = 0; i < N; ++i) {
                x[i] += dx_acc[i];
                y[i] += dy_acc[i];
            }
        }
    }

    void repair_invalid_faces(std::vector<double>& x, std::vector<double>& y, double d_min, double min_area) {
        enforce_min_distance(x, y, d_min);
        std::vector<int32_t> bad;
        for (int pass = 0; pass < 12; ++pass) {
            bad.clear();
            for (int32_t a = 0; a < M; ++a) {
                const auto& r = rings[a];
                tmp_pts.resize(r.size());
                for (size_t i = 0; i < r.size(); ++i) tmp_pts[i] = {x[r[i]], y[r[i]]};
                if (!is_ring_valid_and_simple(tmp_pts, 0.0, min_area)) {
                    std::vector<int32_t> cand = safe_starrize_ring(r, x, y, min_area);
                    for (size_t i = 0; i < r.size(); ++i) tmp_pts[i] = {x[cand[i]], y[cand[i]]};
                    if (is_ring_valid_and_simple(tmp_pts, 0.0, min_area)) {
                        rings[a] = std::move(cand);
                    } else {
                        bad.push_back(a);
                    }
                }
            }
            if (bad.empty()) {
                enforce_min_distance(x, y, d_min);
                find_invalid_faces(x, y, min_area, false, bad);
                if (bad.empty()) break;
                continue;
            }
            for (int32_t a : bad) {
                const auto& idx = rings[a];
                const size_t k = idx.size();
                double cx = 0.0, cy = 0.0;
                for (int32_t u : idx) { cx += x[u]; cy += y[u]; }
                cx /= static_cast<double>(k);
                cy /= static_cast<double>(k);

                double r2_sum = 0.0;
                double a_rot = 0.0, b_rot = 0.0;
                std::vector<double> tpl_x(k), tpl_y(k);
                for (size_t i = 0; i < k; ++i) {
                    double ang = (2.0 * kPi * static_cast<double>(i)) / static_cast<double>(k);
                    tpl_x[i] = std::cos(ang);
                    tpl_y[i] = std::sin(ang);
                    double rx = x[idx[i]] - cx, ry = y[idx[i]] - cy;
                    r2_sum += rx * rx + ry * ry;
                    a_rot += tpl_x[i] * rx + tpl_y[i] * ry;
                    b_rot += tpl_x[i] * ry - tpl_y[i] * rx;
                }
                double r_cur = std::max(std::sqrt(r2_sum / static_cast<double>(k)), d_min * 2.5);
                double theta = (a_rot * a_rot + b_rot * b_rot > 1e-18) ? std::atan2(b_rot, a_rot) : 0.0;
                double c_th = std::cos(theta), s_th = std::sin(theta);
                double blend = std::min(0.85, 0.25 + 0.07 * static_cast<double>(pass));
                for (size_t i = 0; i < k; ++i) {
                    double tx = cx + r_cur * (c_th * tpl_x[i] - s_th * tpl_y[i]);
                    double ty = cy + r_cur * (s_th * tpl_x[i] + c_th * tpl_y[i]);
                    int32_t u = idx[i];
                    x[u] = (1.0 - blend) * x[u] + blend * tx;
                    y[u] = (1.0 - blend) * y[u] + blend * ty;
                }
                rings[a] = safe_starrize_ring(idx, x, y, min_area);
            }
            enforce_min_distance(x, y, d_min);
        }
        rebuild_flat_arrays();
    }

    void optimize_xy(
        const double* x_init,
        const double* y_init,
        CooptXYOutput* out
    ) {
        auto t_start = std::chrono::steady_clock::now();
        std::vector<double> x(x_init, x_init + N);
        std::vector<double> y(y_init, y_init + N);

        double init_span = compute_span(x, y);
        double min_area = std::max(rel_area_tolerance(init_span), (0.15 * params.d_min_norm) * (0.15 * params.d_min_norm));
        double sep_margin = params.sep_margin_frac * params.med_edge_ref;
        double pen_margin = params.pen_margin_frac * params.med_edge_ref;
        double proj_margin = params.proj_margin_frac * std::max(params.med_edge_ref, 0.05);
        double sep_tau = std::max(params.lse_tau_frac * sep_margin, 1e-4);

        std::vector<int32_t> bad_faces;
        find_invalid_faces(x, y, min_area, false, bad_faces);
        int32_t inv_before = static_cast<int32_t>(bad_faces.size());

        std::vector<double> x_backup = x;
        std::vector<double> y_backup = y;
        std::vector<std::vector<int32_t>> rings_backup = rings;

        int32_t starrize_cnt = 0;
        int32_t two_opt_cnt = 0;
        if (params.flags & COOPT_FLAG_STARRIZE) {
            bool strict_imp = (params.flags & COOPT_FLAG_STRICT_STARRIZE_IMPROVE) != 0;
            for (int32_t a = 0; a < M; ++a) {
                tmp_pts.resize(rings[a].size());
                for (size_t i = 0; i < rings[a].size(); ++i) tmp_pts[i] = {x[rings[a][i]], y[rings[a][i]]};
                bool cur_valid = is_ring_valid_and_simple(tmp_pts, 0.0, min_area);
                double cur_reg = ring_reg_ratio_idx(rings[a], x, y);
                std::vector<int32_t> cand = safe_starrize_ring(rings[a], x, y, min_area);
                for (size_t i = 0; i < cand.size(); ++i) tmp_pts[i] = {x[cand[i]], y[cand[i]]};
                if (is_ring_valid_and_simple(tmp_pts, 0.0, min_area)) {
                    double cand_reg = ring_reg_ratio_idx(cand, x, y);
                    if ((!cur_valid) || (!strict_imp) || (cand_reg < cur_reg - 1e-4)) {
                        if (cand != rings[a]) {
                            rings[a] = std::move(cand);
                            starrize_cnt++;
                        }
                    }
                }
            }
            if (starrize_cnt > 0) rebuild_flat_arrays();
        }

        if (params.flags & COOPT_FLAG_2OPT_BOUNDARY) {
            for (int32_t a = 0; a < M; ++a) {
                two_opt_cnt += lightweight_2opt_ring(rings[a], x, y, 0.0, min_area);
            }
            if (two_opt_cnt > 0) rebuild_flat_arrays();
        }

        if (params.flags & COOPT_FLAG_INITIAL_REPAIR) {
            find_invalid_faces(x, y, min_area, false, bad_faces);
            if (!bad_faces.empty()) {
                repair_invalid_faces(x, y, params.d_min_norm, min_area);
            }
        }

        update_ref_sa_signs(x, y);

        std::vector<double> precond_base(N);
        for (int32_t i = 0; i < N; ++i) {
            precond_base[i] = 2.0 * params.mu +
                              2.0 * params.w_pr * std::sqrt(vert_face_deg[i]) +
                              params.w_sep + params.w_scale + 1.0;
        }

        std::vector<double> gx(N, 0.0), gy(N, 0.0);
        std::vector<double> diag_h(N, 1.0);
        std::vector<double> desc_x(N, 0.0), desc_y(N, 0.0);
        std::vector<double> base_dx(N, 0.0), base_dy(N, 0.0);
        std::vector<double> cand_x(N), cand_y(N), cand_local_x(N), cand_local_y(N);
        std::vector<double> prev_step_x(N, 0.0), prev_step_y(N, 0.0);
        std::vector<double> prev_grad_x(N, 0.0), prev_grad_y(N, 0.0);
        bool has_prev = false;

        // L-BFGS history (m_hist = 6)
        constexpr int kLbfgsM = 6;
        std::vector<std::vector<double>> s_hist_x(kLbfgsM, std::vector<double>(N));
        std::vector<std::vector<double>> s_hist_y(kLbfgsM, std::vector<double>(N));
        std::vector<std::vector<double>> y_hist_x(kLbfgsM, std::vector<double>(N));
        std::vector<std::vector<double>> y_hist_y(kLbfgsM, std::vector<double>(N));
        std::vector<double> rho_hist(kLbfgsM, 0.0);
        int lbfgs_count = 0;

        // Adam state
        std::vector<double> adam_mx(N, 0.0), adam_my(N, 0.0);
        std::vector<double> adam_vx(N, 0.0), adam_vy(N, 0.0);

        double e_before = 0.0;
        double e_cur = 0.0;
        int32_t steps_done = 0;
        int32_t ls_acc = 0;
        int32_t ls_bt = 0;

        int32_t ref_int = std::max(params.refresh_interval, 1);
        double max_step = params.max_step_frac * params.cycle_decay;
        double skin_pad = std::max({0.06, 2.5 * sep_margin, 2.5 * proj_margin, 3.0 * max_step});
        std::vector<double> ref_x(N, 0.0), ref_y(N, 0.0);
        bool need_refresh = true;
        double adaptive_scale = 1.0;
        int32_t reject_streak = 0;
        bool enforce_max_disp = ((params.flags & COOPT_FLAG_ENFORCE_MAX_DISP) != 0) ||
                                (!params.free_init && params.max_disp_frac > 0.0);

        for (int32_t step = 0; step < params.inner_steps; ++step) {
            if (params.time_budget > 0.0 && step > 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= params.time_budget) break;
            }

            if (need_refresh || (step % ref_int == 0)) {
                // Keep sa_cur updated before refreshing
                eval_shape_energy_and_grad(x, y, false, gx, gy);
                refresh_active_constraints(x, y, sa_cur, sep_margin, pen_margin, proj_margin, sep_tau, skin_pad);
                ref_x = x;
                ref_y = y;
                need_refresh = false;
                // Active constraint set changed; reset L-BFGS curvature memory cleanly
                lbfgs_count = 0;
            }

            double step_hot_pad = (step == 0 && enforce_max_disp) ? -1.0 : (2.5 * max_step * adaptive_scale);
            EnergyBreakdown eb = eval_total_xy(x, y, sep_tau, pen_margin, proj_margin, true, gx, gy, step_hot_pad);
            e_cur = eb.total;
            if (step == 0) e_before = e_cur;

            // Update L-BFGS pair from previous accepted step within same active set
            if (params.optimizer_mode == COOPT_OPT_LBFGS && has_prev && (step % ref_int != 0)) {
                double sy = 0.0, yy = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    double dgx = gx[i] - prev_grad_x[i];
                    double dgy = gy[i] - prev_grad_y[i];
                    sy += prev_step_x[i] * dgx + prev_step_y[i] * dgy;
                    yy += dgx * dgx + dgy * dgy;
                }
                if (sy > 1e-12 && yy > 1e-18) {
                    if (lbfgs_count == kLbfgsM) {
                        for (int k = 0; k < kLbfgsM - 1; ++k) {
                            s_hist_x[k].swap(s_hist_x[k + 1]);
                            s_hist_y[k].swap(s_hist_y[k + 1]);
                            y_hist_x[k].swap(y_hist_x[k + 1]);
                            y_hist_y[k].swap(y_hist_y[k + 1]);
                            rho_hist[k] = rho_hist[k + 1];
                        }
                        lbfgs_count = kLbfgsM - 1;
                    }
                    for (int32_t i = 0; i < N; ++i) {
                        s_hist_x[lbfgs_count][i] = prev_step_x[i];
                        s_hist_y[lbfgs_count][i] = prev_step_y[i];
                        y_hist_x[lbfgs_count][i] = gx[i] - prev_grad_x[i];
                        y_hist_y[lbfgs_count][i] = gy[i] - prev_grad_y[i];
                    }
                    rho_hist[lbfgs_count] = 1.0 / sy;
                    lbfgs_count++;
                }
            }

            // Bounded dimensionless Jacobi diagonal preconditioner
            diag_h = precond_base;
            if (M > 0) {
                const bool has_area_reg = (params.w_area_log > 0.0 ||
                                           (params.w_area_barrier > 0.0 && params.area_barrier_frac > 0.0));
                for (int32_t a = 0; a < M; ++a) {
                    const auto& r = rings[a];
                    const size_t k = r.size();
                    double perim_c = 0.0;
                    for (size_t i = 0; i < k; ++i) {
                        int32_t u = r[i], v = r[(i + 1) % k];
                        double dx = x[u] - x[v], dy = y[u] - y[v];
                        perim_c += std::sqrt(dx * dx + dy * dy);
                    }
                    double thick_c = std::max(2.0 * std::abs(sa_cur[a]) / std::max(perim_c, 1e-12), 1e-4);
                    double sliver = std::max(1.0, (0.12 * params.med_edge_ref) / thick_c);
                    double face_stiff = std::min(18.0, sliver * sliver - 1.0) * params.w_pr;
                    if (has_area_reg) {
                        double w_a = params.w_area_log;
                        if (params.w_area_barrier > 0.0 && params.area_barrier_frac > 0.0) {
                            double a_min = std::max(params.area_barrier_frac * face_area_targets[a], 1e-15);
                            if (abs_area_cur[a] < a_min) {
                                w_a += params.w_area_barrier;
                            }
                        }
                        if (w_a > 0.0) {
                            double area_cur = std::max(abs_area_cur[a], 1e-11);
                            double k2a2 = std::max(2.0 * face_k[a] * face_k[a] * area_cur * area_cur, 1e-12);
                            double gn_curv = std::min(500.0, (perim_c * perim_c) / k2a2);
                            face_stiff += w_a * gn_curv;
                        }
                    }
                    for (int32_t v : r) diag_h[v] += face_stiff;
                }
            }

            double alpha0 = params.step_scale * params.cycle_decay;
            if (params.optimizer_mode == COOPT_OPT_LBFGS && lbfgs_count > 0) {
                // L-BFGS two-loop recursion with Jacobi-preconditioned H_0
                std::vector<double> qx = gx, qy = gy;
                double alpha_l[kLbfgsM];
                for (int k = lbfgs_count - 1; k >= 0; --k) {
                    double dot_sq = 0.0;
                    for (int32_t i = 0; i < N; ++i) {
                        dot_sq += s_hist_x[k][i] * qx[i] + s_hist_y[k][i] * qy[i];
                    }
                    alpha_l[k] = rho_hist[k] * dot_sq;
                    for (int32_t i = 0; i < N; ++i) {
                        qx[i] -= alpha_l[k] * y_hist_x[k][i];
                        qy[i] -= alpha_l[k] * y_hist_y[k][i];
                    }
                }
                int last = lbfgs_count - 1;
                double sy_last = 1.0 / rho_hist[last];
                double yHy = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    double inv_h = 1.0 / diag_h[i];
                    yHy += inv_h * (y_hist_x[last][i] * y_hist_x[last][i] + y_hist_y[last][i] * y_hist_y[last][i]);
                }
                double gamma = (yHy > 1e-18) ? std::clamp(sy_last / yHy, 0.25, 3.0) : 1.0;
                for (int32_t i = 0; i < N; ++i) {
                    double s = gamma / diag_h[i];
                    desc_x[i] = s * qx[i];
                    desc_y[i] = s * qy[i];
                }
                for (int k = 0; k < lbfgs_count; ++k) {
                    double dot_yr = 0.0;
                    for (int32_t i = 0; i < N; ++i) {
                        dot_yr += y_hist_x[k][i] * desc_x[i] + y_hist_y[k][i] * desc_y[i];
                    }
                    double beta_l = rho_hist[k] * dot_yr;
                    double diff = alpha_l[k] - beta_l;
                    for (int32_t i = 0; i < N; ++i) {
                        desc_x[i] += diff * s_hist_x[k][i];
                        desc_y[i] += diff * s_hist_y[k][i];
                    }
                }
                double grad_dot = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    desc_x[i] = -desc_x[i];
                    desc_y[i] = -desc_y[i];
                    grad_dot += gx[i] * desc_x[i] + gy[i] * desc_y[i];
                }
                if (!std::isfinite(grad_dot) || grad_dot >= -1e-15) {
                    lbfgs_count = 0;
                    for (int32_t i = 0; i < N; ++i) {
                        desc_x[i] = -gx[i] / diag_h[i];
                        desc_y[i] = -gy[i] / diag_h[i];
                    }
                }
                // Scale gently with alpha0 when step_scale < 1.0
                alpha0 = std::min(1.0, params.step_scale * params.cycle_decay);
            } else if (params.optimizer_mode == COOPT_OPT_ADAM) {
                constexpr double beta1 = 0.85, beta2 = 0.98, eps_a = 1e-8;
                double bc1 = 1.0 - std::pow(beta1, static_cast<double>(step + 1));
                double bc2 = 1.0 - std::pow(beta2, static_cast<double>(step + 1));
                double grad_dot = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    double pgx = gx[i] / diag_h[i];
                    double pgy = gy[i] / diag_h[i];
                    adam_mx[i] = beta1 * adam_mx[i] + (1.0 - beta1) * pgx;
                    adam_my[i] = beta1 * adam_my[i] + (1.0 - beta1) * pgy;
                    adam_vx[i] = beta2 * adam_vx[i] + (1.0 - beta2) * pgx * pgx;
                    adam_vy[i] = beta2 * adam_vy[i] + (1.0 - beta2) * pgy * pgy;
                    double mhx = adam_mx[i] / bc1;
                    double mhy = adam_my[i] / bc1;
                    double vhx = adam_vx[i] / bc2;
                    double vhy = adam_vy[i] / bc2;
                    desc_x[i] = -mhx / (std::sqrt(vhx) + eps_a);
                    desc_y[i] = -mhy / (std::sqrt(vhy) + eps_a);
                    grad_dot += gx[i] * desc_x[i] + gy[i] * desc_y[i];
                }
                if (!std::isfinite(grad_dot) || grad_dot >= -1e-15) {
                    for (int32_t i = 0; i < N; ++i) {
                        desc_x[i] = -gx[i] / diag_h[i];
                        desc_y[i] = -gy[i] / diag_h[i];
                    }
                }
            } else {
                // BB-preconditioned Jacobi matching coopt_v2.py exactly
                for (int32_t i = 0; i < N; ++i) {
                    desc_x[i] = -gx[i] / diag_h[i];
                    desc_y[i] = -gy[i] / diag_h[i];
                }
                if (has_prev) {
                    double sy = 0.0, yy = 0.0;
                    for (int32_t i = 0; i < N; ++i) {
                        double dgx = gx[i] - prev_grad_x[i];
                        double dgy = gy[i] - prev_grad_y[i];
                        sy += prev_step_x[i] * dgx + prev_step_y[i] * dgy;
                        yy += (dgx * dgx + dgy * dgy) / diag_h[i];
                    }
                    if (sy > 1e-12 && yy > 1e-18) {
                        double bb_step = sy / yy;
                        alpha0 = std::clamp(0.5 * alpha0 + 0.5 * bb_step, 0.4 * alpha0, 3.0 * alpha0);
                    }
                }
            }

            double grad_dot_desc = 0.0;
            double max_disp_norm = 0.0;
            double slope_ref = 0.0;
            double eff_alpha = alpha0 * adaptive_scale;
            double eff_max_step = max_step * adaptive_scale;
            for (int32_t i = 0; i < N; ++i) {
                grad_dot_desc += gx[i] * desc_x[i] + gy[i] * desc_y[i];
                double rx = eff_alpha * desc_x[i];
                double ry = eff_alpha * desc_y[i];
                double rn = std::sqrt(rx * rx + ry * ry);
                double clamp_f = (rn > eff_max_step) ? (eff_max_step / std::max(rn, 1e-12)) : 1.0;
                base_dx[i] = rx * clamp_f;
                base_dy[i] = ry * clamp_f;
                double dn = rn * clamp_f;
                if (dn > max_disp_norm) max_disp_norm = dn;
                slope_ref += gx[i] * base_dx[i] + gy[i] * base_dy[i];
            }
            if (!std::isfinite(grad_dot_desc) || grad_dot_desc >= -1e-15) {
                steps_done = step;
                break;
            }
            if (max_disp_norm < 1e-10) {
                steps_done = step;
                break;
            }

            // Strict zero-self-crossing + Armijo backtracking line search
            bool accepted = false;
            double ls_alpha = 1.0;
            int accepted_ls = 0;
            for (int ls = 0; ls < 8; ++ls) {
                for (int32_t i = 0; i < N; ++i) {
                    double cx_i = x[i] + ls_alpha * base_dx[i];
                    double cy_i = y[i] + ls_alpha * base_dy[i];
                    if (enforce_max_disp && params.max_disp_frac > 0.0) {
                        double d0x = cx_i - x0[i];
                        double d0y = cy_i - y0[i];
                        double d0n = std::sqrt(d0x * d0x + d0y * d0y);
                        if (d0n > params.max_disp_frac) {
                            double sc = params.max_disp_frac / d0n;
                            cx_i = x0[i] + d0x * sc;
                            cy_i = y0[i] + d0y * sc;
                        }
                    }
                    cand_x[i] = cx_i;
                    cand_y[i] = cy_i;
                }

                find_invalid_faces(cand_x, cand_y, min_area, true, bad_faces);
                if (!bad_faces.empty()) {
                    if (ls < 4) {
                        cand_local_x = cand_x;
                        cand_local_y = cand_y;
                        for (int freeze_pass = 0; freeze_pass < 2 && !bad_faces.empty(); ++freeze_pass) {
                            for (int32_t bf : bad_faces) {
                                for (int32_t v : rings[bf]) {
                                    cand_local_x[v] = x[v];
                                    cand_local_y[v] = y[v];
                                }
                            }
                            find_invalid_faces(cand_local_x, cand_local_y, min_area, true, bad_faces);
                        }
                        if (bad_faces.empty()) {
                            EnergyBreakdown cand_eb = eval_total_xy(
                                cand_local_x, cand_local_y, sep_tau, pen_margin, proj_margin, false, gx, gy, step_hot_pad
                            );
                            if (cand_eb.total <= e_cur + 1e-12) {
                                for (int32_t i = 0; i < N; ++i) {
                                    prev_step_x[i] = cand_local_x[i] - x[i];
                                    prev_step_y[i] = cand_local_y[i] - y[i];
                                    prev_grad_x[i] = gx[i];
                                    prev_grad_y[i] = gy[i];
                                }
                                x.swap(cand_local_x);
                                y.swap(cand_local_y);
                                e_cur = cand_eb.total;
                                has_prev = true;
                                accepted = true;
                                accepted_ls = ls;
                                ls_acc++;
                                break;
                            }
                        }
                    }
                    ls_alpha *= 0.5;
                    ls_bt++;
                    continue;
                }

                EnergyBreakdown cand_eb = eval_total_xy(
                    cand_x, cand_y, sep_tau, pen_margin, proj_margin, false, gx, gy, step_hot_pad
                );
                if (cand_eb.total <= e_cur + 1e-4 * ls_alpha * slope_ref + 1e-12) {
                    for (int32_t i = 0; i < N; ++i) {
                        prev_step_x[i] = cand_x[i] - x[i];
                        prev_step_y[i] = cand_y[i] - y[i];
                        prev_grad_x[i] = gx[i];
                        prev_grad_y[i] = gy[i];
                    }
                    x.swap(cand_x);
                    y.swap(cand_y);
                    e_cur = cand_eb.total;
                    has_prev = true;
                    accepted = true;
                    accepted_ls = ls;
                    ls_acc++;
                    break;
                }
                ls_alpha *= 0.5;
                ls_bt++;
            }

            steps_done = step + 1;
            if (!accepted) {
                has_prev = false;
                lbfgs_count = 0;
                reject_streak++;
                adaptive_scale = std::max(1e-3, adaptive_scale * 0.25);
                if (reject_streak >= 4) {
                    break;
                }
            } else {
                reject_streak = 0;
                if (accepted_ls == 0) {
                    adaptive_scale = std::min(1.0, adaptive_scale * 1.25);
                } else if (accepted_ls >= 2) {
                    adaptive_scale = std::max(1e-3, adaptive_scale * std::min(1.0, ls_alpha * 1.5));
                }
                double max_disp_sq_ref = 0.0;
                for (int32_t i = 0; i < N; ++i) {
                    double dx = x[i] - ref_x[i], dy = y[i] - ref_y[i];
                    double d2 = dx * dx + dy * dy;
                    if (d2 > max_disp_sq_ref) max_disp_sq_ref = d2;
                }
                if (2.0 * std::sqrt(max_disp_sq_ref) >= skin_pad * 0.95) {
                    need_refresh = true;
                }
            }
        }

        if (params.flags & COOPT_FLAG_FINAL_REPAIR) {
            repair_invalid_faces(x, y, params.d_min_norm, min_area);
        }

        if (params.flags & COOPT_FLAG_2OPT_BOUNDARY) {
            for (int32_t a = 0; a < M; ++a) {
                two_opt_cnt += lightweight_2opt_ring(rings[a], x, y, 0.0, min_area);
            }
            rebuild_flat_arrays();
        }

        // Final evaluation & validity check
        eval_shape_energy_and_grad(x, y, false, gx, gy);
        refresh_active_constraints(x, y, sa_cur, sep_margin, pen_margin, proj_margin);
        EnergyBreakdown eb_after = eval_total_xy(x, y, sep_tau, pen_margin, proj_margin, false, gx, gy);
        find_invalid_faces(x, y, min_area, false, bad_faces);

        int32_t reverted = 0;
        if ((params.flags & COOPT_FLAG_MONOTONE_GUARD) &&
            (static_cast<int32_t>(bad_faces.size()) > inv_before ||
             (eb_after.total > e_before + 1e-9 && params.inner_steps > 0))) {
            x.swap(x_backup);
            y.swap(y_backup);
            rings.swap(rings_backup);
            rebuild_flat_arrays();
            eval_shape_energy_and_grad(x, y, false, gx, gy);
            refresh_active_constraints(x, y, sa_cur, sep_margin, pen_margin, proj_margin);
            eb_after = eval_total_xy(x, y, sep_tau, pen_margin, proj_margin, false, gx, gy);
            find_invalid_faces(x, y, min_area, false, bad_faces);
            reverted = 1;
        }

        int32_t deg_cnt = 0;
        double span_after = compute_span(x, y);
        double area_tol = rel_area_tolerance(span_after);
        for (int32_t a = 0; a < M; ++a) {
            if (abs_area_cur[a] <= area_tol) deg_cnt++;
        }

        for (int32_t i = 0; i < N; ++i) {
            out->out_x[i] = x[i];
            out->out_y[i] = y[i];
        }
        if (out->out_face_nodes) {
            size_t pos_off = 0;
            for (int32_t a = 0; a < M; ++a) {
                for (int32_t v : rings[a]) {
                    out->out_face_nodes[pos_off++] = v;
                }
            }
        }

        out->energy_before = e_before;
        out->energy_after = eb_after.total;
        out->steps_completed = steps_done;
        out->line_search_accepted = ls_acc;
        out->line_search_backtracks = ls_bt;
        out->starrize_applied = starrize_cnt;
        out->two_opt_swaps = two_opt_cnt;
        out->invalid_faces_after = static_cast<int32_t>(bad_faces.size());
        out->degenerate_faces_after = deg_cnt;
        out->active_sep_pairs = static_cast<int32_t>(active.sep_ia.size());
        out->active_pen_pairs = static_cast<int32_t>(active.pen_v.size());
        int32_t proj_cnt = 0;
        for (int d = 0; d < 4; ++d) proj_cnt += static_cast<int32_t>(active.proj_ia[d].size());
        out->active_proj_pairs = proj_cnt;
        out->invalid_faces_before = inv_before;
        out->reverted_to_initial = reverted;
        out->elapsed_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    }
};

} // namespace

extern "C" COOPT_EXPORT std::int32_t coopt_25d_abi_version() noexcept {
    return 2;
}

extern "C" COOPT_EXPORT std::int32_t coopt_25d_eval_xy(
    const CooptEvalInput* in,
    CooptEvalOutput* out
) noexcept {
    if (!in || !out) return 1;
    if (in->n_nodes > 0 && (!in->x || !in->y)) return 1;
    if (in->compute_grad && in->n_nodes > 0 && (!out->grad_x || !out->grad_y)) return 1;

    try {
        CooptEngine eng;
        if (!eng.init_from_raw(
                in->n_nodes, in->m_faces, in->m_edges2,
                in->x0, in->y0,
                in->face_offsets, in->face_nodes,
                in->face_layers, in->min_face_areas,
                in->e2_u, in->e2_v, in->e2_target,
                in->node_z_lo, in->node_z_hi,
                in->params,
                in->area_target_per_face)) {
            return 1;
        }
        std::vector<double> x(in->x, in->x + in->n_nodes);
        std::vector<double> y(in->y, in->y + in->n_nodes);
        for (int32_t i = 0; i < in->n_nodes; ++i) {
            if (!std::isfinite(x[i]) || !std::isfinite(y[i])) return 1;
        }

        double sep_margin = in->params.sep_margin_frac * in->params.med_edge_ref;
        double pen_margin = in->params.pen_margin_frac * in->params.med_edge_ref;
        double proj_margin = in->params.proj_margin_frac * std::max(in->params.med_edge_ref, 0.05);
        double sep_tau = std::max(in->params.lse_tau_frac * sep_margin, 1e-4);

        std::vector<double> gx(in->n_nodes, 0.0), gy(in->n_nodes, 0.0);
        eng.eval_shape_energy_and_grad(x, y, false, gx, gy);
        eng.refresh_active_constraints(x, y, eng.sa_cur, sep_margin, pen_margin, proj_margin);
        EnergyBreakdown eb = eng.eval_total_xy(
            x, y, sep_tau, pen_margin, proj_margin,
            in->compute_grad != 0, gx, gy
        );

        double min_area = std::max(1e-18, (0.15 * in->params.d_min_norm) * (0.15 * in->params.d_min_norm));
        std::vector<int32_t> bad_faces;
        eng.find_invalid_faces(x, y, min_area, false, bad_faces);
        double span = eng.compute_span(x, y);
        double area_tol = rel_area_tolerance(span);
        int32_t deg_cnt = 0;
        for (int32_t a = 0; a < eng.M; ++a) {
            if (eng.abs_area_cur[a] <= area_tol) deg_cnt++;
        }

        out->total_energy = eb.total;
        out->e_shape = eb.e_shape;
        out->e_sep = eb.e_sep;
        out->e_fi = eb.e_fi;
        out->e_coh = eb.e_coh;
        out->e_proj = eb.e_proj;
        out->e_scale = eb.e_scale;
        out->e_edge2 = eb.e_edge2;
        out->e_anchor = eb.e_anchor;
        out->e_area_log = eb.e_area_log;
        out->e_area_barrier = eb.e_area_barrier;

        if (in->compute_grad) {
            for (int32_t i = 0; i < in->n_nodes; ++i) {
                out->grad_x[i] = gx[i];
                out->grad_y[i] = gy[i];
            }
        }
        out->invalid_faces = static_cast<int32_t>(bad_faces.size());
        out->degenerate_faces = deg_cnt;
        out->active_sep_pairs = static_cast<int32_t>(eng.active.sep_ia.size());
        out->active_pen_pairs = static_cast<int32_t>(eng.active.pen_v.size());
        int32_t proj_cnt = 0;
        for (int d = 0; d < 4; ++d) proj_cnt += static_cast<int32_t>(eng.active.proj_ia[d].size());
        out->active_proj_pairs = proj_cnt;
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COOPT_EXPORT std::int32_t coopt_25d_optimize_xy(
    const CooptXYInput* in,
    CooptXYOutput* out
) noexcept {
    if (!in || !out) return 1;
    if (in->n_nodes > 0 && (!in->x_init || !in->y_init || !out->out_x || !out->out_y)) return 1;

    try {
        CooptEngine eng;
        if (!eng.init_from_raw(
                in->n_nodes, in->m_faces, in->m_edges2,
                in->x0, in->y0,
                in->face_offsets, in->face_nodes,
                in->face_layers, in->min_face_areas,
                in->e2_u, in->e2_v, in->e2_target,
                in->node_z_lo, in->node_z_hi,
                in->params,
                in->area_target_per_face)) {
            return 1;
        }
        for (int32_t i = 0; i < in->n_nodes; ++i) {
            if (!std::isfinite(in->x_init[i]) || !std::isfinite(in->y_init[i])) return 1;
        }
        eng.optimize_xy(in->x_init, in->y_init, out);
        return 0;
    } catch (...) {
        return 2;
    }
}

namespace {

// Helper: extract deduplicated ring points for face `a`.
inline void extract_dedup_ring(
    const double* x,
    const double* y,
    const int32_t* f_nodes,
    int32_t start,
    int32_t end,
    std::vector<Pt>& out_pts
) {
    out_pts.clear();
    for (int32_t idx = start; idx < end; ++idx) {
        int32_t v = f_nodes[idx];
        Pt p{x[v], y[v]};
        if (out_pts.empty() || out_pts.back().x != p.x || out_pts.back().y != p.y) {
            out_pts.push_back(p);
        }
    }
    if (out_pts.size() > 1 && out_pts.back().x == out_pts.front().x && out_pts.back().y == out_pts.front().y) {
        out_pts.pop_back();
    }
}

} // namespace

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
) noexcept {
    if (!out_pair_count || !out_unc_count) return 1;
    if (n_nodes < 0 || m_faces < 0 || !std::isfinite(area_tol) || area_tol < 0.0) return 1;
    if (m_faces < 2) {
        *out_pair_count = 0;
        *out_unc_count = 0;
        return 0;
    }
    if (!x || !y || !face_offsets || !face_nodes || !face_edge_ids) return 1;

    try {
        std::vector<std::vector<Pt>> fpts(m_faces);
        std::vector<std::vector<Tri>> ftris(m_faces);
        std::vector<uint8_t> fstatus(m_faces, 0); // 0=skip, 1=exact tris, 2=uncertain
        std::vector<double> fx0(m_faces), fy0(m_faces), fx1(m_faces), fy1(m_faces);
        std::vector<int32_t> active;
        active.reserve(m_faces);

        double lo_thresh = 0.25 * area_tol;
        double hi_thresh = 4.0 * area_tol;

        for (int32_t a = 0; a < m_faces; ++a) {
            int32_t s = face_offsets[a], e = face_offsets[a + 1];
            if (s < 0 || e < s) return 1;
            extract_dedup_ring(x, y, face_nodes, s, e, fpts[a]);
            if (fpts[a].size() < 3) continue;

            double x0 = fpts[a][0].x, x1 = x0, y0 = fpts[a][0].y, y1 = y0;
            for (size_t i = 1; i < fpts[a].size(); ++i) {
                if (fpts[a][i].x < x0) x0 = fpts[a][i].x;
                if (fpts[a][i].x > x1) x1 = fpts[a][i].x;
                if (fpts[a][i].y < y0) y0 = fpts[a][i].y;
                if (fpts[a][i].y > y1) y1 = fpts[a][i].y;
            }
            fx0[a] = x0; fy0[a] = y0; fx1[a] = x1; fy1[a] = y1;
            double lspan = std::max(x1 - x0, y1 - y0);
            double abs_area = std::abs(ring_signed_area(fpts[a]));

            if (is_ring_simple_no_self_cross(fpts[a], lspan)) {
                if (abs_area <= lo_thresh) {
                    continue; // Strictly below area_tol
                } else if (abs_area <= hi_thresh) {
                    fstatus[a] = 2;
                } else if (triangulate_simple_ring(fpts[a], abs_area, ftris[a])) {
                    fstatus[a] = 1;
                } else {
                    fstatus[a] = 2;
                }
            } else {
                fstatus[a] = 2;
            }
            active.push_back(a);
        }

        std::sort(active.begin(), active.end(), [&](int32_t i, int32_t j) {
            return fx0[i] < fx0[j];
        });

        std::vector<uint64_t> pairs_k;
        std::vector<uint64_t> unc_k;
        pairs_k.reserve(static_cast<size_t>(m_faces) * 6);

        const size_t n_act = active.size();
        for (size_t i = 0; i < n_act; ++i) {
            int32_t a = active[i];
            double ax1 = fx1[a];
            double ay0 = fy0[a], ay1 = fy1[a];
            for (size_t j = i + 1; j < n_act; ++j) {
                int32_t b = active[j];
                if (fx0[b] >= ax1) break;
                if (fy1[b] <= ay0 || ay1 <= fy0[b]) continue;

                int32_t ea = face_edge_ids[a];
                int32_t eb = face_edge_ids[b];
                if (ea == eb) continue;
                int32_t lo = (ea < eb) ? ea : eb;
                int32_t hi = (ea < eb) ? eb : ea;
                uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(lo)) << 32) |
                               static_cast<uint64_t>(static_cast<uint32_t>(hi));

                if (fstatus[a] == 1 && fstatus[b] == 1) {
                    double ov = poly_overlap_area_bounded(
                        fx0[a], ay0, ax1, ay1, ftris[a],
                        fx0[b], fy0[b], fx1[b], fy1[b], ftris[b],
                        hi_thresh
                    );
                    if (ov > hi_thresh) {
                        pairs_k.push_back(key);
                    } else if (ov > lo_thresh) {
                        unc_k.push_back(key);
                    }
                } else {
                    unc_k.push_back(key);
                }
            }
        }

        std::sort(pairs_k.begin(), pairs_k.end());
        pairs_k.erase(std::unique(pairs_k.begin(), pairs_k.end()), pairs_k.end());
        std::sort(unc_k.begin(), unc_k.end());
        unc_k.erase(std::unique(unc_k.begin(), unc_k.end()), unc_k.end());

        int32_t pc = static_cast<int32_t>(pairs_k.size());
        int32_t uc = static_cast<int32_t>(unc_k.size());
        *out_pair_count = pc;
        *out_unc_count = uc;
        if (pc > max_pairs || uc > max_unc) {
            return 3;
        }
        for (int32_t i = 0; i < pc; ++i) {
            out_a[i] = static_cast<int32_t>(pairs_k[i] >> 32);
            out_b[i] = static_cast<int32_t>(pairs_k[i] & 0xFFFFFFFFULL);
        }
        for (int32_t i = 0; i < uc; ++i) {
            unc_a[i] = static_cast<int32_t>(unc_k[i] >> 32);
            unc_b[i] = static_cast<int32_t>(unc_k[i] & 0xFFFFFFFFULL);
        }
        return 0;
    } catch (...) {
        return 2;
    }
}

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
) noexcept {
    if (!out_pair_count || !out_unc_count) return 1;
    if (n_nodes < 0 || m_faces < 0 || cap < 1 || (proj_mode != 0 && proj_mode != 1)) return 1;
    if (m_faces < 2 || n_nodes == 0) {
        *out_pair_count = 0;
        *out_unc_count = 0;
        return 0;
    }
    if (!x || !y || !face_offsets || !face_nodes || !face_edge_ids) return 1;

    try {
        // 1. Normalize coordinates identically to solve_layers_compact._extract_normalized_faces
        double xmin = x[0], xmax = x[0], ymin = y[0], ymax = y[0];
        for (int32_t i = 1; i < n_nodes; ++i) {
            if (x[i] < xmin) xmin = x[i];
            if (x[i] > xmax) xmax = x[i];
            if (y[i] < ymin) ymin = y[i];
            if (y[i] > ymax) ymax = y[i];
        }
        double cx = 0.5 * (xmin + xmax);
        double cy = 0.5 * (ymin + ymax);
        double span = std::max(xmax - xmin, ymax - ymin);
        if (span == 0.0) span = 1.0;
        double inv_span = 1.0 / span;

        std::vector<double> nx(n_nodes), ny(n_nodes);
        for (int32_t i = 0; i < n_nodes; ++i) {
            nx[i] = (x[i] - cx) * inv_span;
            ny[i] = (y[i] - cy) * inv_span;
        }

        // 2. Build shared-vertex adjacency between faces (lo < hi)
        std::vector<std::vector<int32_t>> v2f(n_nodes);
        std::vector<std::vector<Pt>> base_pts(m_faces);
        std::vector<std::vector<Tri>> base_tris(m_faces);
        std::vector<uint8_t> fstatus(m_faces, 0); // 0=skip, 1=exact tris, 2=uncertain

        for (int32_t a = 0; a < m_faces; ++a) {
            int32_t s = face_offsets[a], e = face_offsets[a + 1];
            if (s < 0 || e < s) return 1;
            std::vector<int32_t> uniq_v(face_nodes + s, face_nodes + e);
            std::sort(uniq_v.begin(), uniq_v.end());
            uniq_v.erase(std::unique(uniq_v.begin(), uniq_v.end()), uniq_v.end());
            if (uniq_v.size() < 3) continue;
            for (int32_t v : uniq_v) {
                if (v < 0 || v >= n_nodes) return 1;
                v2f[v].push_back(a);
            }

            extract_dedup_ring(nx.data(), ny.data(), face_nodes, s, e, base_pts[a]);
            if (base_pts[a].size() < 3) continue;
            // Count unique coordinate points
            std::vector<Pt> tmp_u = base_pts[a];
            std::sort(tmp_u.begin(), tmp_u.end(), [](const Pt& p, const Pt& q) {
                return (p.x != q.x) ? (p.x < q.x) : (p.y < q.y);
            });
            tmp_u.erase(std::unique(tmp_u.begin(), tmp_u.end(), [](const Pt& p, const Pt& q) {
                return p.x == q.x && p.y == q.y;
            }), tmp_u.end());
            if (tmp_u.size() < 3) continue;

            double x0 = base_pts[a][0].x, x1 = x0, y0 = base_pts[a][0].y, y1 = y0;
            for (size_t i = 1; i < base_pts[a].size(); ++i) {
                if (base_pts[a][i].x < x0) x0 = base_pts[a][i].x;
                if (base_pts[a][i].x > x1) x1 = base_pts[a][i].x;
                if (base_pts[a][i].y < y0) y0 = base_pts[a][i].y;
                if (base_pts[a][i].y > y1) y1 = base_pts[a][i].y;
            }
            double lspan = std::max(x1 - x0, y1 - y0);
            double abs_area = std::abs(ring_signed_area(base_pts[a]));
            if (abs_area > 1e-14 && is_ring_simple_no_self_cross(base_pts[a], lspan) &&
                triangulate_simple_ring(base_pts[a], abs_area, base_tris[a])) {
                fstatus[a] = 1;
            } else if (abs_area > 0.0 || !is_ring_simple_no_self_cross(base_pts[a], lspan)) {
                fstatus[a] = 2;
            }
        }

        std::vector<std::vector<int32_t>> shared_adj(m_faces);
        {
            std::vector<int32_t> stamp(m_faces, 0);
            int32_t cur_st = 0;
            for (int32_t a = 0; a < m_faces; ++a) {
                if (fstatus[a] == 0) continue;
                cur_st++;
                int32_t s = face_offsets[a], e = face_offsets[a + 1];
                for (int32_t idx = s; idx < e; ++idx) {
                    int32_t v = face_nodes[idx];
                    for (int32_t b : v2f[v]) {
                        if (b <= a || stamp[b] == cur_st) continue;
                        stamp[b] = cur_st;
                        shared_adj[a].push_back(b);
                    }
                }
                std::sort(shared_adj[a].begin(), shared_adj[a].end());
            }
        }

        const int32_t mid = cap - 1;
        const int32_t full_w = 2 * cap - 1;
        const int32_t out_w = (proj_mode == 0) ? cap : full_w;
        const int32_t n_az = (proj_mode == 0) ? 2 : 1;
        const double max_shift = static_cast<double>(mid) * kProjZStepNorm;
        const double inv_z_step = 1.0 / kProjZStepNorm;
        const double lo_eps = 0.25 * area_eps;
        const double hi_eps = 4.0 * area_eps;

        struct UncItem {
            int32_t az;
            int32_t fa;
            int32_t fb;
            int32_t dz;
        };
        std::vector<UncItem> unc_items;

        std::vector<uint64_t> raw_keys;
        std::vector<int32_t> raw_rows;
        raw_keys.reserve(static_cast<size_t>(m_faces) * 32);
        raw_rows.reserve(static_cast<size_t>(m_faces) * 32 * static_cast<size_t>(out_w));

        std::vector<double> ux0(m_faces), vy0(m_faces), ux1(m_faces), vy1(m_faces);
        std::vector<std::vector<Tri>> ptris(m_faces);
        std::vector<int32_t> active;
        active.reserve(m_faces);
        std::vector<int32_t> tmp_dz(full_w, 0);
        std::vector<int32_t> tmp_fold(out_w, 0);

        for (int32_t az = 0; az < n_az; ++az) {
            const auto& mat = (az == 0) ? kProjMat45 : kProjMat135;
            active.clear();
            for (int32_t a = 0; a < m_faces; ++a) {
                if (fstatus[a] == 0) continue;
                const auto& bp = base_pts[a];
                double x0 = mat[0][0] * bp[0].x + mat[0][1] * bp[0].y;
                double y0 = mat[1][0] * bp[0].x + mat[1][1] * bp[0].y;
                double x1 = x0, y1 = y0;
                for (size_t i = 1; i < bp.size(); ++i) {
                    double px = mat[0][0] * bp[i].x + mat[0][1] * bp[i].y;
                    double py = mat[1][0] * bp[i].x + mat[1][1] * bp[i].y;
                    if (px < x0) x0 = px;
                    if (px > x1) x1 = px;
                    if (py < y0) y0 = py;
                    if (py > y1) y1 = py;
                }
                ux0[a] = x0; vy0[a] = y0; ux1[a] = x1; vy1[a] = y1;
                if (fstatus[a] == 1) {
                    const auto& bt = base_tris[a];
                    auto& pt = ptris[a];
                    pt.resize(bt.size());
                    for (size_t t = 0; t < bt.size(); ++t) {
                        Pt pa{mat[0][0] * bt[t].a.x + mat[0][1] * bt[t].a.y,
                              mat[1][0] * bt[t].a.x + mat[1][1] * bt[t].a.y};
                        Pt pb{mat[0][0] * bt[t].b.x + mat[0][1] * bt[t].b.y,
                              mat[1][0] * bt[t].b.x + mat[1][1] * bt[t].b.y};
                        Pt pc{mat[0][0] * bt[t].c.x + mat[0][1] * bt[t].c.y,
                              mat[1][0] * bt[t].c.x + mat[1][1] * bt[t].c.y};
                        pt[t].a = pa; pt[t].b = pb; pt[t].c = pc;
                        pt[t].xmin = std::min({pa.x, pb.x, pc.x});
                        pt[t].xmax = std::max({pa.x, pb.x, pc.x});
                        pt[t].ymin = std::min({pa.y, pb.y, pc.y});
                        pt[t].ymax = std::max({pa.y, pb.y, pc.y});
                    }
                }
                active.push_back(a);
            }

            std::sort(active.begin(), active.end(), [&](int32_t i, int32_t j) {
                return ux0[i] < ux0[j];
            });

            const size_t n_act = active.size();
            for (size_t i = 0; i < n_act; ++i) {
                int32_t f1 = active[i];
                double f1_x1 = ux1[f1];
                for (size_t j = i + 1; j < n_act; ++j) {
                    int32_t f2 = active[j];
                    if (ux0[f2] >= f1_x1) break;

                    int32_t lo = (f1 < f2) ? f1 : f2;
                    int32_t hi = (f1 < f2) ? f2 : f1;
                    // Skip pairs sharing >= 1 vertex
                    if (std::binary_search(shared_adj[lo].begin(), shared_adj[lo].end(), hi)) continue;
                    // Expanded Y overlap check
                    if (vy1[lo] + max_shift <= vy0[hi] || vy1[hi] + max_shift <= vy0[lo]) continue;

                    // Compute exact overlapping dz interval in O(1)
                    int32_t dz_lo = static_cast<int32_t>(std::floor((vy0[hi] - vy1[lo]) * inv_z_step)) - 1;
                    int32_t dz_hi = static_cast<int32_t>(std::ceil((vy1[hi] - vy0[lo]) * inv_z_step)) + 1;
                    if (dz_lo < -mid) dz_lo = -mid;
                    if (dz_hi > mid) dz_hi = mid;
                    if (dz_lo > dz_hi) continue;

                    std::fill(tmp_dz.begin(), tmp_dz.end(), 0);
                    bool any_hit = false;
                    bool both_exact = (fstatus[lo] == 1 && fstatus[hi] == 1);

                    for (int32_t dz = dz_lo; dz <= dz_hi; ++dz) {
                        double sh = static_cast<double>(dz) * kProjZStepNorm;
                        if (vy1[lo] + sh <= vy0[hi] || vy1[hi] <= vy0[lo] + sh) continue;
                        if (!both_exact) {
                            unc_items.push_back({az, lo, hi, dz});
                            continue;
                        }
                        double area = poly_overlap_area_shifted(
                            ux0[lo], vy0[lo], ux1[lo], vy1[lo], ptris[lo],
                            ux0[hi], vy0[hi], ux1[hi], vy1[hi], ptris[hi],
                            sh, hi_eps
                        );
                        if (area > hi_eps) {
                            tmp_dz[dz + mid] = 1;
                            any_hit = true;
                        } else if (area > lo_eps) {
                            unc_items.push_back({az, lo, hi, dz});
                        }
                    }

                    if (!any_hit) continue;
                    int32_t ea = face_edge_ids[lo];
                    int32_t eb = face_edge_ids[hi];
                    uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(ea)) << 32) |
                                   static_cast<uint64_t>(static_cast<uint32_t>(eb));
                    raw_keys.push_back(key);
                    if (proj_mode == 0) {
                        for (int32_t d = 0; d < cap; ++d) {
                            raw_rows.push_back(tmp_dz[mid + d] + tmp_dz[mid - d]);
                        }
                    } else {
                        for (int32_t c = 0; c < full_w; ++c) {
                            raw_rows.push_back(tmp_dz[c]);
                        }
                    }
                }
            }
        }

        // Merge sorted keys (summing 45 & 135 deg folded rows for identical (ea, eb) pairs)
        const size_t n_raw = raw_keys.size();
        std::vector<size_t> order(n_raw);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return raw_keys[a] < raw_keys[b];
        });

        // Count unique keys
        int32_t unique_pairs = 0;
        for (size_t i = 0; i < n_raw; ++i) {
            if (i == 0 || raw_keys[order[i]] != raw_keys[order[i - 1]]) {
                unique_pairs++;
            }
        }
        int32_t uc = static_cast<int32_t>(unc_items.size());
        *out_pair_count = unique_pairs;
        *out_unc_count = uc;
        if (unique_pairs > max_pairs || uc > max_unc) {
            return 3;
        }

        int32_t out_idx = -1;
        uint64_t prev_key = 0;
        for (size_t i = 0; i < n_raw; ++i) {
            size_t r = order[i];
            uint64_t key = raw_keys[r];
            const int32_t* src = &raw_rows[r * static_cast<size_t>(out_w)];
            if (out_idx < 0 || key != prev_key) {
                out_idx++;
                prev_key = key;
                out_proj_a[out_idx] = static_cast<int32_t>(key >> 32);
                out_proj_b[out_idx] = static_cast<int32_t>(key & 0xFFFFFFFFULL);
                int32_t* dst = &out_proj_table[static_cast<size_t>(out_idx) * static_cast<size_t>(out_w)];
                for (int32_t c = 0; c < out_w; ++c) dst[c] = src[c];
            } else {
                int32_t* dst = &out_proj_table[static_cast<size_t>(out_idx) * static_cast<size_t>(out_w)];
                for (int32_t c = 0; c < out_w; ++c) dst[c] += src[c];
            }
        }

        for (int32_t i = 0; i < uc; ++i) {
            out_unc_az[i] = unc_items[i].az;
            out_unc_fa[i] = unc_items[i].fa;
            out_unc_fb[i] = unc_items[i].fb;
            out_unc_dz[i] = unc_items[i].dz;
        }
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COOPT_EXPORT std::int32_t coopt_25d_build_proj_csr(
    std::int32_t n_edges,
    std::int32_t n_pairs,
    const std::int32_t* proj_a,
    const std::int32_t* proj_b,
    std::int32_t* out_offsets,
    std::int32_t* out_neighbors,
    std::int32_t* out_rows,
    std::int32_t* out_is_left
) noexcept {
    if (n_edges < 0 || n_pairs < 0 || !out_offsets) return 1;
    if (n_pairs > 0 && (!proj_a || !proj_b || !out_neighbors || !out_rows || !out_is_left)) return 1;
    try {
        std::vector<int32_t> deg(n_edges, 0);
        for (int32_t r = 0; r < n_pairs; ++r) {
            int32_t ea = proj_a[r], eb = proj_b[r];
            if (ea < 0 || ea >= n_edges || eb < 0 || eb >= n_edges) return 1;
            deg[ea]++;
            deg[eb]++;
        }
        out_offsets[0] = 0;
        for (int32_t i = 0; i < n_edges; ++i) {
            out_offsets[i + 1] = out_offsets[i] + deg[i];
        }
        std::vector<int32_t> cursor(out_offsets, out_offsets + n_edges);
        for (int32_t r = 0; r < n_pairs; ++r) {
            int32_t ea = proj_a[r], eb = proj_b[r];
            int32_t pa = cursor[ea]++;
            out_neighbors[pa] = eb;
            out_rows[pa] = r;
            out_is_left[pa] = 1;
            int32_t pb = cursor[eb]++;
            out_neighbors[pb] = ea;
            out_rows[pb] = r;
            out_is_left[pb] = 0;
        }
        return 0;
    } catch (...) {
        return 2;
    }
}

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
) noexcept {
    if (!out_strict_count || !out_cover_only_count || !out_unc_count) return 1;
    if (n_nodes < 0 || m_faces < 0 || area_tol < 0.0) return 1;
    *out_cover_only_count = 0;
    if (m_faces == 0) {
        *out_strict_count = 0;
        *out_unc_count = 0;
        return 0;
    }
    if (!x || !y || !face_offsets || !face_nodes || !out_face_areas) return 1;

    try {
        double gxmin = (n_nodes > 0) ? x[0] : 0.0, gxmax = gxmin;
        double gymin = (n_nodes > 0) ? y[0] : 0.0, gymax = gymin;
        for (int32_t i = 1; i < n_nodes; ++i) {
            if (x[i] < gxmin) gxmin = x[i];
            if (x[i] > gxmax) gxmax = x[i];
            if (y[i] < gymin) gymin = y[i];
            if (y[i] > gymax) gymax = y[i];
        }
        double gspan = std::max({gxmax - gxmin, gymax - gymin, 1e-12});
        double btol = std::max(1e-12, 1e-10 * gspan);

        std::vector<std::vector<Pt>> fpts(m_faces);
        std::vector<std::vector<int32_t>> fmembers_sorted(m_faces);
        std::vector<uint8_t> fstatus(m_faces, 0); // 0=empty/skip, 1=simple valid, 2=uncertain
        std::vector<double> fx0(m_faces), fy0(m_faces), fx1(m_faces), fy1(m_faces);
        std::vector<int32_t> active_faces;
        active_faces.reserve(m_faces);

        for (int32_t a = 0; a < m_faces; ++a) {
            int32_t s = face_offsets[a], e = face_offsets[a + 1];
            if (s < 0 || e < s) return 1;
            out_face_areas[a] = 0.0;
            extract_dedup_ring(x, y, face_nodes, s, e, fpts[a]);
            if (fpts[a].size() < 3) continue;

            fmembers_sorted[a].assign(face_nodes + s, face_nodes + e);
            std::sort(fmembers_sorted[a].begin(), fmembers_sorted[a].end());
            fmembers_sorted[a].erase(
                std::unique(fmembers_sorted[a].begin(), fmembers_sorted[a].end()),
                fmembers_sorted[a].end()
            );

            double x0 = fpts[a][0].x, x1 = x0, y0 = fpts[a][0].y, y1 = y0;
            for (size_t i = 1; i < fpts[a].size(); ++i) {
                if (fpts[a][i].x < x0) x0 = fpts[a][i].x;
                if (fpts[a][i].x > x1) x1 = fpts[a][i].x;
                if (fpts[a][i].y < y0) y0 = fpts[a][i].y;
                if (fpts[a][i].y > y1) y1 = fpts[a][i].y;
            }
            fx0[a] = x0; fy0[a] = y0; fx1[a] = x1; fy1[a] = y1;
            double lspan = std::max(x1 - x0, y1 - y0);
            double abs_area = std::abs(ring_signed_area(fpts[a]));
            if (is_ring_simple_no_self_cross(fpts[a], lspan)) {
                if (abs_area > area_tol) {
                    out_face_areas[a] = abs_area;
                    fstatus[a] = 1;
                } else {
                    out_face_areas[a] = (abs_area > 0.25 * area_tol) ? -1.0 : 0.0;
                    if (abs_area > 0.25 * area_tol) fstatus[a] = 2;
                }
            } else {
                out_face_areas[a] = -1.0;
                fstatus[a] = 2;
            }
            if (fstatus[a] != 0) active_faces.push_back(a);
        }

        if (n_nodes == 0 || active_faces.empty()) {
            *out_strict_count = 0;
            *out_unc_count = 0;
            return 0;
        }

        // Sweep-and-prune: sort active faces by fx0, sort nodes by x
        std::sort(active_faces.begin(), active_faces.end(), [&](int32_t i, int32_t j) {
            return fx0[i] < fx0[j];
        });
        std::vector<int32_t> node_order(n_nodes);
        std::iota(node_order.begin(), node_order.end(), 0);
        std::sort(node_order.begin(), node_order.end(), [&](int32_t i, int32_t j) {
            return x[i] < x[j];
        });

        std::vector<int32_t> strict_n, strict_f;
        std::vector<int32_t> unc_n, unc_f;
        std::vector<int32_t> cur_faces;
        cur_faces.reserve(64);
        size_t f_ptr = 0;
        const size_t n_af = active_faces.size();

        for (int32_t v : node_order) {
            double px = x[v], py = y[v];
            while (f_ptr < n_af && fx0[active_faces[f_ptr]] <= px + btol) {
                int32_t a = active_faces[f_ptr++];
                if (fx1[a] >= px - btol) {
                    cur_faces.push_back(a);
                }
            }
            size_t write_idx = 0;
            for (size_t i = 0; i < cur_faces.size(); ++i) {
                int32_t a = cur_faces[i];
                if (fx1[a] < px - btol) continue;
                cur_faces[write_idx++] = a;
                if (py < fy0[a] - btol || py > fy1[a] + btol) continue;
                const auto& mems = fmembers_sorted[a];
                if (std::binary_search(mems.begin(), mems.end(), v)) continue;

                if (fstatus[a] != 1) {
                    unc_n.push_back(v);
                    unc_f.push_back(a);
                    continue;
                }
                int st = point_in_ring_status({px, py}, fpts[a], fx0[a], fy0[a], fx1[a], fy1[a], btol);
                if (st == 1) {
                    strict_n.push_back(v);
                    strict_f.push_back(a);
                } else if (st == -1) {
                    unc_n.push_back(v);
                    unc_f.push_back(a);
                }
            }
            cur_faces.resize(write_idx);
        }

        int32_t sc = static_cast<int32_t>(strict_n.size());
        int32_t uc = static_cast<int32_t>(unc_n.size());
        *out_strict_count = sc;
        *out_unc_count = uc;
        if (sc > max_strict || uc > max_unc) {
            return 3;
        }
        for (int32_t i = 0; i < sc; ++i) {
            out_strict_node[i] = strict_n[i];
            out_strict_face[i] = strict_f[i];
        }
        for (int32_t i = 0; i < uc; ++i) {
            out_unc_node[i] = unc_n[i];
            out_unc_face[i] = unc_f[i];
        }
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" COOPT_EXPORT std::int32_t coopt_25d_dsatur_coloring(
    std::int32_t n_vertices,
    std::int32_t n_edges,
    const std::int32_t* edge_u,
    const std::int32_t* edge_v,
    std::int32_t* out_colors
) noexcept {
    if (n_vertices < 0 || n_edges < 0) return 1;
    if (n_vertices == 0) return 0;
    if (!out_colors) return 1;
    if (n_edges > 0 && (!edge_u || !edge_v)) return 1;

    try {
        std::vector<std::vector<int32_t>> adj(n_vertices);
        for (int32_t i = 0; i < n_edges; ++i) {
            int32_t u = edge_u[i], v = edge_v[i];
            if (u < 0 || u >= n_vertices || v < 0 || v >= n_vertices) return 1;
            if (u == v) continue;
            adj[u].push_back(v);
            adj[v].push_back(u);
        }

        std::vector<int32_t> deg(n_vertices);
        std::vector<int32_t> sat(n_vertices, 0);
        std::vector<int32_t> colors(n_vertices, -1);
        std::vector<uint64_t> mask64(n_vertices, 0ULL);
        std::vector<std::vector<uint64_t>> extra_masks(n_vertices);

        struct HeapItem {
            int32_t sat;
            int32_t deg;
            int32_t neg_u;
            bool operator<(const HeapItem& o) const noexcept {
                if (sat != o.sat) return sat < o.sat;
                if (deg != o.deg) return deg < o.deg;
                return neg_u < o.neg_u;
            }
        };
        std::priority_queue<HeapItem> pq;
        for (int32_t u = 0; u < n_vertices; ++u) {
            deg[u] = static_cast<int32_t>(adj[u].size());
            pq.push({0, deg[u], -u});
        }

        auto has_color = [&](int32_t v, int32_t c) -> bool {
            if (c < 64) return ((mask64[v] >> c) & 1ULL) != 0ULL;
            size_t word = static_cast<size_t>((c - 64) >> 6);
            if (word >= extra_masks[v].size()) return false;
            return ((extra_masks[v][word] >> (c & 63)) & 1ULL) != 0ULL;
        };
        auto add_color = [&](int32_t v, int32_t c) -> bool {
            if (c < 64) {
                uint64_t bit = 1ULL << c;
                if (mask64[v] & bit) return false;
                mask64[v] |= bit;
                return true;
            }
            size_t word = static_cast<size_t>((c - 64) >> 6);
            if (word >= extra_masks[v].size()) extra_masks[v].resize(word + 1, 0ULL);
            uint64_t bit = 1ULL << (c & 63);
            if (extra_masks[v][word] & bit) return false;
            extra_masks[v][word] |= bit;
            return true;
        };
        auto smallest_free_color = [&](int32_t u) -> int32_t {
            if (mask64[u] != ~0ULL) {
                return static_cast<int32_t>(__builtin_ctzll(~mask64[u]));
            }
            const auto& em = extra_masks[u];
            for (size_t w = 0; w < em.size(); ++w) {
                if (em[w] != ~0ULL) {
                    return static_cast<int32_t>(64 + w * 64 + static_cast<size_t>(__builtin_ctzll(~em[w])));
                }
            }
            return static_cast<int32_t>(64 + em.size() * 64);
        };

        int32_t colored = 0;
        while (colored < n_vertices && !pq.empty()) {
            HeapItem top = pq.top();
            pq.pop();
            int32_t u = -top.neg_u;
            if (colors[u] != -1 || top.sat != sat[u]) continue;

            int32_t c = smallest_free_color(u);
            colors[u] = c;
            colored++;

            for (int32_t v : adj[u]) {
                if (colors[v] != -1) continue;
                if (add_color(v, c)) {
                    sat[v]++;
                    pq.push({sat[v], deg[v], -v});
                }
            }
        }
        for (int32_t u = 0; u < n_vertices; ++u) {
            out_colors[u] = (colors[u] >= 0) ? colors[u] : 0;
        }
        return 0;
    } catch (...) {
        return 2;
    }
}
