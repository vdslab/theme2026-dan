// C++17 geometry kernel for Level 1 Monotonic Relaxation XY Repair (C2+).
//
// Enforces 5 hard constraints on every accepted move:
//   (i)   Monotonic non-increasing overlaps: C_after <= C_before (0 new overlaps).
//   (ii)  Zero new non-member containments (both covers and contains).
//   (iii) Bounded mental-map displacement ||x_v - x_v^0|| <= r_max * span_core
//         and minimum vertex separation floor.
//   (iv)  Simple valid polygons, area ratio in [area_ratio_min, area_ratio_max],
//         minimum interior angle floor (12 deg or (1 - angle_tol) * base_angle).
//   (v)   Area expansion penalty above area_penalty_thresh (1.35) in composite objective.
//
// Implements 3 move operators:
//   Op 1: Single-vertex multi-direction move (0-shared separation, FI escape,
//         shape/angle gradient, regular-polygon target, centroid, compass).
//   Op 2: Boundary vertex order local safe 2-opt / starrize (zero displacement).
//   Op 3: Small-group (2-4 vertex) cooperative cluster translation, micro-scale,
//         and micro-rotation.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _WIN32
#define XY_EXPORT extern "C" __declspec(dllexport)
#else
#define XY_EXPORT extern "C"
#endif

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kRadToDeg = 180.0 / kPi;
constexpr double kDegToRad = kPi / 180.0;
// Conservative safety margins vs Shapely's 1e-9 area threshold and exact predicates.
constexpr double kNewOverlapEps = 2e-10;
constexpr double kKeepOverlapEps = 5e-10;
constexpr double kBoundaryEpsSq = 1e-18;      // dist <= 1e-9 treated as boundary/covered
constexpr double kStrictInteriorEpsSq = 1e-22; // dist > 1e-11 inside treated as strict contains
constexpr double kMinEdgeLen = 1e-7;
constexpr double kAcceptEps = 1e-9;

struct Pt {
    double x;
    double y;
};

struct BBox {
    double xmin, ymin, xmax, ymax;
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

inline Pt closest_point_on_segment(const Pt& p, const Pt& a, const Pt& b) {
    double vx = b.x - a.x;
    double vy = b.y - a.y;
    double len2 = vx * vx + vy * vy;
    if (len2 <= 1e-30) return a;
    double t = ((p.x - a.x) * vx + (p.y - a.y) * vy) / len2;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    return {a.x + t * vx, a.y + t * vy};
}

inline bool segments_intersect_or_touch(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    double ab_xmin = std::min(a.x, b.x) - 1e-10;
    double ab_xmax = std::max(a.x, b.x) + 1e-10;
    double cd_xmin = std::min(c.x, d.x);
    double cd_xmax = std::max(c.x, d.x);
    if (ab_xmax < cd_xmin || cd_xmax < ab_xmin) return false;
    double ab_ymin = std::min(a.y, b.y) - 1e-10;
    double ab_ymax = std::max(a.y, b.y) + 1e-10;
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
    // Check touching / near-touching endpoints against opposite segment.
    constexpr double kTouchSq = 1e-19;
    if (point_segment_dist_sq(c, a, b) <= kTouchSq) return true;
    if (point_segment_dist_sq(d, a, b) <= kTouchSq) return true;
    if (point_segment_dist_sq(a, c, d) <= kTouchSq) return true;
    if (point_segment_dist_sq(b, c, d) <= kTouchSq) return true;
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

inline bool is_simple_ring(const std::vector<Pt>& pts) {
    const size_t n = pts.size();
    if (n < 3) return false;
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = pts[i];
        const Pt& b = pts[(i + 1) % n];
        if (dist_sq(a, b) <= kMinEdgeLen * kMinEdgeLen) return false;
        for (size_t j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1) continue;
            if (segments_intersect_or_touch(a, b, pts[j], pts[(j + 1) % n])) {
                return false;
            }
        }
    }
    return true;
}

struct FaceEval {
    double reg;
    double perim;
    double area;
    double sa;
    double min_elen;
    double min_angle_deg;
    double max_angle_deg;
    Pt centroid;
    BBox bbox;
};

inline FaceEval eval_ring_metrics(const std::vector<Pt>& pts) {
    FaceEval ev{};
    const size_t n = pts.size();
    if (n < 3) return ev;

    double sa = 0.0;
    double perim = 0.0;
    double min_elen = std::numeric_limits<double>::infinity();
    double xmin = pts[0].x, xmax = pts[0].x, ymin = pts[0].y, ymax = pts[0].y;
    double cx_num = 0.0, cy_num = 0.0;

    for (size_t i = 0; i < n; ++i) {
        const Pt& p = pts[i];
        const Pt& q = pts[(i + 1) % n];
        if (p.x < xmin) xmin = p.x;
        if (p.x > xmax) xmax = p.x;
        if (p.y < ymin) ymin = p.y;
        if (p.y > ymax) ymax = p.y;
        double cr = p.x * q.y - p.y * q.x;
        sa += cr;
        cx_num += (p.x + q.x) * cr;
        cy_num += (p.y + q.y) * cr;
        double dx = q.x - p.x;
        double dy = q.y - p.y;
        double el = std::sqrt(dx * dx + dy * dy);
        perim += el;
        if (el < min_elen) min_elen = el;
    }
    sa *= 0.5;
    double area = std::abs(sa);
    double denom = std::max(4.0 * static_cast<double>(n) * std::tan(kPi / static_cast<double>(n)) * area, 1e-15);
    ev.reg = (perim * perim) / denom;
    ev.perim = perim;
    ev.area = area;
    ev.sa = sa;
    ev.min_elen = min_elen;
    ev.bbox = {xmin, ymin, xmax, ymax};
    if (area > 1e-12) {
        ev.centroid = {cx_num / (6.0 * sa), cy_num / (6.0 * sa)};
    } else {
        double sx = 0.0, sy = 0.0;
        for (const auto& p : pts) { sx += p.x; sy += p.y; }
        ev.centroid = {sx / n, sy / n};
    }

    // Interior angles (CCW normalized).
    double min_ang = 360.0;
    double max_ang = 0.0;
    if (min_elen <= 1e-12) {
        ev.min_angle_deg = 0.0;
        ev.max_angle_deg = 360.0;
        return ev;
    }
    const bool ccw = (sa >= 0.0);
    for (size_t i = 0; i < n; ++i) {
        const Pt& curr = pts[i];
        const Pt& prev_p = ccw ? pts[(i + n - 1) % n] : pts[(i + 1) % n];
        const Pt& next_p = ccw ? pts[(i + 1) % n] : pts[(i + n - 1) % n];
        double vx_prev = prev_p.x - curr.x;
        double vy_prev = prev_p.y - curr.y;
        double vx_next = next_p.x - curr.x;
        double vy_next = next_p.y - curr.y;
        double ang_next = std::atan2(vy_next, vx_next);
        double ang_prev = std::atan2(vy_prev, vx_prev);
        double diff = std::fmod(ang_prev - ang_next, 2.0 * kPi);
        if (diff < 0.0) diff += 2.0 * kPi;
        if (diff <= 1e-12) diff = 2.0 * kPi;
        double deg = diff * kRadToDeg;
        if (deg < min_ang) min_ang = deg;
        if (deg > max_ang) max_ang = deg;
    }
    ev.min_angle_deg = min_ang;
    ev.max_angle_deg = max_ang;
    return ev;
}

inline bool point_in_tri_inclusive(const Pt& p, const Pt& a, const Pt& b, const Pt& c) {
    double c1 = cross2(a, b, p);
    double c2 = cross2(b, c, p);
    double c3 = cross2(c, a, p);
    return (c1 >= -1e-13 && c2 >= -1e-13 && c3 >= -1e-13);
}

// Ear-clipping triangulation of a simple polygon ring (any orientation).
// Returns false if triangulation fails or area does not match.
inline bool triangulate_simple_ring(const std::vector<Pt>& raw_pts, double expected_area, std::vector<Tri>& out_tris) {
    out_tris.clear();
    const size_t n = raw_pts.size();
    if (n < 3 || expected_area <= 1e-14) return false;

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
    while (idx.size() > 3 && guard-- > 0) {
        const size_t m = idx.size();
        int ear_pos = -1;
        bool collinear_ear = false;

        // First pass: look for a strictly convex ear.
        for (size_t i = 0; i < m; ++i) {
            int ip = idx[(i + m - 1) % m];
            int ic = idx[i];
            int in = idx[(i + 1) % m];
            const Pt& a = pts[ip];
            const Pt& b = pts[ic];
            const Pt& c = pts[in];
            double cr = cross2(a, b, c);
            if (cr <= 1e-14) continue;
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

        // Second pass: handle collinear vertex (180 deg) if needed.
        if (ear_pos < 0) {
            for (size_t i = 0; i < m; ++i) {
                int ip = idx[(i + m - 1) % m];
                int ic = idx[i];
                int in = idx[(i + 1) % m];
                double cr = cross2(pts[ip], pts[ic], pts[in]);
                if (std::abs(cr) <= 1e-12) {
                    ear_pos = static_cast<int>(i);
                    collinear_ear = true;
                    break;
                }
            }
        }

        if (ear_pos < 0) {
            return false;
        }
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
        if (cr < -1e-12) return false;
        if (cr > 1e-14) {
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

    if (std::abs(area_sum - expected_area) > 1e-5 * std::max(1.0, expected_area)) {
        return false;
    }
    return !out_tris.empty();
}

// Exact Sutherland-Hodgman intersection area of two CCW triangles.
inline double tri_tri_intersect_area(const Tri& t1, const Tri& t2) {
    if (t1.xmax <= t2.xmin || t2.xmax <= t1.xmin || t1.ymax <= t2.ymin || t2.ymax <= t1.ymin) {
        return 0.0;
    }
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

inline double poly_overlap_area(
    const BBox& b1, const std::vector<Tri>& tris1,
    const BBox& b2, const std::vector<Tri>& tris2,
    double stop_thresh
) {
    double ix0 = std::max(b1.xmin, b2.xmin);
    double ix1 = std::min(b1.xmax, b2.xmax);
    if (ix1 <= ix0) return 0.0;
    double iy0 = std::max(b1.ymin, b2.ymin);
    double iy1 = std::min(b1.ymax, b2.ymax);
    if (iy1 <= iy0) return 0.0;

    // Fast path for small polygons (no temporary filtering needed)
    if (tris1.size() <= 4 && tris2.size() <= 4) {
        double total = 0.0;
        for (const auto& t1 : tris1) {
            if (t1.xmax <= ix0 || ix1 <= t1.xmin || t1.ymax <= iy0 || iy1 <= t1.ymin) continue;
            for (const auto& t2 : tris2) {
                total += tri_tri_intersect_area(t1, t2);
                if (stop_thresh > 0.0 && total > stop_thresh) return total;
            }
        }
        return total;
    }

    // Filter triangles of larger polygons to the intersection BBox (massive speedup on k=15..75)
    int idx2[128];
    int n2 = 0;
    const int m2 = static_cast<int>(tris2.size());
    if (m2 <= 128) {
        for (int j = 0; j < m2; ++j) {
            const Tri& t2 = tris2[j];
            if (t2.xmax <= ix0 || ix1 <= t2.xmin || t2.ymax <= iy0 || iy1 <= t2.ymin) continue;
            idx2[n2++] = j;
        }
        if (n2 == 0) return 0.0;
        double total = 0.0;
        for (const auto& t1 : tris1) {
            if (t1.xmax <= ix0 || ix1 <= t1.xmin || t1.ymax <= iy0 || iy1 <= t1.ymin) continue;
            for (int k = 0; k < n2; ++k) {
                total += tri_tri_intersect_area(t1, tris2[idx2[k]]);
                if (stop_thresh > 0.0 && total > stop_thresh) return total;
            }
        }
        return total;
    }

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

struct PipResult {
    bool in_ray;
    double min_edge_dist_sq;
    Pt nearest_boundary_pt;
};

inline PipResult point_in_ring(const Pt& p, const std::vector<Pt>& ring, const BBox& bb) {
    PipResult res{false, std::numeric_limits<double>::infinity(), p};
    constexpr double kPad = 1e-8;
    if (p.x < bb.xmin - kPad || p.x > bb.xmax + kPad || p.y < bb.ymin - kPad || p.y > bb.ymax + kPad) {
        return res;
    }
    const size_t n = ring.size();
    bool inside = false;
    double best_d2 = std::numeric_limits<double>::infinity();
    Pt best_pt = p;
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = ring[i];
        const Pt& b = ring[(i + 1) % n];
        Pt cp = closest_point_on_segment(p, a, b);
        double d2 = dist_sq(p, cp);
        if (d2 < best_d2) {
            best_d2 = d2;
            best_pt = cp;
        }
        if ((a.y > p.y) != (b.y > p.y)) {
            double x_int = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if (p.x < x_int) inside = !inside;
        }
    }
    res.in_ray = inside;
    res.min_edge_dist_sq = best_d2;
    res.nearest_boundary_pt = best_pt;
    return res;
}

inline bool is_covered_conservative(const PipResult& r) {
    return r.in_ray || (r.min_edge_dist_sq <= kBoundaryEpsSq);
}

inline bool is_contained_conservative(const PipResult& r) {
    // Strictly inside (not sitting on an untouched boundary segment).
    return r.in_ray && (r.min_edge_dist_sq > kStrictInteriorEpsSq);
}

// Starrize ring around convex hull area centroid (matching solve_polygon_layout.starrize).
inline std::vector<int32_t> starrize_ring_nodes(
    const std::vector<int32_t>& ring,
    const std::vector<double>& x,
    const std::vector<double>& y
) {
    const size_t n = ring.size();
    if (n < 3) return ring;

    // Monotone chain convex hull on unique coords.
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        int ua = ring[a], ub = ring[b];
        if (x[ua] != x[ub]) return x[ua] < x[ub];
        if (y[ua] != y[ub]) return y[ua] < y[ub];
        return ua < ub;
    });

    auto turn = [&](int a, int b, int c) {
        int ua = ring[a], ub = ring[b], uc = ring[c];
        return (x[ub] - x[ua]) * (y[uc] - y[ua]) - (y[ub] - y[ua]) * (x[uc] - x[ua]);
    };

    std::vector<int> lower, upper;
    for (int i : idx) {
        while (lower.size() > 1 && turn(lower[lower.size() - 2], lower.back(), i) <= 0.0) {
            lower.pop_back();
        }
        lower.push_back(i);
    }
    for (auto it = idx.rbegin(); it != idx.rend(); ++it) {
        int i = *it;
        while (upper.size() > 1 && turn(upper[upper.size() - 2], upper.back(), i) <= 0.0) {
            upper.pop_back();
        }
        upper.push_back(i);
    }
    std::vector<int> hull;
    if (lower.size() >= 1) hull.insert(hull.end(), lower.begin(), lower.end() - 1);
    if (upper.size() >= 1) hull.insert(hull.end(), upper.begin(), upper.end() - 1);

    double cx = 0.0, cy = 0.0;
    if (hull.size() >= 3) {
        double twice_area = 0.0;
        double sx = 0.0, sy = 0.0;
        for (size_t i = 0; i < hull.size(); ++i) {
            int ua = ring[hull[i]];
            int ub = ring[hull[(i + 1) % hull.size()]];
            double cr = x[ua] * y[ub] - x[ub] * y[ua];
            twice_area += cr;
            sx += (x[ua] + x[ub]) * cr;
            sy += (y[ua] + y[ub]) * cr;
        }
        if (std::abs(twice_area) > 1e-12) {
            cx = sx / (3.0 * twice_area);
            cy = sy / (3.0 * twice_area);
        } else {
            for (int32_t u : ring) { cx += x[u]; cy += y[u]; }
            cx /= n; cy /= n;
        }
    } else {
        for (int32_t u : ring) { cx += x[u]; cy += y[u]; }
        cx /= n; cy /= n;
    }

    std::vector<int32_t> sorted = ring;
    std::sort(sorted.begin(), sorted.end(), [&](int32_t ua, int32_t ub) {
        double dxa = x[ua] - cx, dya = y[ua] - cy;
        double dxb = x[ub] - cx, dyb = y[ub] - cy;
        double aa = std::atan2(dya, dxa);
        double ab = std::atan2(dyb, dxb);
        if (std::abs(aa - ab) > 1e-12) return aa < ab;
        double ra = dxa * dxa + dya * dya;
        double rb = dxb * dxb + dyb * dyb;
        if (std::abs(ra - rb) > 1e-12) return ra < rb;
        return ua < ub;
    });
    return sorted;
}

inline uint64_t pair_key(int32_t a, int32_t b) {
    if (a > b) std::swap(a, b);
    return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) | static_cast<uint32_t>(b);
}

} // namespace

struct RepairInput {
    int32_t n_nodes;
    int32_t m_faces;
    const double* x0;
    const double* y0;
    const int32_t* face_offsets;
    const int32_t* face_nodes;

    int32_t init_ov_count;
    const int32_t* init_ov_left;
    const int32_t* init_ov_right;
    const int32_t* init_ov_zero_shared;

    int32_t init_cov_count;
    const int32_t* init_cov_face;
    const int32_t* init_cov_node;

    int32_t init_con_count;
    const int32_t* init_con_face;
    const int32_t* init_con_node;

    double r_max;
    double span_core;
    double min_dist_floor;
    double area_ratio_min;
    double area_ratio_max;
    double area_penalty_thresh;
    double angle_floor_deg;
    double angle_tol;
    double angle_target_deg;

    double w_ov0;
    double w_ov_shared;
    double w_fi;
    double w_reg;
    double w_ang;
    double w_anch;
    double w_area;

    int32_t max_sweeps;
    double time_budget;
    int32_t enable_op1;
    int32_t enable_op2;
    int32_t enable_op3;
};

struct RepairOutput {
    double* out_x;
    double* out_y;
    int32_t* out_face_nodes;

    int32_t sweeps_completed;
    int32_t op1_accepted;
    int32_t op2_accepted;
    int32_t op3_accepted;
    int32_t op1_attempted;
    int32_t op2_attempted;
    int32_t op3_attempted;

    double energy_before;
    double energy_after;
    int32_t ov0_before;
    int32_t ov0_after;
    int32_t ov_all_before;
    int32_t ov_all_after;
    int32_t cov_before;
    int32_t cov_after;
    int32_t con_before;
    int32_t con_after;
    double elapsed_seconds;
};

namespace {

class MonotonicRepairEngine {
public:
    const RepairInput& in;
    int32_t N, M;
    std::vector<double> x0, y0, x, y;
    std::vector<std::vector<int32_t>> rings;
    std::vector<std::unordered_set<int32_t>> member_sets;
    std::vector<std::vector<int32_t>> inc_faces;
    std::vector<std::vector<int32_t>> nbr_nodes;

    // Base face properties
    std::vector<double> base_area, base_reg, base_angle, angle_floor;
    // Current face properties
    std::vector<double> curr_area, curr_reg, curr_angle;
    std::vector<Pt> curr_centroid;
    std::vector<double> bx0, by0, bx1, by1; // SoA bboxes for fast scan
    std::vector<std::vector<Pt>> curr_ring_pts;
    std::vector<std::vector<Tri>> curr_tris;

    // Overlap state
    std::unordered_map<uint64_t, int32_t> init_ov_map; // key -> is_zero_shared (0/1)
    std::vector<std::vector<int32_t>> init_ov_adj;
    std::vector<std::unordered_set<int32_t>> curr_ov_adj;
    int32_t ov0_count = 0;
    int32_t ov_shared_count = 0;

    // Containment state (covers & contains)
    std::vector<std::unordered_set<int32_t>> init_cov_by_face;
    std::vector<std::unordered_set<int32_t>> init_con_by_face;
    std::vector<std::unordered_set<int32_t>> curr_cov_by_face;
    std::vector<std::unordered_set<int32_t>> curr_con_by_face;
    std::vector<std::unordered_set<int32_t>> curr_cov_by_node;
    std::vector<std::unordered_set<int32_t>> curr_con_by_node;
    int32_t cov_count = 0;
    int32_t con_count = 0;

    // Per-pair initial distance floor for pairs starting below min_dist_floor
    double min_dist_floor_sq = 0.0;
    double max_disp_sq = 0.0;
    double inv_span_sq = 1.0;

    // Shared-edge 2-vertex clusters and small-face 3-4 vertex clusters
    std::vector<std::pair<int32_t, int32_t>> shared_edges;
    std::vector<int32_t> small_faces;

    // Reusable stamp arrays to eliminate per-move hash-set allocations
    std::vector<int32_t> face_mark;
    std::vector<int32_t> face_local_idx;
    std::vector<int32_t> face_chk_mark;
    std::vector<int32_t> node_chk_mark;
    int32_t mark_stamp = 1;
    int32_t face_chk_stamp = 1;
    int32_t node_chk_stamp = 1;

    // Stats
    int32_t op1_acc = 0, op2_acc = 0, op3_acc = 0;
    int32_t op1_att = 0, op2_att = 0, op3_att = 0;

    std::chrono::steady_clock::time_point t_start;

    explicit MonotonicRepairEngine(const RepairInput& input) : in(input), N(input.n_nodes), M(input.m_faces) {
        t_start = std::chrono::steady_clock::now();
        x0.assign(in.x0, in.x0 + N);
        y0.assign(in.y0, in.y0 + N);
        x = x0;
        y = y0;

        double span = std::max(in.span_core, 1e-9);
        inv_span_sq = 1.0 / (span * span);
        double max_disp = in.r_max * span * (1.0 - 1e-6);
        max_disp_sq = max_disp * max_disp;
        min_dist_floor_sq = in.min_dist_floor * in.min_dist_floor;

        rings.resize(M);
        member_sets.resize(M);
        inc_faces.resize(N);
        face_mark.assign(M, 0);
        face_local_idx.assign(M, -1);
        face_chk_mark.assign(M, 0);
        node_chk_mark.assign(N, 0);

        for (int32_t f = 0; f < M; ++f) {
            int32_t s = in.face_offsets[f];
            int32_t e = in.face_offsets[f + 1];
            rings[f].assign(in.face_nodes + s, in.face_nodes + e);
            for (int32_t u : rings[f]) {
                member_sets[f].insert(u);
                inc_faces[u].push_back(f);
            }
            if (rings[f].size() == 3 || rings[f].size() == 4) {
                small_faces.push_back(f);
            }
        }

        // Neighbor vertices along polygon boundaries & shared edges
        std::vector<std::unordered_set<int32_t>> nbr_sets(N);
        std::unordered_map<uint64_t, int32_t> edge_face_counts;
        for (int32_t f = 0; f < M; ++f) {
            const auto& r = rings[f];
            const size_t k = r.size();
            for (size_t i = 0; i < k; ++i) {
                int32_t u = r[i];
                int32_t v = r[(i + 1) % k];
                nbr_sets[u].insert(v);
                nbr_sets[v].insert(u);
                edge_face_counts[pair_key(u, v)] += 1;
            }
        }
        nbr_nodes.resize(N);
        for (int32_t u = 0; u < N; ++u) {
            nbr_nodes[u].assign(nbr_sets[u].begin(), nbr_sets[u].end());
            std::sort(nbr_nodes[u].begin(), nbr_nodes[u].end());
        }
        for (const auto& kv : edge_face_counts) {
            int32_t u = static_cast<int32_t>(kv.first >> 32);
            int32_t v = static_cast<int32_t>(kv.first & 0xFFFFFFFFu);
            if (kv.second >= 2) {
                shared_edges.push_back({u, v});
            }
        }
        std::sort(shared_edges.begin(), shared_edges.end());

        // Evaluate initial geometry
        base_area.resize(M);
        base_reg.resize(M);
        base_angle.resize(M);
        angle_floor.resize(M);
        curr_area.resize(M);
        curr_reg.resize(M);
        curr_angle.resize(M);
        curr_centroid.resize(M);
        bx0.resize(M); by0.resize(M); bx1.resize(M); by1.resize(M);
        curr_ring_pts.resize(M);
        curr_tris.resize(M);

        for (int32_t f = 0; f < M; ++f) {
            build_ring_pts(f, rings[f], curr_ring_pts[f]);
            FaceEval ev = eval_ring_metrics(curr_ring_pts[f]);
            base_area[f] = curr_area[f] = ev.area;
            base_reg[f] = curr_reg[f] = ev.reg;
            base_angle[f] = curr_angle[f] = ev.min_angle_deg;
            if (ev.min_angle_deg >= in.angle_floor_deg) {
                angle_floor[f] = in.angle_floor_deg;
            } else {
                angle_floor[f] = ev.min_angle_deg * (1.0 - in.angle_tol);
            }
            curr_centroid[f] = ev.centroid;
            bx0[f] = ev.bbox.xmin; by0[f] = ev.bbox.ymin;
            bx1[f] = ev.bbox.xmax; by1[f] = ev.bbox.ymax;
            triangulate_simple_ring(curr_ring_pts[f], ev.area, curr_tris[f]);
        }

        // Initial overlaps (provided by exact Shapely STRtree)
        init_ov_adj.resize(M);
        curr_ov_adj.resize(M);
        init_ov_map.reserve(static_cast<size_t>(in.init_ov_count) * 2 + 16);
        for (int32_t i = 0; i < in.init_ov_count; ++i) {
            int32_t a = in.init_ov_left[i];
            int32_t b = in.init_ov_right[i];
            int32_t z0 = in.init_ov_zero_shared[i];
            uint64_t key = pair_key(a, b);
            init_ov_map[key] = z0;
            init_ov_adj[a].push_back(b);
            init_ov_adj[b].push_back(a);
            curr_ov_adj[a].insert(b);
            curr_ov_adj[b].insert(a);
            if (z0) ov0_count++;
            else ov_shared_count++;
        }

        // Initial non-member covers & contains (provided by exact Shapely STRtree)
        init_cov_by_face.resize(M);
        init_con_by_face.resize(M);
        curr_cov_by_face.resize(M);
        curr_con_by_face.resize(M);
        curr_cov_by_node.resize(N);
        curr_con_by_node.resize(N);

        for (int32_t i = 0; i < in.init_cov_count; ++i) {
            int32_t f = in.init_cov_face[i];
            int32_t v = in.init_cov_node[i];
            init_cov_by_face[f].insert(v);
            curr_cov_by_face[f].insert(v);
            curr_cov_by_node[v].insert(f);
            cov_count++;
        }
        for (int32_t i = 0; i < in.init_con_count; ++i) {
            int32_t f = in.init_con_face[i];
            int32_t v = in.init_con_node[i];
            init_con_by_face[f].insert(v);
            curr_con_by_face[f].insert(v);
            curr_con_by_node[v].insert(f);
            con_count++;
        }
    }

    inline double elapsed_sec() const {
        auto now = std::chrono::steady_clock::now();
        return std::chrono::duration<double>(now - t_start).count();
    }

    inline bool timed_out() const {
        return in.time_budget > 0.0 && elapsed_sec() >= in.time_budget;
    }

    inline void build_ring_pts(int32_t /*f*/, const std::vector<int32_t>& r, std::vector<Pt>& pts) const {
        pts.resize(r.size());
        for (size_t i = 0; i < r.size(); ++i) {
            pts[i] = {x[r[i]], y[r[i]]};
        }
    }

    inline double face_shape_energy(int32_t f, double reg, double area, double min_ang) const {
        double e = in.w_reg * reg;
        if (min_ang < in.angle_target_deg) {
            double d = in.angle_target_deg - min_ang;
            e += in.w_ang * d * d;
        }
        double ar = area / std::max(base_area[f], 1e-15);
        if (ar > in.area_penalty_thresh) {
            double ex = ar - in.area_penalty_thresh;
            e += in.w_area * ex * ex;
        }
        return e;
    }

    inline double node_anch_energy(int32_t u, double ux, double uy) const {
        double dx = ux - x0[u];
        double dy = uy - y0[u];
        return in.w_anch * (dx * dx + dy * dy) * inv_span_sq;
    }

    double total_energy() const {
        double e = in.w_ov0 * static_cast<double>(ov0_count)
                 + in.w_ov_shared * static_cast<double>(ov_shared_count)
                 + in.w_fi * static_cast<double>(cov_count + con_count);
        for (int32_t f = 0; f < M; ++f) {
            e += face_shape_energy(f, curr_reg[f], curr_area[f], curr_angle[f]);
        }
        for (int32_t u = 0; u < N; ++u) {
            e += node_anch_energy(u, x[u], y[u]);
        }
        return e;
    }

    // Check vertex separation floor for moving vertices S against all other vertices.
    bool check_vertex_distances(
        const std::vector<int32_t>& moved_nodes,
        const std::vector<double>& old_x,
        const std::vector<double>& old_y
    ) const {
        for (size_t idx_i = 0; idx_i < moved_nodes.size(); ++idx_i) {
            int32_t u = moved_nodes[idx_i];
            double ux = x[u], uy = y[u];
            // Check displacement bound (Constraint iii)
            double d0x = ux - x0[u], d0y = uy - y0[u];
            if (d0x * d0x + d0y * d0y > max_disp_sq) return false;

            double oux = old_x[idx_i], ouy = old_y[idx_i];
            for (int32_t v = 0; v < N; ++v) {
                if (v == u) continue;
                double dx = ux - x[v];
                double dy = uy - y[v];
                double d2 = dx * dx + dy * dy;
                if (d2 < min_dist_floor_sq) {
                    // Check if pair (u, v) was ALREADY below floor before this move.
                    // Never allow an already-close pair to get closer than current distance!
                    double ovx = x[v], ovy = y[v];
                    // If v also moved, use v's pre-move coordinate for old distance.
                    for (size_t idx_j = 0; idx_j < moved_nodes.size(); ++idx_j) {
                        if (moved_nodes[idx_j] == v) {
                            ovx = old_x[idx_j];
                            ovy = old_y[idx_j];
                            break;
                        }
                    }
                    double odx = oux - ovx, ody = ouy - ovy;
                    double od2 = odx * odx + ody * ody;
                    if (od2 >= min_dist_floor_sq) {
                        return false; // Violated floor for a pair that was >= floor
                    }
                    if (d2 < od2 - 1e-18) {
                        return false; // Worsened an already-close pair
                    }
                }
            }
        }
        return true;
    }

    // Core validator & committer for any move changing a set of nodes and/or face rings.
    bool try_commit_change(
        const std::vector<int32_t>& moved_nodes,
        const std::vector<Pt>& cand_pts,
        int32_t reordered_face,                       // -1 if none
        const std::vector<int32_t>* reordered_ring    // nullptr if none
    ) {
        for (const auto& pt : cand_pts) {
            if (!std::isfinite(pt.x) || !std::isfinite(pt.y)) return false;
        }

        // Save old coordinates and apply candidate coordinates.
        std::vector<double> old_x(moved_nodes.size()), old_y(moved_nodes.size());
        double delta_anch = 0.0;
        for (size_t i = 0; i < moved_nodes.size(); ++i) {
            int32_t u = moved_nodes[i];
            old_x[i] = x[u];
            old_y[i] = y[u];
            delta_anch += node_anch_energy(u, cand_pts[i].x, cand_pts[i].y)
                        - node_anch_energy(u, x[u], y[u]);
            x[u] = cand_pts[i].x;
            y[u] = cand_pts[i].y;
        }

        auto rollback_coords = [&]() {
            for (size_t i = 0; i < moved_nodes.size(); ++i) {
                int32_t u = moved_nodes[i];
                x[u] = old_x[i];
                y[u] = old_y[i];
            }
        };

        // Constraint (iii): displacement bound + vertex distance floor
        if (!moved_nodes.empty() && !check_vertex_distances(moved_nodes, old_x, old_y)) {
            rollback_coords();
            return false;
        }

        // Collect unique affected faces F(S)
        int32_t stamp = ++mark_stamp;
        std::vector<int32_t> aff_faces;
        for (int32_t u : moved_nodes) {
            for (int32_t f : inc_faces[u]) {
                if (face_mark[f] != stamp) {
                    face_mark[f] = stamp;
                    aff_faces.push_back(f);
                }
            }
        }
        if (reordered_face >= 0 && face_mark[reordered_face] != stamp) {
            face_mark[reordered_face] = stamp;
            aff_faces.push_back(reordered_face);
        }
        if (aff_faces.empty()) {
            rollback_coords();
            return false;
        }

        // Constraint (iv): evaluate geometry, area bounds, angle floor, simplicity, triangulation.
        const size_t nf = aff_faces.size();
        std::vector<FaceEval> new_evals(nf);
        std::vector<std::vector<Pt>> new_ring_pts(nf);
        std::vector<std::vector<Tri>> new_tris(nf);
        double delta_shape = 0.0;
        bool has_any_ov_or_fi = false;

        for (size_t i = 0; i < nf; ++i) {
            int32_t f = aff_faces[i];
            const auto& r = (f == reordered_face && reordered_ring != nullptr) ? *reordered_ring : rings[f];
            build_ring_pts(f, r, new_ring_pts[i]);
            FaceEval ev = eval_ring_metrics(new_ring_pts[i]);
            if (ev.area <= 1e-12 || ev.min_elen <= kMinEdgeLen) {
                rollback_coords();
                return false;
            }
            double ar = ev.area / std::max(base_area[f], 1e-15);
            if (ar < in.area_ratio_min || ar > in.area_ratio_max) {
                rollback_coords();
                return false;
            }
            if (ev.min_angle_deg < angle_floor[f] || ev.max_angle_deg >= 359.99) {
                rollback_coords();
                return false;
            }
            // Soft cap against runaway individual regularity blow-up.
            double reg_cap = std::max({curr_reg[f] * 1.4, base_reg[f] * 1.5, 3.0});
            if (ev.reg > reg_cap) {
                rollback_coords();
                return false;
            }
            if (!is_simple_ring(new_ring_pts[i])) {
                rollback_coords();
                return false;
            }
            if (!triangulate_simple_ring(new_ring_pts[i], ev.area, new_tris[i])) {
                rollback_coords();
                return false;
            }
            new_evals[i] = ev;
            delta_shape += face_shape_energy(f, ev.reg, ev.area, ev.min_angle_deg)
                         - face_shape_energy(f, curr_reg[f], curr_area[f], curr_angle[f]);
            if (!curr_ov_adj[f].empty() || !curr_cov_by_face[f].empty()) {
                has_any_ov_or_fi = true;
            }
        }
        if (!has_any_ov_or_fi) {
            for (int32_t u : moved_nodes) {
                if (!curr_cov_by_node[u].empty()) {
                    has_any_ov_or_fi = true;
                    break;
                }
            }
        }
        // Exact pruning: if no active overlap or FI can possibly be removed, delta_shape + delta_anch must improve!
        if (!has_any_ov_or_fi && (delta_shape + delta_anch >= -kAcceptEps)) {
            rollback_coords();
            return false;
        }

        // Store aff_faces[i] -> local index i in flat array (zero heap alloc)
        for (size_t i = 0; i < nf; ++i) face_local_idx[aff_faces[i]] = static_cast<int32_t>(i);

        // Constraint (ii): Non-member covers & contains (zero new covers AND zero new contains!)
        int32_t delta_cov = 0;
        int32_t delta_con = 0;
        struct ContChange { int32_t f; int32_t v; bool new_cov; bool new_con; };
        std::vector<ContChange> cont_changes;

        // Type A: each affected face f vs all non-member vertices v
        for (size_t i = 0; i < nf; ++i) {
            int32_t f = aff_faces[i];
            const BBox& bb = new_evals[i].bbox;
            const auto& mset = member_sets[f];
            const auto& icov = init_cov_by_face[f];
            const auto& icon = init_con_by_face[f];
            const auto& ccov = curr_cov_by_face[f];
            const auto& ccon = curr_con_by_face[f];

            // First check all nodes inside new bbox (with small pad)
            double pad_xmin = bb.xmin - 1e-8, pad_xmax = bb.xmax + 1e-8;
            double pad_ymin = bb.ymin - 1e-8, pad_ymax = bb.ymax + 1e-8;
            int32_t v_stamp = ++node_chk_stamp;

            for (int32_t v = 0; v < N; ++v) {
                if (x[v] < pad_xmin || x[v] > pad_xmax || y[v] < pad_ymin || y[v] > pad_ymax) continue;
                if (mset.count(v)) continue;
                PipResult pip = point_in_ring({x[v], y[v]}, new_ring_pts[i], bb);
                bool cov_now = is_covered_conservative(pip);
                bool con_now = is_contained_conservative(pip);
                if (cov_now && !icov.count(v)) {
                    rollback_coords();
                    return false;
                }
                if (con_now && !icon.count(v)) {
                    rollback_coords();
                    return false;
                }
                bool was_cov = ccov.count(v) > 0;
                bool was_con = ccon.count(v) > 0;
                if (cov_now != was_cov || con_now != was_con) {
                    delta_cov += (cov_now ? 1 : 0) - (was_cov ? 1 : 0);
                    delta_con += (con_now ? 1 : 0) - (was_con ? 1 : 0);
                    cont_changes.push_back({f, v, cov_now, con_now});
                }
                node_chk_mark[v] = v_stamp;
            }
            // Any previously covered node that fell outside new bbox is now escaped!
            for (int32_t v : ccov) {
                if (node_chk_mark[v] == v_stamp) continue;
                bool was_con = ccon.count(v) > 0;
                delta_cov -= 1;
                if (was_con) delta_con -= 1;
                cont_changes.push_back({f, v, false, false});
            }
        }

        // Type B: each moved node u vs all NON-affected faces g (f not in aff_faces)
        for (int32_t u : moved_nodes) {
            double ux = x[u], uy = y[u];
            int32_t g_stamp = ++face_chk_stamp;
            for (int32_t g = 0; g < M; ++g) {
                if (face_mark[g] == stamp) continue; // Already handled in Type A
                if (ux < bx0[g] - 1e-8 || ux > bx1[g] + 1e-8 || uy < by0[g] - 1e-8 || uy > by1[g] + 1e-8) {
                    continue;
                }
                if (member_sets[g].count(u)) continue;
                BBox gbb = {bx0[g], by0[g], bx1[g], by1[g]};
                PipResult pip = point_in_ring({ux, uy}, curr_ring_pts[g], gbb);
                bool cov_now = is_covered_conservative(pip);
                bool con_now = is_contained_conservative(pip);
                if (cov_now && !init_cov_by_face[g].count(u)) {
                    rollback_coords();
                    return false;
                }
                if (con_now && !init_con_by_face[g].count(u)) {
                    rollback_coords();
                    return false;
                }
                bool was_cov = curr_cov_by_face[g].count(u) > 0;
                bool was_con = curr_con_by_face[g].count(u) > 0;
                if (cov_now != was_cov || con_now != was_con) {
                    delta_cov += (cov_now ? 1 : 0) - (was_cov ? 1 : 0);
                    delta_con += (con_now ? 1 : 0) - (was_con ? 1 : 0);
                    cont_changes.push_back({g, u, cov_now, con_now});
                }
                face_chk_mark[g] = g_stamp;
            }
            // Any non-affected face that previously covered u and whose bbox no longer contains u -> escaped!
            for (int32_t g : curr_cov_by_node[u]) {
                if (face_mark[g] == stamp || face_chk_mark[g] == g_stamp) continue;
                bool was_con = curr_con_by_face[g].count(u) > 0;
                delta_cov -= 1;
                if (was_con) delta_con -= 1;
                cont_changes.push_back({g, u, false, false});
            }
        }

        // Constraint (i): Overlap monotonic non-increasing (C_after <= C_before).
        int32_t delta_ov0 = 0;
        int32_t delta_ov_shared = 0;
        struct OvChange { int32_t a; int32_t b; bool active_now; };
        std::vector<OvChange> ov_changes;

        for (size_t i = 0; i < nf; ++i) {
            int32_t f = aff_faces[i];
            const BBox& fbb = new_evals[i].bbox;
            const auto& ftris = new_tris[i];
            int32_t g_stamp = ++face_chk_stamp;

            // Scan all faces g whose bbox overlaps fbb
            for (int32_t g = 0; g < M; ++g) {
                if (g == f) continue;
                bool g_aff = (face_mark[g] == stamp);
                if (g_aff && g < f) continue; // Checked once per pair

                const BBox gbb = g_aff ? new_evals[face_local_idx[g]].bbox : BBox{bx0[g], by0[g], bx1[g], by1[g]};
                if (fbb.xmax <= gbb.xmin || gbb.xmax <= fbb.xmin || fbb.ymax <= gbb.ymin || gbb.ymax <= fbb.ymin) {
                    continue;
                }
                const auto& gtris = g_aff ? new_tris[face_local_idx[g]] : curr_tris[g];
                uint64_t key = pair_key(f, g);
                auto it = init_ov_map.find(key);
                if (it == init_ov_map.end()) {
                    // NOT in C_before -> MUST NOT overlap!
                    double ov_a = poly_overlap_area(fbb, ftris, gbb, gtris, kNewOverlapEps);
                    if (ov_a > kNewOverlapEps) {
                        rollback_coords();
                        return false;
                    }
                } else {
                    // In C_before -> check if still overlapping or cleanly separated!
                    double ov_a = poly_overlap_area(fbb, ftris, gbb, gtris, kKeepOverlapEps);
                    bool now_ov = (ov_a > kKeepOverlapEps);
                    bool was_ov = (curr_ov_adj[f].count(g) > 0);
                    if (now_ov != was_ov) {
                        int32_t diff = now_ov ? 1 : -1;
                        if (it->second) delta_ov0 += diff;
                        else delta_ov_shared += diff;
                        ov_changes.push_back({f, g, now_ov});
                    }
                    face_chk_mark[g] = g_stamp;
                }
            }

            // Any currently active overlap (f, g) whose bboxes NO LONGER intersect -> cleanly separated!
            for (int32_t g : curr_ov_adj[f]) {
                bool g_aff = (face_mark[g] == stamp);
                if (g_aff && g < f) continue;
                if (face_chk_mark[g] == g_stamp) continue;
                uint64_t key = pair_key(f, g);
                auto it = init_ov_map.find(key);
                if (it != init_ov_map.end()) {
                    if (it->second) delta_ov0 -= 1;
                    else delta_ov_shared -= 1;
                    ov_changes.push_back({f, g, false});
                }
            }
        }

        // Compute total objective delta
        double delta_E = in.w_ov0 * static_cast<double>(delta_ov0)
                       + in.w_ov_shared * static_cast<double>(delta_ov_shared)
                       + in.w_fi * static_cast<double>(delta_cov + delta_con)
                       + delta_shape
                       + delta_anch;

        if (delta_E >= -kAcceptEps) {
            rollback_coords();
            return false;
        }

        // COMMIT!
        if (reordered_face >= 0 && reordered_ring != nullptr) {
            rings[reordered_face] = *reordered_ring;
        }
        for (size_t i = 0; i < nf; ++i) {
            int32_t f = aff_faces[i];
            curr_area[f] = new_evals[i].area;
            curr_reg[f] = new_evals[i].reg;
            curr_angle[f] = new_evals[i].min_angle_deg;
            curr_centroid[f] = new_evals[i].centroid;
            bx0[f] = new_evals[i].bbox.xmin;
            by0[f] = new_evals[i].bbox.ymin;
            bx1[f] = new_evals[i].bbox.xmax;
            by1[f] = new_evals[i].bbox.ymax;
            curr_ring_pts[f] = std::move(new_ring_pts[i]);
            curr_tris[f] = std::move(new_tris[i]);
        }

        ov0_count += delta_ov0;
        ov_shared_count += delta_ov_shared;
        for (const auto& oc : ov_changes) {
            if (oc.active_now) {
                curr_ov_adj[oc.a].insert(oc.b);
                curr_ov_adj[oc.b].insert(oc.a);
            } else {
                curr_ov_adj[oc.a].erase(oc.b);
                curr_ov_adj[oc.b].erase(oc.a);
            }
        }

        cov_count += delta_cov;
        con_count += delta_con;
        for (const auto& cc : cont_changes) {
            if (cc.new_cov) {
                curr_cov_by_face[cc.f].insert(cc.v);
                curr_cov_by_node[cc.v].insert(cc.f);
            } else {
                curr_cov_by_face[cc.f].erase(cc.v);
                curr_cov_by_node[cc.v].erase(cc.f);
            }
            if (cc.new_con) {
                curr_con_by_face[cc.f].insert(cc.v);
                curr_con_by_node[cc.v].insert(cc.f);
            } else {
                curr_con_by_face[cc.f].erase(cc.v);
                curr_con_by_node[cc.v].erase(cc.f);
            }
        }
        return true;
    }

    // =========================================================================
    // Op 2: Local safe boundary vertex reorder (starrize + adjacent 2-opt)
    // =========================================================================
    int32_t run_op2_sweep(bool aggressive, double sub_budget_sec = -1.0) {
        if (!in.enable_op2) return 0;
        int32_t accepted = 0;
        auto op2_start = std::chrono::steady_clock::now();
        auto op2_expired = [&]() {
            if (timed_out()) return true;
            if (sub_budget_sec > 0.0) {
                double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - op2_start).count();
                if (dt >= sub_budget_sec) return true;
            }
            return false;
        };

        // Priority: highest reg or most acute angle first.
        std::vector<int32_t> order;
        order.reserve(M);
        for (int32_t f = 0; f < M; ++f) {
            if (rings[f].size() < 4) continue;
            if (curr_reg[f] > (aggressive ? 1.8 : 2.5) || curr_angle[f] < 15.0) {
                order.push_back(f);
            }
        }
        std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
            double sa = curr_reg[a] + (curr_angle[a] < 15.0 ? (20.0 - curr_angle[a]) : 0.0);
            double sb = curr_reg[b] + (curr_angle[b] < 15.0 ? (20.0 - curr_angle[b]) : 0.0);
            if (std::abs(sa - sb) > 1e-12) return sa > sb;
            return a < b;
        });

        std::vector<int32_t> empty_nodes;
        std::vector<Pt> empty_pts;
        std::vector<Pt> tmp_pts;

        for (int32_t f : order) {
            if (op2_expired()) break;
            // 1. Try starrize
            std::vector<int32_t> star = starrize_ring_nodes(rings[f], x, y);
            if (star != rings[f]) {
                op2_att++;
                if (try_commit_change(empty_nodes, empty_pts, f, &star)) {
                    op2_acc++;
                    accepted++;
                }
            }
            // 2. Try local adjacent swaps (fast perimeter/crossing pre-filter for large rings)
            const size_t k = rings[f].size();
            for (size_t i = 0; i < k; ++i) {
                if (op2_expired()) break;
                const auto& r = rings[f];
                int32_t u_prev = r[(i + k - 1) % k];
                int32_t u0 = r[i];
                int32_t u1 = r[(i + 1) % k];
                int32_t u_next = r[(i + 2) % k];
                // Quick perimeter delta check for large rings (k > 12): skip swaps that lengthen perimeter by >15%
                if (k > 12) {
                    double old_len = std::sqrt(dist_sq({x[u_prev], y[u_prev]}, {x[u0], y[u0]}))
                                   + std::sqrt(dist_sq({x[u1], y[u1]}, {x[u_next], y[u_next]}));
                    double new_len = std::sqrt(dist_sq({x[u_prev], y[u_prev]}, {x[u1], y[u1]}))
                                   + std::sqrt(dist_sq({x[u0], y[u0]}, {x[u_next], y[u_next]}));
                    if (new_len > old_len * 1.15) continue;
                }
                std::vector<int32_t> cand = r;
                std::swap(cand[i], cand[(i + 1) % k]);
                // Fast pre-check simplicity before full spatial query
                build_ring_pts(f, cand, tmp_pts);
                if (!is_simple_ring(tmp_pts)) continue;
                op2_att++;
                if (try_commit_change(empty_nodes, empty_pts, f, &cand)) {
                    op2_acc++;
                    accepted++;
                }
            }
            if (k >= 5 && k <= 16) {
                for (size_t i = 0; i < k; ++i) {
                    if (op2_expired()) break;
                    for (size_t len = 3; len <= std::min<size_t>(k - 2, 5); ++len) {
                        if (i + len > k) break;
                        std::vector<int32_t> cand = rings[f];
                        std::reverse(cand.begin() + i, cand.begin() + i + len);
                        build_ring_pts(f, cand, tmp_pts);
                        if (!is_simple_ring(tmp_pts)) continue;
                        op2_att++;
                        if (try_commit_change(empty_nodes, empty_pts, f, &cand)) {
                            op2_acc++;
                            accepted++;
                        }
                    }
                }
            }
        }
        return accepted;
    }

    // =========================================================================
    // Op 1: Single-vertex multi-direction move
    // =========================================================================
    int32_t run_op1_sweep(double sub_budget_sec = -1.0) {
        if (!in.enable_op1) return 0;
        int32_t accepted = 0;
        auto op1_start = std::chrono::steady_clock::now();
        auto op1_expired = [&]() {
            if (timed_out()) return true;
            if (sub_budget_sec > 0.0) {
                double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - op1_start).count();
                if (dt >= sub_budget_sec) return true;
            }
            return false;
        };

        // Deterministic priority: active 0-shared overlaps + FI + worst shape/angle
        std::vector<int32_t> order;
        order.reserve(N);
        std::vector<double> prio(N, 0.0);
        for (int32_t u = 0; u < N; ++u) {
            if (inc_faces[u].empty() && curr_cov_by_node[u].empty()) continue;
            order.push_back(u);
            double p = 0.0;
            p += 10.0 * static_cast<double>(curr_cov_by_node[u].size());
            for (int32_t f : inc_faces[u]) {
                p += curr_reg[f];
                if (curr_angle[f] < 20.0) p += 0.5 * (20.0 - curr_angle[f]);
                for (int32_t g : curr_ov_adj[f]) {
                    auto it = init_ov_map.find(pair_key(f, g));
                    if (it != init_ov_map.end() && it->second) p += 4.0;
                }
                p += 2.0 * static_cast<double>(curr_cov_by_face[f].size());
            }
            prio[u] = p;
        }
        std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
            if (std::abs(prio[a] - prio[b]) > 1e-12) return prio[a] > prio[b];
            return a < b;
        });

        static const Pt kCompass[8] = {
            {1.0, 0.0}, {0.7071067811865476, 0.7071067811865476},
            {0.0, 1.0}, {-0.7071067811865476, 0.7071067811865476},
            {-1.0, 0.0}, {-0.7071067811865476, -0.7071067811865476},
            {0.0, -1.0}, {0.7071067811865476, -0.7071067811865476}
        };
        static const double kStepFracs[7] = {0.75, 0.40, 0.20, 0.10, 0.05, 0.02, 0.008};

        std::vector<int32_t> single_node(1);
        std::vector<Pt> single_pt(1);
        const double max_disp = in.r_max * std::max(in.span_core, 1e-9);

        for (int32_t u : order) {
            if (op1_expired()) break;
            single_node[0] = u;
            const Pt old_p{x[u], y[u]};

            // Compute local step scale from neighbor edge lengths
            double step_scale = max_disp * 0.5;
            if (!nbr_nodes[u].empty()) {
                std::vector<double> lens;
                lens.reserve(nbr_nodes[u].size());
                for (int32_t nb : nbr_nodes[u]) {
                    lens.push_back(std::sqrt(dist_sq(old_p, {x[nb], y[nb]})));
                }
                std::nth_element(lens.begin(), lens.begin() + lens.size() / 2, lens.end());
                double med = lens[lens.size() / 2];
                if (med > 1e-6) step_scale = std::min(med, max_disp);
            }

            std::vector<Pt> dirs;
            dirs.reserve(16);
            auto add_dir = [&](double dx, double dy) {
                double nrm = std::sqrt(dx * dx + dy * dy);
                if (nrm > 1e-12) dirs.push_back({dx / nrm, dy / nrm});
            };

            // (1) Direct false-containment escape jump + direction if u is covered by non-member face g
            bool moved = false;
            if (!curr_cov_by_node[u].empty()) {
                double esc_x = 0.0, esc_y = 0.0;
                for (int32_t g : curr_cov_by_node[u]) {
                    BBox gbb = {bx0[g], by0[g], bx1[g], by1[g]};
                    PipResult pip = point_in_ring(old_p, curr_ring_pts[g], gbb);
                    double vx = pip.nearest_boundary_pt.x - old_p.x;
                    double vy = pip.nearest_boundary_pt.y - old_p.y;
                    double vlen = std::sqrt(vx * vx + vy * vy);
                    if (vlen > 1e-12) {
                        // Try direct jump just outside the nearest boundary edge!
                        double jump = vlen + std::max(1e-3 * in.span_core, 0.02 * step_scale);
                        if (jump <= max_disp) {
                            single_pt[0] = {old_p.x + (vx / vlen) * jump, old_p.y + (vy / vlen) * jump};
                            op1_att++;
                            if (try_commit_change(single_node, single_pt, -1, nullptr)) {
                                op1_acc++;
                                accepted++;
                                moved = true;
                                break;
                            }
                        }
                        esc_x += vx / vlen;
                        esc_y += vy / vlen;
                    } else {
                        esc_x += old_p.x - curr_centroid[g].x;
                        esc_y += old_p.y - curr_centroid[g].y;
                    }
                }
                if (moved) continue;
                add_dir(esc_x, esc_y);
            }

            // (2) 0-shared overlap separation direction (sum and strongest single neighbor)
            double sep_x = 0.0, sep_y = 0.0;
            bool has_sep = false;
            Pt first_sep{0.0, 0.0};
            for (int32_t f : inc_faces[u]) {
                for (int32_t g : curr_ov_adj[f]) {
                    auto it = init_ov_map.find(pair_key(f, g));
                    if (it == init_ov_map.end() || !it->second) continue;
                    // Push u away from g's centroid (or pull f's centroid away from g's centroid)
                    double dx = curr_centroid[f].x - curr_centroid[g].x;
                    double dy = curr_centroid[f].y - curr_centroid[g].y;
                    double d = std::sqrt(dx * dx + dy * dy);
                    if (d < 1e-9) {
                        dx = old_p.x - curr_centroid[g].x;
                        dy = old_p.y - curr_centroid[g].y;
                        d = std::sqrt(dx * dx + dy * dy);
                    }
                    if (d > 1e-9) {
                        if (!has_sep) {
                            first_sep = {dx / d, dy / d};
                            has_sep = true;
                        }
                        sep_x += dx / d;
                        sep_y += dy / d;
                    }
                }
            }
            if (has_sep) {
                add_dir(sep_x, sep_y);
                add_dir(first_sep.x, first_sep.y);
            }

            // (3) Pull-back direction for non-member vertices covered by incident faces
            double pull_x = 0.0, pull_y = 0.0;
            for (int32_t f : inc_faces[u]) {
                if (!curr_cov_by_face[f].empty()) {
                    // Pulling u slightly toward f's centroid shrinks f away from peripheral non-members
                    pull_x += curr_centroid[f].x - old_p.x;
                    pull_y += curr_centroid[f].y - old_p.y;
                }
            }
            add_dir(pull_x, pull_y);

            // (4) Finite-difference negative gradient of local shape + angle energy
            if (!inc_faces[u].empty()) {
                double eps = 1e-5 * std::max(step_scale, 1e-3);
                double gx = 0.0, gy = 0.0;
                auto local_shape_val = [&](double tx, double ty) {
                    double ox = x[u], oy = y[u];
                    x[u] = tx; y[u] = ty;
                    double s = 0.0;
                    std::vector<Pt> tmp;
                    for (int32_t f : inc_faces[u]) {
                        build_ring_pts(f, rings[f], tmp);
                        FaceEval ev = eval_ring_metrics(tmp);
                        s += face_shape_energy(f, ev.reg, ev.area, ev.min_angle_deg);
                    }
                    x[u] = ox; y[u] = oy;
                    return s;
                };
                gx = (local_shape_val(old_p.x + eps, old_p.y) - local_shape_val(old_p.x - eps, old_p.y)) / (2.0 * eps);
                gy = (local_shape_val(old_p.x, old_p.y + eps) - local_shape_val(old_p.x, old_p.y - eps)) / (2.0 * eps);
                add_dir(-gx, -gy);
            }

            // (5) Ideal regular-polygon target for worst incident face
            if (!inc_faces[u].empty()) {
                int32_t worst_f = inc_faces[u][0];
                double worst_score = -1.0;
                for (int32_t f : inc_faces[u]) {
                    double sc = curr_reg[f] + (curr_angle[f] < 20.0 ? 0.5 * (20.0 - curr_angle[f]) : 0.0);
                    if (sc > worst_score) { worst_score = sc; worst_f = f; }
                }
                const auto& r = rings[worst_f];
                size_t k = r.size();
                for (size_t pos = 0; pos < k; ++pos) {
                    if (r[pos] == u) {
                        int32_t p_prev = r[(pos + k - 1) % k];
                        int32_t p_next = r[(pos + 1) % k];
                        double chx = x[p_next] - x[p_prev];
                        double chy = y[p_next] - y[p_prev];
                        double chlen = std::sqrt(chx * chx + chy * chy);
                        if (chlen > 1e-12) {
                            double sgn = (ring_signed_area(curr_ring_pts[worst_f]) >= 0.0) ? 1.0 : -1.0;
                            double nx = sgn * chy / chlen;
                            double ny = sgn * (-chx) / chlen;
                            double ap = 0.5 * chlen * std::tan(kPi / static_cast<double>(k));
                            double ix = 0.5 * (x[p_prev] + x[p_next]) + ap * nx;
                            double iy = 0.5 * (y[p_prev] + y[p_next]) + ap * ny;
                            add_dir(ix - old_p.x, iy - old_p.y);
                        }
                        break;
                    }
                }
            }

            // (6) Neighbor centroid direction
            if (!nbr_nodes[u].empty()) {
                double mx = 0.0, my = 0.0;
                for (int32_t nb : nbr_nodes[u]) { mx += x[nb]; my += y[nb]; }
                mx /= nbr_nodes[u].size();
                my /= nbr_nodes[u].size();
                add_dir(mx - old_p.x, my - old_p.y);
            }

            // (7) Compass fallback
            for (const auto& c : kCompass) dirs.push_back(c);

            const size_t max_dirs = (inc_faces[u].size() <= 8) ? std::min<size_t>(dirs.size(), 10)
                                                               : std::min<size_t>(dirs.size(), 6);
            for (size_t di = 0; di < max_dirs && !moved; ++di) {
                const Pt& d = dirs[di];
                for (double frac : kStepFracs) {
                    double step = frac * step_scale;
                    if (step < 1e-6) continue;
                    single_pt[0] = {old_p.x + step * d.x, old_p.y + step * d.y};
                    op1_att++;
                    if (try_commit_change(single_node, single_pt, -1, nullptr)) {
                        op1_acc++;
                        accepted++;
                        moved = true;
                        break;
                    }
                }
            }
        }
        return accepted;
    }

    // =========================================================================
    // Op 3: Small-group cooperative cluster move (2-4 vertices: translate,
    //       micro-scale, micro-rotate)
    // =========================================================================
    int32_t run_op3_sweep() {
        if (!in.enable_op3) return 0;
        int32_t accepted = 0;
        const double max_disp = in.r_max * std::max(in.span_core, 1e-9);

        // Part A: Whole 3-4 vertex faces with active 0-shared overlaps, FI, or poor shape
        std::vector<int32_t> face_order;
        face_order.reserve(small_faces.size());
        std::vector<double> fprio(M, 0.0);
        for (int32_t f : small_faces) {
            int32_t ov0_f = 0;
            for (int32_t g : curr_ov_adj[f]) {
                auto it = init_ov_map.find(pair_key(f, g));
                if (it != init_ov_map.end() && it->second) ov0_f++;
            }
            double p = 10.0 * ov0_f + 4.0 * static_cast<double>(curr_cov_by_face[f].size())
                     + curr_reg[f] + (curr_angle[f] < 20.0 ? (20.0 - curr_angle[f]) : 0.0);
            if (ov0_f > 0 || !curr_cov_by_face[f].empty() || curr_reg[f] > 1.8 || curr_angle[f] < 16.0) {
                fprio[f] = p;
                face_order.push_back(f);
            }
        }
        std::sort(face_order.begin(), face_order.end(), [&](int32_t a, int32_t b) {
            if (std::abs(fprio[a] - fprio[b]) > 1e-12) return fprio[a] > fprio[b];
            return a < b;
        });

        static const double kScales[4] = {0.88, 0.80, 0.94, 0.72};
        static const double kRotDegs[4] = {8.0, -8.0, 15.0, -15.0};
        static const double kTransFracs[4] = {0.60, 0.30, 0.15, 0.06};

        for (int32_t f : face_order) {
            if (timed_out()) break;
            const std::vector<int32_t>& cluster = rings[f];
            const size_t k = cluster.size();
            Pt cen = curr_centroid[f];
            std::vector<Pt> cand(k);
            bool moved = false;

            // (A1) Micro-shrink around centroid (preserves face shape 100%, breaks overlaps & FI!)
            for (double sc : kScales) {
                for (size_t i = 0; i < k; ++i) {
                    int32_t u = cluster[i];
                    cand[i] = {cen.x + sc * (x[u] - cen.x), cen.y + sc * (y[u] - cen.y)};
                }
                op3_att++;
                if (try_commit_change(cluster, cand, -1, nullptr)) {
                    op3_acc++;
                    accepted++;
                    moved = true;
                    break;
                }
            }
            if (moved) continue;

            // (A2) Joint translation along 0-shared separation direction(s)
            std::vector<Pt> dirs;
            double sx = 0.0, sy = 0.0;
            for (int32_t g : curr_ov_adj[f]) {
                auto it = init_ov_map.find(pair_key(f, g));
                if (it == init_ov_map.end() || !it->second) continue;
                double dx = cen.x - curr_centroid[g].x;
                double dy = cen.y - curr_centroid[g].y;
                double d = std::sqrt(dx * dx + dy * dy);
                if (d > 1e-9) {
                    if (dirs.size() < 2) dirs.push_back({dx / d, dy / d});
                    sx += dx / d; sy += dy / d;
                }
            }
            double sn = std::sqrt(sx * sx + sy * sy);
            if (sn > 1e-9) dirs.insert(dirs.begin(), {sx / sn, sy / sn});

            double f_size = std::max(bx1[f] - bx0[f], by1[f] - by0[f]);
            double t_scale = std::min(std::max(f_size * 0.5, 0.02 * in.span_core), max_disp);
            for (const auto& d : dirs) {
                for (double frac : kTransFracs) {
                    double step = frac * t_scale;
                    for (size_t i = 0; i < k; ++i) {
                        int32_t u = cluster[i];
                        cand[i] = {x[u] + step * d.x, y[u] + step * d.y};
                    }
                    op3_att++;
                    if (try_commit_change(cluster, cand, -1, nullptr)) {
                        op3_acc++;
                        accepted++;
                        moved = true;
                        break;
                    }
                }
                if (moved) break;
            }
            if (moved) continue;

            // (A3) Micro-rotation around centroid
            for (double deg : kRotDegs) {
                double rad = deg * kDegToRad;
                double cs = std::cos(rad), sn_r = std::sin(rad);
                for (size_t i = 0; i < k; ++i) {
                    int32_t u = cluster[i];
                    double dx = x[u] - cen.x, dy = y[u] - cen.y;
                    cand[i] = {cen.x + cs * dx - sn_r * dy, cen.y + sn_r * dx + cs * dy};
                }
                op3_att++;
                if (try_commit_change(cluster, cand, -1, nullptr)) {
                    op3_acc++;
                    accepted++;
                    moved = true;
                    break;
                }
            }
        }

        // Part B: Shared-edge 2-vertex clusters (joint translation + micro-rotation + stretch)
        std::vector<int32_t> pair_nodes(2);
        std::vector<Pt> pair_pts(2);
        const size_t max_edges = std::min<size_t>(shared_edges.size(), 400);
        for (size_t ei = 0; ei < max_edges; ++ei) {
            if (timed_out()) break;
            int32_t u = shared_edges[ei].first;
            int32_t v = shared_edges[ei].second;
            // Only work on edges whose incident faces have overlaps, FI, or poor shape
            bool worth = false;
            double sx = 0.0, sy = 0.0;
            for (int32_t f : inc_faces[u]) {
                if (curr_reg[f] > 2.0 || curr_angle[f] < 16.0 || !curr_cov_by_face[f].empty()) worth = true;
                for (int32_t g : curr_ov_adj[f]) {
                    auto it = init_ov_map.find(pair_key(f, g));
                    if (it != init_ov_map.end() && it->second) {
                        worth = true;
                        double dx = curr_centroid[f].x - curr_centroid[g].x;
                        double dy = curr_centroid[f].y - curr_centroid[g].y;
                        double d = std::sqrt(dx * dx + dy * dy);
                        if (d > 1e-9) { sx += dx / d; sy += dy / d; }
                    }
                }
            }
            if (!worth) continue;

            pair_nodes[0] = u; pair_nodes[1] = v;
            double mx = 0.5 * (x[u] + x[v]), my = 0.5 * (y[u] + y[v]);
            double ex = x[v] - x[u], ey = y[v] - y[u];
            double elen = std::sqrt(ex * ex + ey * ey);
            if (elen < 1e-9) continue;
            double step_base = std::min(elen * 0.4, max_disp * 0.5);

            // Joint translation along separation or edge-normal
            std::vector<Pt> edirs;
            double sn = std::sqrt(sx * sx + sy * sy);
            if (sn > 1e-9) edirs.push_back({sx / sn, sy / sn});
            edirs.push_back({-ey / elen, ex / elen});
            edirs.push_back({ey / elen, -ex / elen});

            bool moved = false;
            for (const auto& d : edirs) {
                for (double frac : {0.5, 0.2, 0.08}) {
                    double st = frac * step_base;
                    pair_pts[0] = {x[u] + st * d.x, y[u] + st * d.y};
                    pair_pts[1] = {x[v] + st * d.x, y[v] + st * d.y};
                    op3_att++;
                    if (try_commit_change(pair_nodes, pair_pts, -1, nullptr)) {
                        op3_acc++;
                        accepted++;
                        moved = true;
                        break;
                    }
                }
                if (moved) break;
            }
            if (moved) continue;

            // Joint micro-scale around edge midpoint (shrink or expand short sliver edge)
            for (double sc : {0.85, 1.20}) {
                pair_pts[0] = {mx + sc * (x[u] - mx), my + sc * (y[u] - my)};
                pair_pts[1] = {mx + sc * (x[v] - mx), my + sc * (y[v] - my)};
                op3_att++;
                if (try_commit_change(pair_nodes, pair_pts, -1, nullptr)) {
                    op3_acc++;
                    accepted++;
                    break;
                }
            }
        }
        return accepted;
    }

    void run(RepairOutput* out) {
        out->energy_before = total_energy();
        out->ov0_before = ov0_count;
        out->ov_all_before = ov0_count + ov_shared_count;
        out->cov_before = cov_count;
        out->con_before = con_count;

        int32_t sweeps = 0;
        // Initial zero-displacement Op 2 pass (capped at 12% of total time budget).
        double op2_cap = (in.time_budget > 0.0) ? (0.12 * in.time_budget) : -1.0;
        run_op2_sweep(false, op2_cap);

        for (int32_t s = 0; s < in.max_sweeps; ++s) {
            if (timed_out()) break;
            double op1_cap = (s == 0 && in.time_budget > 0.0) ? (0.60 * in.time_budget) : -1.0;
            int32_t m1 = run_op1_sweep(op1_cap);
            int32_t m3 = (!timed_out()) ? run_op3_sweep() : 0;
            int32_t m2 = (!timed_out() && (s % 2 == 1)) ? run_op2_sweep(s >= 3, op2_cap * 0.5) : 0;
            sweeps = s + 1;
            if (m1 + m2 + m3 == 0) break;
        }

        for (int32_t u = 0; u < N; ++u) {
            out->out_x[u] = x[u];
            out->out_y[u] = y[u];
        }
        for (int32_t f = 0; f < M; ++f) {
            int32_t off = in.face_offsets[f];
            for (size_t i = 0; i < rings[f].size(); ++i) {
                out->out_face_nodes[off + i] = rings[f][i];
            }
        }

        out->sweeps_completed = sweeps;
        out->op1_accepted = op1_acc;
        out->op2_accepted = op2_acc;
        out->op3_accepted = op3_acc;
        out->op1_attempted = op1_att;
        out->op2_attempted = op2_att;
        out->op3_attempted = op3_att;
        out->energy_after = total_energy();
        out->ov0_after = ov0_count;
        out->ov_all_after = ov0_count + ov_shared_count;
        out->cov_after = cov_count;
        out->con_after = con_count;
        out->elapsed_seconds = elapsed_sec();
    }
};

} // namespace

XY_EXPORT int32_t run_monotonic_repair(const RepairInput* in, RepairOutput* out) {
    if (!in || !out) return -1;
    try {
        MonotonicRepairEngine engine(*in);
        engine.run(out);
        return 0;
    } catch (...) {
        return -2;
    }
}
