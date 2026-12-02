#include "compact_search.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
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

struct CompRecord {
    std::vector<int> comp;
    std::vector<CompSharedGroup> shared_groups;
    std::vector<CompPair> int_pairs;
    std::vector<CompPair> ext_pairs;
    std::vector<double> ext_w_per_edge;
    double ext_shared_weight;
    std::vector<CompPenRecord> pen_records;
};

class Search {
public:
    Search(const SearchParams& input, SearchOutputV2& output)
        : in(input), out(output), started(Clock::now()), labels(in.cap), seen(in.n),
          blocked_stamp(in.cap, 0), total_move_weight(0) {
        for (int i = 0; i < in.move_count; ++i)
            total_move_weight += in.move_weights[i];
        for (int edge = 0; edge < in.n; ++edge) {
            if (in.adj_offsets[edge] != in.adj_offsets[edge + 1])
                constrained.push_back(edge);
        }

        if (!(in.flags & 2)) return;

        pair_neighbors.resize(in.n);
        if (in.quadratic_factor) {
            for (int k = 0; k < in.pair_count; ++k) {
                const int left = in.left[k], right = in.right[k];
                pair_neighbors[left].emplace_back(right, in.weights[k]);
                pair_neighbors[right].emplace_back(left, in.weights[k]);
            }
        }
        group_memberships.resize(in.n);
        if (in.flags & 1) {
            for (int group = 0; group < in.group_count; ++group) {
                for (int k = in.group_offsets[group]; k < in.group_offsets[group + 1]; ++k) {
                    const int edge = in.incidence[k];
                    if (in.adj_offsets[edge] == in.adj_offsets[edge + 1])
                        group_memberships[edge].push_back(group);
                }
            }
        }
        pen_inc_updates.resize(in.n);
        pen_nm_updates.resize(in.n);
        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            for (int p = 0; p < in.pen_vertex_count; ++p) {
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int edge = in.pen_inc_edges[k];
                    if (in.adj_offsets[edge] == in.adj_offsets[edge + 1])
                        pen_inc_updates[edge].push_back(p);
                }
                for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                    const int edge = in.pen_nm_edges[k];
                    if (in.adj_offsets[edge] == in.adj_offsets[edge + 1])
                        pen_nm_updates[edge].push_back(p);
                }
            }
        }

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
                    for (const auto& [nb, w] : pair_neighbors[edge]) {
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
        Layers candidate(in.n);
        Layers compacted(in.n);
        double current_value = best_value;
        const double start_temperature = in.budget > 0
            ? calibrate_temperature(current, current_value)
            : 0.0;
        out.start_temperature = start_temperature;

        for (int index = 0; index < in.budget && !expired(); ++index) {
            ++out.iterations;
            const int move = pick_weighted_move();
            ++out.attempted[move];
            if (propose(current, candidate, move, false)) {
                const double value = cost(candidate);
                ++out.evaluated[move];
                const double delta = value - current_value;
                const double progress = static_cast<double>(index) / std::max(1, in.budget - 1);
                const double temperature = start_temperature * std::pow(0.001, progress);
                if (delta <= 0 || accept_uphill(delta, temperature)) {
                    ++out.accepted[move];
                    current.swap(candidate);
                    current_value = value;
                    compacted = current;
                    const bool changed = compact(compacted);
                    const double comp_val = changed ? cost(compacted) : current_value;
                    if (better(compacted, comp_val, best, best_value)) {
                        best = compacted;
                        best_value = comp_val;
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
                    current_value = cost(current);
                    compacted = current;
                    const bool changed = compact(compacted);
                    const double comp_val = changed ? cost(compacted) : current_value;
                    if (better(compacted, comp_val, best, best_value)) {
                        best = compacted;
                        best_value = comp_val;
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
        out.value = best_value;
        out.timed_out = expired();
    }

private:
    const SearchParams& in;
    SearchOutputV2& out;
    Clock::time_point started;
    Layers constrained, labels, seen, chain, blocked_stamp, legal_targets;
    std::int32_t stamp = 0;
    std::int32_t total_move_weight;
    std::vector<std::vector<std::pair<int, double>>> pair_neighbors;
    std::vector<Layers> group_memberships, pen_inc_updates, pen_nm_updates;
    std::vector<CompRecord> comp_records;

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

    double calibrate_temperature(const Layers& current, double current_value) {
        const double reheat = in.is_warm_start ? in.warm_start_reheat_ratio : 1.0;
        if (in.initial_temperature > 0.0)
            return std::max(1e-3, in.initial_temperature * reheat);
        const int max_attempts = std::max(64, 4 * in.temperature_samples);
        std::vector<double> pos_deltas;
        pos_deltas.reserve(in.temperature_samples);
        Layers candidate(in.n);
        for (int attempt = 0; attempt < max_attempts && !expired(); ++attempt) {
            const int move = pick_weighted_move();
            if (!propose(current, candidate, move, false)) continue;
            const double delta = cost(candidate) - current_value;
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

    bool propose(const Layers& current, Layers& candidate, int move, bool compact_result) {
        if (in.cap < 2) return false;
        if (move >= 2) {
            auto [source, target] = sample_layers();
            if (move == 3) {
                if (!compact_result) {
                    bool occupied = false;
                    for (int l : current) {
                        if (l == source) {
                            occupied = true;
                            break;
                        }
                    }
                    if (!occupied) return false;
                }
                for (int edge = 0; edge < in.n; ++edge) {
                    const int layer = current[edge];
                    int replacement = layer;
                    if (layer == source) replacement = target;
                    else if (source < layer && layer <= target) --replacement;
                    else if (target <= layer && layer < source) ++replacement;
                    candidate[edge] = replacement;
                }
                if (compact_result) compact(candidate);
                return candidate != current;
            }
            for (int edge = 0; edge < in.n; ++edge) {
                const int layer = current[edge];
                candidate[edge] = layer == source ? target : layer == target ? source : layer;
            }
        } else {
            if (constrained.empty()) return false;
            if (move == 0) {
                const int max_tries = std::min(move_retry_limit, static_cast<int>(constrained.size()));
                bool found = false;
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
                        const int target = legal_targets[draw(static_cast<int>(legal_targets.size()))];
                        candidate = current;
                        candidate[edge] = target;
                        found = true;
                        break;
                    }
                }
                if (!found) return false;
            } else {
                const int edge = constrained[draw(static_cast<int>(constrained.size()))];
                const int source = current[edge];
                int target = draw(in.cap - 1);
                if (target >= source) ++target;
                candidate = current;
                std::fill(seen.begin(), seen.end(), 0);
                chain.clear();
                chain.push_back(edge);
                seen[edge] = 1;
                for (std::size_t index = 0; index < chain.size(); ++index) {
                    const int member = chain[index];
                    candidate[member] = current[member] == source ? target : source;
                    for (int k = in.adj_offsets[member]; k < in.adj_offsets[member + 1]; ++k) {
                        const int neighbor = in.adj[k];
                        if (!seen[neighbor] && (current[neighbor] == source || current[neighbor] == target)) {
                            seen[neighbor] = 1;
                            chain.push_back(neighbor);
                        }
                    }
                }
            }
        }
        if (compact_result) compact(candidate);
        return candidate != current;
    }

    double cost(const Layers& layers) const {
        double pillar = 0, degree_span = 0, energy = 0, penetration = 0;
        if (in.flags & 1) {
            for (int group = 0; group < in.group_count; ++group) {
                int low = in.cap, high = -1;
                for (int k = in.group_offsets[group]; k < in.group_offsets[group + 1]; ++k) {
                    const int layer = layers[in.incidence[k]];
                    low = std::min(low, layer);
                    high = std::max(high, layer);
                }
                const double span = high - low;
                pillar += span;
                if (in.degree_factor)
                    degree_span += (in.group_offsets[group + 1] - in.group_offsets[group]) * span * span;
            }
        }
        if (in.quadratic_factor) {
            for (int k = 0; k < in.pair_count; ++k) {
                const double gap = layers[in.left[k]] - layers[in.right[k]];
                energy += in.weights[k] * (gap * gap);
            }
            if (in.reg) {
                double sum = 0, squares = 0;
                for (double layer : layers) {
                    sum += layer;
                    squares += layer * layer;
                }
                energy += in.reg * (in.n * squares - sum * sum);
            }
        }
        if (in.gamma > 0.0 && in.pen_vertex_count > 0) {
            int crossings = 0;
            for (int p = 0; p < in.pen_vertex_count; ++p) {
                int low = in.cap, high = -1;
                for (int k = in.pen_inc_offsets[p]; k < in.pen_inc_offsets[p + 1]; ++k) {
                    const int layer = layers[in.pen_inc_edges[k]];
                    if (layer < low) low = layer;
                    if (layer > high) high = layer;
                }
                if (low < high) {
                    for (int k = in.pen_nm_offsets[p]; k < in.pen_nm_offsets[p + 1]; ++k) {
                        const int z = layers[in.pen_nm_edges[k]];
                        if (low <= z && z <= high) ++crossings;
                    }
                }
            }
            penetration = in.gamma * crossings;
        }
        return pillar + in.degree_factor * degree_span + in.quadratic_factor * energy + penetration;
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
                for (int group : group_memberships[edge]) {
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
                if (in.quadratic_factor) {
                    double weight = in.reg * (in.n - 1);
                    double weighted_layer = in.reg * (total - old);
                    for (const auto& [neighbor, shared_weight] : pair_neighbors[edge]) {
                        weight += shared_weight;
                        weighted_layer += shared_weight * layers[neighbor];
                    }
                    for (int target = 0; target < in.cap; ++target) {
                        deltas[target] += in.quadratic_factor * (target - old) *
                            ((static_cast<double>(target) + old) * weight - 2 * weighted_layer);
                    }
                }
                if (in.gamma > 0.0) {
                    for (int p : pen_inc_updates[edge]) {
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
                        const int old_cnt = old_low < old_high ? (prefix[old_high + 1] - prefix[old_low]) : 0;
                        for (int target = 0; target < in.cap; ++target) {
                            const int nl = std::min(ol, target), nh = std::max(oh, target);
                            const int new_cnt = nl < nh ? (prefix[nh + 1] - prefix[nl]) : 0;
                            if (new_cnt != old_cnt)
                                deltas[target] += in.gamma * (new_cnt - old_cnt);
                        }
                    }
                    for (int p : pen_nm_updates[edge]) {
                        int vl = in.cap, vh = -1;
                        for (int m = in.pen_inc_offsets[p]; m < in.pen_inc_offsets[p + 1]; ++m) {
                            const int layer = layers[in.pen_inc_edges[m]];
                            if (layer < vl) vl = layer;
                            if (layer > vh) vh = layer;
                        }
                        if (vl < vh) {
                            const int was_in = (vl <= old && old <= vh) ? 1 : 0;
                            for (int target = 0; target < in.cap; ++target) {
                                const int is_in = (vl <= target && target <= vh) ? 1 : 0;
                                if (is_in != was_in)
                                    deltas[target] += in.gamma * (is_in - was_in);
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
                            const int z = layers[e];
                            if (old_low <= z && z <= old_high) ++old_cnt;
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
                                const int z = layers[e];
                                if (nl <= z && z <= nh) ++new_cnt;
                            }
                            if (pr.comp_nm_count && nl <= t && t <= nh)
                                new_cnt += pr.comp_nm_count;
                        }
                        if (new_cnt != old_cnt)
                            deltas[t] += in.gamma * (new_cnt - old_cnt);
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
        params.pen_vertex_count = 0;
        params.pen_inc_offsets = nullptr;
        params.pen_inc_edges = nullptr;
        params.pen_nm_offsets = nullptr;
        params.pen_nm_edges = nullptr;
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
