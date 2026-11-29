"""Exact k-color feasibility via clique symmetry breaking and forward checking."""

from time import monotonic

from experiments.visnotes_agenda_b_01.geometry import check_clique


def exact_coloring(size, overlaps, cap, clique, preferred, deadline):
    """An exhaustive search unless it returns an assignment or hits its deadline.

    Clique vertices necessarily use distinct colors, so their colors may be
    fixed by relabeling. Other vertices branch on every remaining color. A
    partial coloring is pruned only when an unassigned vertex has no color.
    """
    if cap < 1 or len(preferred) != size or any(not 0 <= i < size for i in clique):
        raise ValueError("invalid k-color inputs")
    check_clique(clique, overlaps)
    if len(clique) > cap:
        return {"status": "infeasible", "states_examined": 0, "proof": "clique exceeds cap"}

    adjacency = [set() for _ in range(size)]
    for source, target in overlaps:
        adjacency[source].add(target)
        adjacency[target].add(source)
    labels = {preferred[vertex]: color for color, vertex in enumerate(clique)}
    labels.update(zip(sorted(set(preferred) - labels.keys()), range(len(clique), cap)))
    domains = [(1 << cap) - 1] * size
    colors = [0 if not neighbors else None for neighbors in adjacency]
    remaining = {i for i, neighbors in enumerate(adjacency) if neighbors}
    states_examined = 0

    def assign(vertex, color):
        changes = []
        bit = 1 << color
        colors[vertex] = color
        remaining.discard(vertex)
        for neighbor in adjacency[vertex] & remaining:
            if domains[neighbor] & bit:
                changes.append(neighbor)
                domains[neighbor] ^= bit
                if not domains[neighbor]:
                    return False, changes
        return True, changes

    def unassign(vertex, color, changes):
        colors[vertex] = None
        remaining.add(vertex)
        for neighbor in changes:
            domains[neighbor] |= 1 << color

    def search():
        nonlocal states_examined
        if monotonic() >= deadline:
            raise TimeoutError
        states_examined += 1
        if not remaining:
            return True
        vertex = min(remaining, key=lambda i: (domains[i].bit_count(), -len(adjacency[i] & remaining), i))
        domain = domains[vertex]
        preferred_color = labels.get(preferred[vertex])
        first = 0 if preferred_color is None else domain & (1 << preferred_color)
        while domain:
            bit = first or (domain & -domain)
            first = 0
            color = bit.bit_length() - 1
            domain ^= bit
            possible, changes = assign(vertex, color)
            if possible and search():
                return True
            unassign(vertex, color, changes)
        return False

    for color, vertex in enumerate(clique):
        possible, _ = assign(vertex, color)
        if not possible:
            return {"status": "infeasible", "states_examined": 0, "proof": "clique leaves an empty domain"}
    try:
        feasible = search()
    except TimeoutError:
        return {"status": "time_limit", "states_examined": states_examined}
    if feasible:
        return {"status": "feasible", "states_examined": states_examined, "levels": colors}
    return {"status": "infeasible", "states_examined": states_examined, "proof": "exhausted search"}
