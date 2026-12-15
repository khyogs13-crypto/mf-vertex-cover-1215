"""Exact minimum vertex cover for batches of small undirected graphs.

Per connected component, in order:
  * bipartite components are solved by Koenig's theorem (minimum cover
    equals maximum matching, found with augmenting paths);
  * leaf kernelisation removes degree-one vertices (their neighbour is
    in some minimum cover, equivalently the leaf is in some maximum
    independent set) until only the hard core remains;
  * the core becomes a maximum clique problem on the complement graph
    (cover = vertices outside a maximum independent set), solved with
    Tomita's MCQ branch and bound: candidates are greedily coloured in
    the complement and a branch dies when its colour bound cannot beat
    the incumbent, seeded by two greedy independent sets.

Graphs are integer bitmasks throughout, so neighbourhood operations are
single big-int operations even at the 40-vertex limit, and duplicate
edge lines fold into the masks at parse time.
"""

import os
import sys


# ---------------------------------------------------------------- matching

def maximum_matching_size(left_vertices, adjacency_masks):
    """Size of a maximum bipartite matching (Kuhn's algorithm).

    A greedy pass first matches most vertices, so augmenting-path search
    only runs for the vertices the greedy pass could not place.
    """
    matched_to = {}

    def augment(vertex, seen):
        neighbours = adjacency_masks[vertex]
        while neighbours:
            low = neighbours & -neighbours
            partner = low.bit_length() - 1
            neighbours ^= low
            if partner in seen:
                continue
            seen.add(partner)
            if partner not in matched_to or augment(matched_to[partner], seen):
                matched_to[partner] = vertex
                return True
        return False

    unmatched = []
    for vertex in left_vertices:
        neighbours = adjacency_masks[vertex]
        placed = False
        while neighbours:
            low = neighbours & -neighbours
            partner = low.bit_length() - 1
            neighbours ^= low
            if partner not in matched_to:
                matched_to[partner] = vertex
                placed = True
                break
        if not placed:
            unmatched.append(vertex)

    size = len(matched_to)
    for vertex in unmatched:
        if augment(vertex, set()):
            size += 1
    return size


def bipartite_cover_size(adjacency_masks, vertex_count):
    """Minimum cover size if the component is bipartite, else None."""
    colour = [-1] * vertex_count
    left_side = []
    for start in range(vertex_count):
        if colour[start] != -1:
            continue
        colour[start] = 0
        left_side.append(start)
        stack = [start]
        while stack:
            vertex = stack.pop()
            neighbours = adjacency_masks[vertex]
            while neighbours:
                low = neighbours & -neighbours
                neighbour = low.bit_length() - 1
                neighbours ^= low
                if colour[neighbour] == -1:
                    colour[neighbour] = colour[vertex] ^ 1
                    if colour[neighbour] == 0:
                        left_side.append(neighbour)
                    stack.append(neighbour)
                elif colour[neighbour] == colour[vertex]:
                    return None
    if len(left_side) * 2 > vertex_count:
        left_side = [v for v in range(vertex_count) if colour[v] == 1]
    return maximum_matching_size(left_side, adjacency_masks)


# ------------------------------------------------- complement clique search

def greedy_independent_set_size(adjacency_masks, alive_mask, degree_order,
                                thorough):
    """Greedy independent set size, as an incumbent bound for the search.

    The cheap pass walks vertices in increasing degree order taking
    whatever is free.  When the search ahead looks hard (sparse core),
    a second pass repeatedly takes a minimum-degree vertex and the
    better of the two bounds is kept.
    """
    blocked = ~alive_mask
    size = 0
    for vertex in degree_order:
        if not (blocked >> vertex) & 1:
            size += 1
            blocked |= (1 << vertex) | adjacency_masks[vertex]
    if not thorough:
        return size

    thorough_size = 0
    remaining = alive_mask
    while remaining:
        best_vertex = -1
        best_degree = 100
        scan = remaining
        while scan:
            low = scan & -scan
            vertex = low.bit_length() - 1
            scan ^= low
            degree = (adjacency_masks[vertex] & remaining).bit_count()
            if degree < best_degree:
                best_degree = degree
                best_vertex = vertex
                if degree <= 1:
                    break
        thorough_size += 1
        remaining &= ~((1 << best_vertex) | adjacency_masks[best_vertex])
    return size if size >= thorough_size else thorough_size


def maximum_independent_set_size(adjacency_masks, vertex_count):
    """Exact independence number of one component.

    Leaves are kernelised away first; the remaining core is relabelled
    by increasing degree (decreasing degree in the complement, which
    makes the greedy colouring bound tight) and searched as a maximum
    clique in the complement graph.
    """
    degrees = [mask.bit_count() for mask in adjacency_masks]
    alive = (1 << vertex_count) - 1
    taken = 0
    # Leaf kernel: a degree-one vertex belongs to some maximum
    # independent set, so take it and delete it with its neighbour.
    # Skipped entirely when the minimum degree already exceeds one.
    while min(degrees) <= 1:
        leaf_low = 0
        leaf_neighbours = 0
        scan = alive
        while scan:
            low = scan & -scan
            vertex = low.bit_length() - 1
            scan ^= low
            neighbours = adjacency_masks[vertex] & alive
            if neighbours.bit_count() <= 1:
                leaf_low = low
                leaf_neighbours = neighbours
                break
        if not leaf_low:
            break
        taken += 1
        alive &= ~leaf_low & ~leaf_neighbours
    if not alive:
        return taken

    core_vertices = []
    scan = alive
    while scan:
        low = scan & -scan
        core_vertices.append(low.bit_length() - 1)
        scan ^= low
    core_count = len(core_vertices)
    if core_count == vertex_count:
        core_masks = adjacency_masks
    else:
        position = {vertex: index for index, vertex in enumerate(core_vertices)}
        core_masks = []
        for vertex in core_vertices:
            local = 0
            neighbours = adjacency_masks[vertex] & alive
            while neighbours:
                low = neighbours & -neighbours
                local |= 1 << position[low.bit_length() - 1]
                neighbours ^= low
            core_masks.append(local)

    core_degrees = [mask.bit_count() for mask in core_masks]
    average_degree = sum(core_degrees) / core_count
    # Relabelling by increasing degree (decreasing in the complement,
    # whose colouring below picks the lowest label first) tightens the
    # bound on irregular sparse cores, but on dense or near-regular
    # cores the search is already short and relabelling only costs.
    if average_degree < 11.0 and max(core_degrees) - min(core_degrees) > 2:
        degree_order = [vertex for _, vertex in sorted(
            zip(core_degrees, range(core_count)))]
        relabel = [0] * core_count
        for new_label, old_label in enumerate(degree_order):
            relabel[old_label] = new_label
        graph_masks = [0] * core_count
        for old_label in range(core_count):
            local = 0
            neighbours = core_masks[old_label]
            while neighbours:
                low = neighbours & -neighbours
                local |= 1 << relabel[low.bit_length() - 1]
                neighbours ^= low
            graph_masks[relabel[old_label]] = local
        greedy_order = list(range(core_count))
    else:
        graph_masks = core_masks
        greedy_order = [vertex for _, vertex in sorted(
            zip(core_degrees, range(core_count)))]

    full_mask = (1 << core_count) - 1
    complement = [full_mask ^ (1 << v) ^ graph_masks[v]
                  for v in range(core_count)]
    best = greedy_independent_set_size(graph_masks, full_mask, greedy_order,
                                       average_degree < 11.0)

    def expand(current_size, candidates):
        nonlocal best
        if current_size + candidates.bit_count() <= best:
            return
        # Greedy colouring of the complement: each colour class is a
        # clique of the original graph, so it holds at most one vertex
        # of any independent set and the colour count bounds the branch.
        order = []
        bounds = []
        uncoloured = candidates
        colour = 0
        while uncoloured:
            colour += 1
            available = uncoloured
            while available:
                low = available & -available
                vertex = low.bit_length() - 1
                order.append(vertex)
                bounds.append(colour)
                uncoloured &= ~low
                available &= ~(low | complement[vertex])
        for index in range(len(order) - 1, -1, -1):
            if current_size + bounds[index] <= best:
                return
            vertex = order[index]
            next_candidates = candidates & complement[vertex]
            if next_candidates:
                expand(current_size + 1, next_candidates)
            elif current_size + 1 > best:
                best = current_size + 1
            candidates &= ~(1 << vertex)

    expand(0, full_mask)
    return taken + best


# ------------------------------------------------------------ components

def component_cover_size(adjacency_masks, vertex_count):
    """Exact minimum cover size of one connected component."""
    if vertex_count == 1:
        return 0
    edge_count = sum(mask.bit_count() for mask in adjacency_masks) // 2
    if edge_count == vertex_count * (vertex_count - 1) // 2:
        return vertex_count - 1  # complete graph
    # Mantel's theorem: more edges than a complete bipartite graph on
    # the same vertices means the component cannot be bipartite.
    if edge_count <= (vertex_count // 2) * (vertex_count - vertex_count // 2):
        bipartite = bipartite_cover_size(adjacency_masks, vertex_count)
        if bipartite is not None:
            return bipartite
    independent = maximum_independent_set_size(adjacency_masks, vertex_count)
    return vertex_count - independent


def graph_cover_size(adjacency_masks, vertex_count):
    """Exact minimum cover size, summed over connected components."""
    alive = 0
    for vertex in range(vertex_count):
        if adjacency_masks[vertex]:
            alive |= 1 << vertex
    total = 0
    while alive:
        seed_low = alive & -alive
        component = seed_low
        frontier = seed_low
        while frontier:
            reached = 0
            scan = frontier
            while scan:
                low = scan & -scan
                reached |= adjacency_masks[low.bit_length() - 1]
                scan ^= low
            frontier = reached & alive & ~component
            component |= frontier
        alive &= ~component

        vertices = []
        scan = component
        while scan:
            low = scan & -scan
            vertices.append(low.bit_length() - 1)
            scan ^= low
        if len(vertices) == vertex_count:
            total += component_cover_size(adjacency_masks, vertex_count)
        else:
            position = {vertex: index
                        for index, vertex in enumerate(vertices)}
            local_masks = []
            for vertex in vertices:
                local = 0
                neighbours = adjacency_masks[vertex] & component
                while neighbours:
                    low = neighbours & -neighbours
                    local |= 1 << position[low.bit_length() - 1]
                    neighbours ^= low
                local_masks.append(local)
            total += component_cover_size(local_masks, len(vertices))
    return total


def solve_batch(numbers):
    """Answers for one batch: T, then T graphs of 'N M' plus M edges."""
    answers = []
    index = 1
    for _ in range(numbers[0]):
        vertex_count = numbers[index]
        edge_lines = numbers[index + 1]
        index += 2
        adjacency_masks = [0] * vertex_count
        stop = index + 2 * edge_lines
        while index < stop:
            first = numbers[index]
            second = numbers[index + 1]
            index += 2
            adjacency_masks[first] |= 1 << second
            adjacency_masks[second] |= 1 << first
        answers.append(str(graph_cover_size(adjacency_masks, vertex_count)))
    return "\n".join(answers) + "\n"


def main():
    if len(sys.argv) > 1:  # local check: python3 main.py sample.txt
        with open(sys.argv[1], "rb") as handle:
            numbers = list(map(int, handle.read().split()))
        sys.stdout.write(solve_batch(numbers))
        return
    try:
        input_names = [name for name in os.listdir("/input")
                       if name.endswith(".in")]
    except OSError:
        input_names = []
    if input_names:
        os.makedirs("/output", exist_ok=True)
        for name in input_names:
            with open("/input/" + name, "rb") as handle:
                numbers = list(map(int, handle.read().split()))
            result = solve_batch(numbers)
            with open("/output/" + name[:-3] + ".out", "w") as handle:
                handle.write(result)
    else:
        numbers = list(map(int, sys.stdin.buffer.read().split()))
        if numbers:
            sys.stdout.write(solve_batch(numbers))


if __name__ == "__main__":
    main()
