"""Reusable Mash-based plasmid connected-component grouping."""

import math


def build_connected_components(
    hosts,
    pairs,
    distance_threshold=0.05,
    p_value_threshold=0.01,
):
    """Build deterministic connected components from accepted Mash pairs."""

    graph = {accession: set() for accession in hosts}
    pair_lookup = {}

    for pair in pairs:
        a = pair["a"]
        b = pair["b"]

        if a not in graph or b not in graph:
            raise ValueError(f"Unknown plasmid accession: {a}, {b}")

        if a == b:
            raise ValueError(f"Self-comparison is not allowed: {a}")

        key = tuple(sorted((a, b)))

        if key in pair_lookup:
            raise ValueError(f"Duplicate Mash comparison: {key}")

        distance = float(pair["distance"])
        pvalue = float(pair["pvalue"])

        if (
            not math.isfinite(distance)
            or not math.isfinite(pvalue)
            or not 0 <= distance <= 1
            or not 0 <= pvalue <= 1
        ):
            raise ValueError(f"Invalid Mash values for pair {key}")

        pair_lookup[key] = {
            "a": a,
            "b": b,
            "distance": distance,
            "pvalue": pvalue,
        }

        if distance <= distance_threshold and pvalue <= p_value_threshold:
            graph[a].add(b)
            graph[b].add(a)

    expected_pairs = len(hosts) * (len(hosts) - 1) // 2

    if len(pair_lookup) != expected_pairs:
        raise ValueError(
            f"Incomplete all-vs-all Mash data: "
            f"expected {expected_pairs} unique pairs, found {len(pair_lookup)}"
        )

    visited = set()
    components = []

    for node in sorted(graph):
        if node in visited:
            continue

        stack = [node]
        visited.add(node)
        component = []

        while stack:
            current = stack.pop()
            component.append(current)

            for neighbor in sorted(graph[current]):
                if neighbor not in visited:
                    visited.add(neighbor)
                    stack.append(neighbor)

        components.append(sorted(component))

    components.sort(key=lambda group: (-len(group), group[0]))

    return components, pair_lookup


def summarize_component(
    group,
    pair_lookup,
    distance_threshold=0.05,
    p_value_threshold=0.01,
):
    """Report maximum within-group distance and all-pairs threshold status."""

    distances = []
    all_pairs_pass = True

    for index, a in enumerate(group):
        for b in group[index + 1:]:
            key = tuple(sorted((a, b)))

            if key not in pair_lookup:
                raise ValueError(f"Missing pairwise Mash comparison: {key}")

            pair = pair_lookup[key]
            distances.append(pair["distance"])

            if (
                pair["distance"] > distance_threshold
                or pair["pvalue"] > p_value_threshold
            ):
                all_pairs_pass = False

    return max(distances, default=0.0), all_pairs_pass
