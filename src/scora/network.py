"""
R-group co-occurrence network analysis for SAR pattern discovery.

This module builds a weighted graph from R-group transformation data and provides
community detection, centrality analysis, gap identification, and path finding
to reveal structure-activity relationships, privileged fragments, and library gaps.
"""

import time
import heapq
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import networkx as nx
from joblib import Parallel, delayed
from pathlib import Path


# ---------------------------------------------------------------------------
# 2a. Build network
# ---------------------------------------------------------------------------

def build_rgroup_network(
    transformation_df: pd.DataFrame,
    rgroup_summary_df: pd.DataFrame,
    min_occurrence: int = 1,
) -> nx.Graph:
    """
    Construct a weighted graph from R-group transformation data.

    Nodes represent unique R-groups (from rgroup_summary_df).
    Edges represent observed transformations with weight = occurrence count.

    :param transformation_df: DataFrame with columns [rg_1, rg_2, occurrence_count]
    :param rgroup_summary_df: DataFrame with columns [Rgroup_SMILES, Occurrence_Count, ...]
    :param min_occurrence: Minimum edge occurrence to include (prunes noisy edges)
    :return: NetworkX Graph with node/edge attributes and cached neighbor sets
    """
    graph = nx.Graph()

    # Add nodes from summary (ensures isolated R-groups appear)
    node_attrs = []
    for _, row in rgroup_summary_df.iterrows():
        smi = row['Rgroup_SMILES']
        attrs = {'Occurrence_Count': int(row['Occurrence_Count'])}
        if 'Transformations' in row.index:
            attrs['Transformations'] = int(row['Transformations'])
        node_attrs.append((smi, attrs))
    graph.add_nodes_from(node_attrs)

    # Add edges from transformations (batch insertion)
    if len(transformation_df) > 0:
        filtered = transformation_df
        if min_occurrence > 1:
            filtered = transformation_df[
                transformation_df['occurrence_count'] >= min_occurrence
            ]

        edge_data = []
        for _, row in filtered.iterrows():
            rg1, rg2 = row['rg_1'], row['rg_2']
            w = int(row['occurrence_count'])
            # distance = inverse weight for path finding
            dist = 1.0 / w
            edge_data.append((rg1, rg2, {'weight': w, 'distance': dist}))
        graph.add_edges_from(edge_data)

    # Remove isolated nodes (degree 0) after edge pruning
    if min_occurrence > 1:
        isolated = [n for n, d in graph.degree() if d == 0]
        graph.remove_nodes_from(isolated)

    # Cache neighbor sets as graph attribute for reuse in gap analysis
    graph.graph['neighbor_sets'] = _precompute_neighbor_sets(graph)

    return graph


def _precompute_neighbor_sets(graph: nx.Graph) -> Dict[str, set]:
    """Cache {node: set(neighbors)} for O(1) neighbor lookups."""
    return {n: set(graph.neighbors(n)) for n in graph.nodes()}


# ---------------------------------------------------------------------------
# 2b. Community detection
# ---------------------------------------------------------------------------

def detect_communities(
    graph: nx.Graph,
    resolution: float = 1.0,
    seed: int = 42,
) -> pd.DataFrame:
    """
    Detect R-group communities using the Louvain algorithm.

    :param graph: R-group network graph
    :param resolution: Louvain resolution parameter (higher = more communities)
    :param seed: Random seed for reproducibility
    :return: DataFrame with columns [Rgroup_SMILES, community_id, community_size,
             Occurrence_Count, degree]
    """
    if graph.number_of_nodes() == 0:
        return pd.DataFrame(columns=[
            'Rgroup_SMILES', 'community_id', 'community_size',
            'Occurrence_Count', 'degree',
        ])

    if graph.number_of_edges() == 0:
        # No edges: each node is its own community
        communities = [{n} for n in graph.nodes()]
    else:
        communities = nx.community.louvain_communities(
            graph, weight='weight', resolution=resolution, seed=seed,
        )

    # Build node -> community_id mapping
    node_to_community = {}
    community_sizes = {}
    for cid, members in enumerate(communities):
        community_sizes[cid] = len(members)
        for node in members:
            node_to_community[node] = cid

    rows = []
    for node in graph.nodes():
        cid = node_to_community[node]
        rows.append({
            'Rgroup_SMILES': node,
            'community_id': cid,
            'community_size': community_sizes[cid],
            'Occurrence_Count': graph.nodes[node].get('Occurrence_Count', 0),
            'degree': graph.degree(node),
        })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 2c. Centrality metrics
# ---------------------------------------------------------------------------

def compute_centrality_metrics(
    graph: nx.Graph,
    top_n: int = 50,
    n_jobs: int = 4,
) -> pd.DataFrame:
    """
    Compute centrality metrics to identify hub R-groups.

    Metrics: degree, weighted_degree, betweenness_centrality, eigenvector_centrality.
    Composite hub_score = 0.4*norm(degree) + 0.3*norm(betweenness) + 0.3*norm(eigenvector).

    :param graph: R-group network graph
    :param top_n: Number of top results to return (0 = all)
    :param n_jobs: Number of parallel jobs for metric computation
    :return: DataFrame sorted by hub_score descending
    """
    if graph.number_of_nodes() == 0:
        return pd.DataFrame(columns=[
            'Rgroup_SMILES', 'degree', 'weighted_degree',
            'betweenness_centrality', 'eigenvector_centrality',
            'hub_score', 'Occurrence_Count',
        ])

    nodes = list(graph.nodes())
    n_nodes = len(nodes)

    # --- Compute metrics (parallelise independent ones) ---
    def _compute_degree():
        return dict(graph.degree())

    def _compute_weighted_degree():
        return dict(graph.degree(weight='weight'))

    def _compute_betweenness():
        if n_nodes > 5000:
            k = min(500, n_nodes)
            return nx.betweenness_centrality(graph, k=k, weight='weight', seed=42)
        return nx.betweenness_centrality(graph, weight='weight')

    def _compute_eigenvector():
        if graph.number_of_edges() == 0:
            return dict.fromkeys(graph.nodes(), 0.0)
        try:
            return nx.eigenvector_centrality_numpy(graph, weight='weight')
        except Exception:
            # Fallback for problematic graphs
            return dict.fromkeys(graph.nodes(), 0.0)

    tasks = [_compute_degree, _compute_weighted_degree,
             _compute_betweenness, _compute_eigenvector]

    if n_jobs > 1:
        results = Parallel(n_jobs=min(n_jobs, len(tasks)), backend='threading')(
            delayed(fn)() for fn in tasks
        )
    else:
        results = [fn() for fn in tasks]

    degree_dict, weighted_degree_dict, betweenness_dict, eigenvector_dict = results

    # --- Vectorised normalisation ---
    degree_arr = np.array([degree_dict[n] for n in nodes], dtype=np.float64)
    betweenness_arr = np.array([betweenness_dict[n] for n in nodes], dtype=np.float64)
    eigenvector_arr = np.array([eigenvector_dict[n] for n in nodes], dtype=np.float64)

    def _min_max_norm(arr):
        mn, mx = arr.min(), arr.max()
        if mx - mn == 0:
            return np.zeros_like(arr)
        return (arr - mn) / (mx - mn)

    d_norm = _min_max_norm(degree_arr)
    b_norm = _min_max_norm(betweenness_arr)
    e_norm = _min_max_norm(eigenvector_arr)

    hub_scores = 0.4 * d_norm + 0.3 * b_norm + 0.3 * e_norm

    # --- Build DataFrame ---
    rows = []
    for i, node in enumerate(nodes):
        rows.append({
            'Rgroup_SMILES': node,
            'degree': degree_dict[node],
            'weighted_degree': weighted_degree_dict[node],
            'betweenness_centrality': betweenness_arr[i],
            'eigenvector_centrality': eigenvector_arr[i],
            'hub_score': hub_scores[i],
            'Occurrence_Count': graph.nodes[node].get('Occurrence_Count', 0),
        })

    df = pd.DataFrame(rows).sort_values('hub_score', ascending=False).reset_index(drop=True)

    # Add ranks
    for col in ['degree', 'weighted_degree', 'betweenness_centrality',
                'eigenvector_centrality', 'hub_score']:
        df[f'{col}_rank'] = df[col].rank(ascending=False, method='min').astype(int)

    if top_n > 0:
        df = df.head(top_n).reset_index(drop=True)

    return df


# ---------------------------------------------------------------------------
# 2d. Gap analysis
# ---------------------------------------------------------------------------

def _push_capped(heap, item, max_size):
    """Push onto a heap that keeps only the max_size best items."""
    if len(heap) < max_size:
        heapq.heappush(heap, item)
    else:
        heapq.heappushpop(heap, item)


def _process_community_gaps(
    community_nodes: List[str],
    graph: nx.Graph,
    neighbor_sets: Dict[str, set],
    occ_dict: Dict[str, int],
    max_occ: int,
    min_gap_score: float,
    counter_start: int = 0,
) -> List[Tuple[float, int, dict]]:
    """
    Find gaps within a single community.

    Returns a list of (-gap_score, counter, gap_dict) tuples.
    The counter serves as a tiebreaker for heap comparison.
    """
    gaps = []
    nodes = list(community_nodes)
    n = len(nodes)
    counter = counter_start

    for i in range(n):
        a = nodes[i]
        nbrs_a = neighbor_sets.get(a, set())
        occ_a = occ_dict.get(a, 0)
        for j in range(i + 1, n):
            b = nodes[j]
            # Skip existing edges
            if b in nbrs_a:
                continue

            nbrs_b = neighbor_sets.get(b, set())
            shared = len(nbrs_a & nbrs_b)
            union = len(nbrs_a | nbrs_b)

            # Jaccard similarity of neighbor sets
            jaccard = shared / union if union > 0 else 0.0

            # Prevalence surprise: both individually common but not paired
            occ_b = occ_dict.get(b, 0)
            prevalence = (occ_a * occ_b) / (max_occ * max_occ) if max_occ > 0 else 0.0

            # Gap score = same_community(0.5) + jaccard(0.3) + prevalence(0.2)
            gap_score = 0.5 + 0.3 * jaccard + 0.2 * prevalence

            if gap_score >= min_gap_score:
                gaps.append((-gap_score, counter, {
                    'rg_1': a,
                    'rg_2': b,
                    'gap_score': gap_score,
                    'same_community': True,
                    'shared_neighbor_count': shared,
                    'rg_1_occurrence': occ_a,
                    'rg_2_occurrence': occ_b,
                }))
                counter += 1

    return gaps


def _score_cross_pair(a, b, neighbor_sets, occ_dict, max_occ, min_gap_score):
    """Score one cross-community node pair.

    :return: (gap_score, row_dict) for a qualifying pair, else None
    """
    nbrs_a = neighbor_sets.get(a, set())
    if b in nbrs_a:
        return None  # edge exists

    nbrs_b = neighbor_sets.get(b, set())
    shared = len(nbrs_a & nbrs_b)
    if shared < 2:
        return None  # filter: need >= 2 shared neighbors

    union = len(nbrs_a | nbrs_b)
    jaccard = shared / union if union > 0 else 0.0
    occ_a = occ_dict.get(a, 0)
    occ_b = occ_dict.get(b, 0)
    prevalence = (occ_a * occ_b) / (max_occ * max_occ) if max_occ > 0 else 0.0

    # No same-community bonus for cross-community
    gap_score = 0.3 * jaccard + 0.2 * prevalence
    if gap_score < min_gap_score:
        return None

    return gap_score, {
        'rg_1': a,
        'rg_2': b,
        'gap_score': gap_score,
        'same_community': False,
        'shared_neighbor_count': shared,
        'rg_1_occurrence': occ_a,
        'rg_2_occurrence': occ_b,
    }


def _high_degree_nodes(graph, percentile=80):
    """Nodes whose degree is at or above the given percentile."""
    degrees = dict(graph.degree())
    if not degrees:
        return []
    threshold = np.percentile(list(degrees.values()), percentile)
    return [n for n, d in degrees.items() if d >= threshold]


def _cross_community_gaps(graph, neighbor_sets, occ_dict, max_occ, node_community,
                          min_gap_score, counter_start):
    """Score gaps between high-degree nodes that sit in different communities.

    :return: List of heap items, each (-gap_score, counter, row_dict)
    """
    high_degree_nodes = _high_degree_nodes(graph)

    items = []
    counter = counter_start
    for i, a in enumerate(high_degree_nodes):
        comm_a = node_community.get(a)

        for b in high_degree_nodes[i + 1:]:
            if comm_a == node_community.get(b):
                continue  # already handled

            scored = _score_cross_pair(a, b, neighbor_sets, occ_dict, max_occ, min_gap_score)
            if scored is None:
                continue

            gap_score, row = scored
            items.append((-gap_score, counter, row))
            counter += 1

    return items


def _within_community_gaps(communities_list, graph, neighbor_sets, occ_dict, max_occ,
                           min_gap_score, counter_starts, n_jobs):
    """Score gaps inside each community, in parallel when there are enough of them."""
    if n_jobs > 1 and len(communities_list) > 4:
        return Parallel(n_jobs=n_jobs, backend='threading')(
            delayed(_process_community_gaps)(
                nodes, graph, neighbor_sets, occ_dict, max_occ, min_gap_score, cs,
            )
            for nodes, cs in zip(communities_list, counter_starts)
        )
    return [
        _process_community_gaps(
            nodes, graph, neighbor_sets, occ_dict, max_occ, min_gap_score, cs,
        )
        for nodes, cs in zip(communities_list, counter_starts)
    ]


def analyze_network_gaps(
    graph: nx.Graph,
    community_df: pd.DataFrame,
    rgroup_summary_df: pd.DataFrame,
    max_gaps: int = 1000,
    min_gap_score: float = 0.1,
    n_jobs: int = 4,
) -> pd.DataFrame:
    """
    Identify underexplored R-group pairs (missing edges that are expected).

    Gap scoring uses three signals:
    - Same community (0.5): R-groups in same community but not directly connected
    - Shared neighbors Jaccard (0.3): High overlap suggests expected pair
    - Prevalence surprise (0.2): Both individually common but not paired

    :param graph: R-group network graph
    :param community_df: Output from detect_communities()
    :param rgroup_summary_df: R-group summary with occurrence counts
    :param max_gaps: Maximum number of gaps to return
    :param min_gap_score: Minimum gap score to include
    :param n_jobs: Number of parallel jobs
    :return: DataFrame sorted by gap_score descending
    """
    if graph.number_of_nodes() < 2:
        return _empty_gaps_df()

    neighbor_sets = graph.graph.get('neighbor_sets', _precompute_neighbor_sets(graph))

    # Build occurrence lookup
    occ_dict = dict(zip(
        rgroup_summary_df['Rgroup_SMILES'],
        rgroup_summary_df['Occurrence_Count'],
    ))
    max_occ = max(occ_dict.values()) if occ_dict else 1

    # Group nodes by community
    community_groups = community_df.groupby('community_id')['Rgroup_SMILES'].apply(list).to_dict()

    # -- Within-community gaps (parallel) --
    communities_list = list(community_groups.values())
    # Assign counter offsets to avoid collisions across communities
    counter_starts = []
    offset = 0
    for nodes in communities_list:
        counter_starts.append(offset)
        n = len(nodes)
        offset += n * (n - 1) // 2  # max possible pairs

    all_gap_lists = _within_community_gaps(
        communities_list, graph, neighbor_sets, occ_dict, max_occ,
        min_gap_score, counter_starts, n_jobs,
    )

    # Merge into bounded heap
    heap = []
    for gap_list in all_gap_lists:
        for item in gap_list:
            _push_capped(heap, item, max_gaps)

    # -- Cross-community gaps (high-degree nodes only) --
    # offset continues the counter from the community gaps above
    node_community = dict(zip(community_df['Rgroup_SMILES'], community_df['community_id']))
    for item in _cross_community_gaps(graph, neighbor_sets, occ_dict, max_occ,
                                      node_community, min_gap_score, offset):
        _push_capped(heap, item, max_gaps)

    # Extract results from heap (sorted descending by gap_score)
    results = [item[2] for item in sorted(heap, key=lambda x: x[0])]

    if not results:
        return _empty_gaps_df()

    df = pd.DataFrame(results)
    # Add community info (reuse node_community built above)
    df['rg_1_community'] = df['rg_1'].map(node_community)
    df['rg_2_community'] = df['rg_2'].map(node_community)

    return df.reset_index(drop=True)


def _empty_gaps_df() -> pd.DataFrame:
    return pd.DataFrame(columns=[
        'rg_1', 'rg_2', 'gap_score', 'same_community',
        'shared_neighbor_count', 'rg_1_occurrence', 'rg_2_occurrence',
        'rg_1_community', 'rg_2_community',
    ])


# ---------------------------------------------------------------------------
# 2e. Transformation paths
# ---------------------------------------------------------------------------

def _specific_path(graph, source_smiles, target_smiles, max_path_length, cols):
    """Find the single shortest path between two named R-groups."""
    if source_smiles not in graph or target_smiles not in graph:
        print("Warning: source or target not in graph")
        return pd.DataFrame(columns=cols)

    try:
        path = nx.shortest_path(
            graph, source_smiles, target_smiles, weight='distance',
        )
    except nx.NetworkXNoPath:
        return pd.DataFrame(columns=cols)

    if len(path) - 1 > max_path_length:
        return pd.DataFrame(columns=cols)

    return pd.DataFrame([_path_to_row(graph, path)])


def _dedupe_path_rows(all_results):
    """Flatten per-hub results, keeping one row per undirected node pair."""
    seen = set()
    unique_rows = []
    for result_list in all_results:
        for row in result_list:
            key = tuple(sorted([row['source'], row['target']]))
            if key not in seen:
                seen.add(key)
                unique_rows.append(row)
    return unique_rows


def _paths_from_hub(graph, hub, targets, max_path_length):
    """Single-source Dijkstra from a hub, keeping paths to the given targets.

    :param graph: R-group network graph
    :param hub: Source node
    :param targets: Nodes worth reporting a path to
    :param max_path_length: Maximum hops; single-hop paths are also skipped
        because a direct edge is not an interesting progression
    :return: List of result rows
    """
    try:
        _, paths = nx.single_source_dijkstra(graph, hub, weight='distance')
    except Exception:
        return []

    results = []
    for node in targets:
        if node == hub or node not in paths:
            continue
        p = paths[node]
        if 1 < len(p) - 1 <= max_path_length:
            results.append(_path_to_row(graph, p))
    return results


def _select_hubs_and_periphery(graph, limit=20):
    """Pick the highest-degree and lowest-degree connected nodes.

    :return: Tuple of (hubs, periphery)
    """
    degrees = dict(graph.degree())
    sorted_nodes = sorted(degrees, key=degrees.get, reverse=True)
    hubs = sorted_nodes[:min(limit, len(sorted_nodes))]

    # Find periphery nodes (lowest degree, but degree > 0)
    connected = [n for n in sorted_nodes if degrees[n] > 0]
    periphery = connected[-min(limit, len(connected)):]

    return hubs, periphery


def find_transformation_paths(
    graph: nx.Graph,
    source_smiles: Optional[str] = None,
    target_smiles: Optional[str] = None,
    top_n_pairs: int = 20,
    max_path_length: int = 5,
    n_jobs: int = 4,
) -> pd.DataFrame:
    """
    Find shortest weighted paths between R-groups.

    Edge distance = 1/occurrence_count (prefers high-frequency transformations).
    Two modes:
    - Specific: source + target -> single path
    - Discovery: auto-select hub-to-hub and hub-to-periphery paths

    :param graph: R-group network graph
    :param source_smiles: Specific source R-group SMILES (or None for discovery)
    :param target_smiles: Specific target R-group SMILES (or None for discovery)
    :param top_n_pairs: Number of interesting paths to find in discovery mode
    :param max_path_length: Maximum hops in a path
    :param n_jobs: Number of parallel jobs
    :return: DataFrame with columns [source, target, path, path_length, path_weight,
             min_edge_weight]
    """
    cols = ['source', 'target', 'path', 'path_length', 'path_weight', 'min_edge_weight']

    if graph.number_of_nodes() == 0 or graph.number_of_edges() == 0:
        return pd.DataFrame(columns=cols)

    # --- Specific mode ---
    if source_smiles is not None and target_smiles is not None:
        return _specific_path(graph, source_smiles, target_smiles, max_path_length, cols)

    # --- Discovery mode ---
    hubs, periphery = _select_hubs_and_periphery(graph)
    n_hubs = len(hubs)
    # Hub-to-hub and hub-to-periphery paths
    targets = list(hubs) + list(periphery)

    if n_jobs > 1 and n_hubs > 2:
        all_results = Parallel(n_jobs=min(n_jobs, n_hubs), backend='threading')(
            delayed(_paths_from_hub)(graph, hub, targets, max_path_length) for hub in hubs
        )
    else:
        all_results = [_paths_from_hub(graph, hub, targets, max_path_length) for hub in hubs]

    # Flatten and deduplicate (normalize path direction)
    unique_rows = _dedupe_path_rows(all_results)

    if not unique_rows:
        return pd.DataFrame(columns=cols)

    df = pd.DataFrame(unique_rows)
    df = df.sort_values('path_weight').head(top_n_pairs).reset_index(drop=True)
    return df


def _path_to_row(graph: nx.Graph, path: list) -> dict:
    """Convert a path to a result row with edge weight info."""
    edge_weights = []
    for i in range(len(path) - 1):
        w = graph[path[i]][path[i + 1]].get('weight', 1)
        edge_weights.append(w)

    total_distance = sum(1.0 / w for w in edge_weights) if edge_weights else 0.0

    return {
        'source': path[0],
        'target': path[-1],
        'path': path,
        'path_length': len(path) - 1,
        'path_weight': total_distance,
        'min_edge_weight': min(edge_weights) if edge_weights else 0,
    }


# ---------------------------------------------------------------------------
# 2f. Orchestrator
# ---------------------------------------------------------------------------

def _run_phase(label, verbose, phase_times, key, work, describe):
    """Run one analysis phase, timing it and printing a one-line summary.

    :param label: Phase banner, e.g. '[Phase 1/5] Building R-group network...'
    :param verbose: Whether to print progress
    :param phase_times: Dict of timings, extended in place
    :param key: Key under which to record the elapsed time
    :param work: Zero-argument callable performing the phase
    :param describe: Callable turning the result into a summary string
    :return: Whatever work() returned
    """
    phase_start = time.time()
    if verbose:
        print(f"\n{label}", flush=True)

    result = work()

    phase_times[key] = time.time() - phase_start
    if verbose:
        print(f"  {describe(result)} ({phase_times[key]:.1f}s)", flush=True)

    return result


def analyze_rgroup_network(
    transformation_df: pd.DataFrame,
    rgroup_summary_df: pd.DataFrame,
    output_dir: str,
    output_format: str = 'parquet',
    min_edge_occurrence: int = 1,
    community_resolution: float = 1.0,
    max_gaps: int = 1000,
    min_gap_score: float = 0.1,
    top_n_paths: int = 20,
    max_path_length: int = 5,
    n_jobs: int = 4,
    verbose: bool = True,
) -> Dict[str, pd.DataFrame]:
    """
    Run full R-group co-occurrence network analysis.

    Phases:
    1. Build graph
    2. Detect communities
    3. Compute centrality metrics
    4. Analyze gaps
    5. Find transformation paths

    :param transformation_df: DataFrame with columns [rg_1, rg_2, occurrence_count]
    :param rgroup_summary_df: DataFrame with columns [Rgroup_SMILES, Occurrence_Count, ...]
    :param output_dir: Directory to save output files
    :param output_format: 'parquet' or 'csv'
    :param min_edge_occurrence: Minimum edge weight to include
    :param community_resolution: Louvain resolution parameter
    :param max_gaps: Maximum number of gaps to return
    :param min_gap_score: Minimum gap score threshold
    :param top_n_paths: Number of top paths in discovery mode
    :param max_path_length: Maximum hops per path
    :param n_jobs: Number of parallel jobs
    :param verbose: Print progress
    :return: Dict mapping name -> DataFrame for each analysis
    """
    total_start = time.time()
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    # Handle empty input
    if transformation_df is None or len(transformation_df) == 0:
        if verbose:
            print("Warning: Empty transformation data. Returning empty results.")
        results = _empty_results()
        _save_network_results(results, output_path, output_format, verbose)
        return results

    if verbose:
        print(f"\n{'='*60}")
        print("R-GROUP NETWORK ANALYSIS")
        print(f"{'='*60}")
        print(f"  Transformations: {len(transformation_df)}")
        print(f"  Unique R-groups: {len(rgroup_summary_df)}")

    phase_times = {}

    # Phase 1: Build graph
    graph = _run_phase(
        '[Phase 1/5] Building R-group network...', verbose, phase_times, 'build',
        lambda: build_rgroup_network(transformation_df, rgroup_summary_df, min_edge_occurrence),
        lambda g: f"Nodes: {g.number_of_nodes()}, Edges: {g.number_of_edges()}",
    )

    n_isolated_removed = len(rgroup_summary_df) - graph.number_of_nodes() if min_edge_occurrence > 1 else 0
    if verbose and n_isolated_removed > 0:
        print(f"  Removed {n_isolated_removed} isolated nodes (degree 0 after edge pruning)")

    # Phase 2: Community detection
    community_df = _run_phase(
        '[Phase 2/5] Detecting communities...', verbose, phase_times, 'communities',
        lambda: detect_communities(graph, resolution=community_resolution),
        lambda df: f"Communities found: {df['community_id'].nunique() if len(df) > 0 else 0}",
    )

    # Phase 3: Centrality metrics
    centrality_df = _run_phase(
        '[Phase 3/5] Computing centrality metrics...', verbose, phase_times, 'centrality',
        lambda: compute_centrality_metrics(graph, top_n=0, n_jobs=n_jobs),
        lambda df: f"Computed metrics for {len(df)} nodes",
    )

    # Phase 4: Gap analysis
    gaps_df = _run_phase(
        '[Phase 4/5] Analyzing network gaps...', verbose, phase_times, 'gaps',
        lambda: analyze_network_gaps(
            graph, community_df, rgroup_summary_df,
            max_gaps=max_gaps, min_gap_score=min_gap_score, n_jobs=n_jobs,
        ),
        lambda df: f"Gaps identified: {len(df)}",
    )

    # Phase 5: Transformation paths
    paths_df = _run_phase(
        '[Phase 5/5] Finding transformation paths...', verbose, phase_times, 'paths',
        lambda: find_transformation_paths(
            graph, top_n_pairs=top_n_paths, max_path_length=max_path_length, n_jobs=n_jobs,
        ),
        lambda df: f"Paths found: {len(df)}",
    )

    # Build summary
    summary_df = _build_network_summary(graph, community_df, centrality_df, gaps_df, paths_df)

    # Assemble results
    results = {
        'network_communities': community_df,
        'network_centrality': centrality_df,
        'network_gaps': gaps_df,
        'network_paths': paths_df,
        'network_summary': summary_df,
    }

    # Save all outputs
    _save_network_results(results, output_path, output_format, verbose)

    total_elapsed = time.time() - total_start
    if verbose:
        print("\n  Timing breakdown:")
        for phase_name, elapsed in phase_times.items():
            print(f"    {phase_name}: {elapsed:.1f}s")
        print(f"    Total: {total_elapsed:.1f}s")

    return results


# ---------------------------------------------------------------------------
# 2g. Private helpers
# ---------------------------------------------------------------------------

def _empty_results() -> Dict[str, pd.DataFrame]:
    """Return empty DataFrames with correct schemas."""
    return {
        'network_communities': pd.DataFrame(columns=[
            'Rgroup_SMILES', 'community_id', 'community_size',
            'Occurrence_Count', 'degree',
        ]),
        'network_centrality': pd.DataFrame(columns=[
            'Rgroup_SMILES', 'degree', 'weighted_degree',
            'betweenness_centrality', 'eigenvector_centrality',
            'hub_score', 'Occurrence_Count',
        ]),
        'network_gaps': _empty_gaps_df(),
        'network_paths': pd.DataFrame(columns=[
            'source', 'target', 'path', 'path_length',
            'path_weight', 'min_edge_weight',
        ]),
        'network_summary': pd.DataFrame(columns=['metric', 'value']),
    }


def _build_network_summary(
    graph: nx.Graph,
    community_df: pd.DataFrame,
    centrality_df: pd.DataFrame,
    gaps_df: pd.DataFrame,
    paths_df: pd.DataFrame,
) -> pd.DataFrame:
    """Compute graph-level summary metrics."""
    metrics = {
        'num_nodes': graph.number_of_nodes(),
        'num_edges': graph.number_of_edges(),
        'density': nx.density(graph) if graph.number_of_nodes() > 1 else 0.0,
        'num_connected_components': nx.number_connected_components(graph),
        'num_communities': community_df['community_id'].nunique() if len(community_df) > 0 else 0,
        'largest_community_size': community_df['community_size'].max() if len(community_df) > 0 else 0,
        'mean_degree': np.mean([d for _, d in graph.degree()]) if graph.number_of_nodes() > 0 else 0.0,
        'max_degree': max((d for _, d in graph.degree()), default=0),
        'num_gaps_found': len(gaps_df),
        'max_gap_score': gaps_df['gap_score'].max() if len(gaps_df) > 0 else 0.0,
        'num_paths_found': len(paths_df),
    }

    if centrality_df is not None and len(centrality_df) > 0:
        top_hub = centrality_df.iloc[0]
        metrics['top_hub_rgroup'] = top_hub['Rgroup_SMILES']
        metrics['top_hub_score'] = top_hub['hub_score']

    return pd.DataFrame([
        {'metric': k, 'value': str(v)} for k, v in metrics.items()
    ])


def _save_network_results(
    results: Dict[str, pd.DataFrame],
    output_dir: Path,
    output_format: str,
    verbose: bool,
) -> None:
    """Save all network analysis outputs."""
    ext = f".{output_format}"
    for name, df in results.items():
        filepath = output_dir / f"{name}{ext}"
        if output_format == 'parquet':
            # Convert list columns to strings for parquet compatibility
            df_save = df.copy()
            for col in df_save.columns:
                if df_save[col].apply(lambda x: isinstance(x, list)).any():
                    df_save[col] = df_save[col].apply(str)
            df_save.to_parquet(filepath, index=False)
        else:
            df.to_csv(filepath, index=False)

        if verbose:
            print(f"  Saved: {filepath.name} ({len(df)} rows)")
