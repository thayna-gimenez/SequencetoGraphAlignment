"""
Concentra toda a lógica algorítmica de programação dinâmica e caminhamento em grafos: 
o Dijkstra ingênuo (align_naive), a versão otimizada em espaço (align_fast), 
e o divisor-e-conquista adaptado (align_hirschberg).
"""

import heapq
import itertools
import numpy as np
from models import Vertex, CHAR_TO_INT, GAP_INT, DUMMY_INT

def edit_distance_cost(x: int, y: int) -> int:
    return 0 if x == y else 1

def propagate_insertion(dist, G, cost_fn, use_source_label):
    dist = dict(dist)
    INF = float("inf")
    pq = [(d, v) for v, d in dist.items() if v != DUMMY_INT]
    heapq.heapify(pq)
    visited = set()
    while pq:
        d, v = heapq.heappop(pq)
        if v in visited:
            continue
        if d > dist.get(v, INF):
            continue
        visited.add(v)
        lbl_v = G[v].lb
        for w in G[v].adj:
            lbl = lbl_v if use_source_label else G[w].lb
            nd = d + cost_fn(GAP_INT, lbl)
            if nd < dist.get(w, INF):
                dist[w] = nd
                heapq.heappush(pq, (nd, w))
    return dist

def forward_layer(query, G, cost_fn, start_vertices="*", initial_dist=None, use_source_label=False):
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else:
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    n = len(G)
    starts = set(range(n)) if start_vertices == "*" else set(start_vertices)
    INF = float("inf")

    if initial_dist is None:
        prev_layer = {DUMMY_INT: 0.0}
        use_dummy = True
    else:
        prev_layer = propagate_insertion(initial_dist, G, cost_fn, use_source_label)
        use_dummy = False

    for i in range(1, m + 1):
        qchar = q_ints[i - 1]
        curr_layer = {}
        for v, d in prev_layer.items():
            if use_dummy and v == DUMMY_INT:
                nd = d + cost_fn(qchar, GAP_INT)
                if nd < curr_layer.get(DUMMY_INT, INF):
                    curr_layer[DUMMY_INT] = nd
                for w in starts:
                    nd = d + cost_fn(qchar, G[w].lb)
                    if nd < curr_layer.get(w, INF):
                        curr_layer[w] = nd
            else:
                lbl_v = G[v].lb
                for w in G[v].adj:
                    lbl = lbl_v if use_source_label else G[w].lb
                    nd = d + cost_fn(qchar, lbl)
                    if nd < curr_layer.get(w, INF):
                        curr_layer[w] = nd
                nd = d + cost_fn(qchar, GAP_INT)
                if nd < curr_layer.get(v, INF):
                    curr_layer[v] = nd
        prev_layer = propagate_insertion(curr_layer, G, cost_fn, use_source_label)
    return prev_layer

def reverse_graph(G):
    Grev = [Vertex(lb=v.lb, adj=np.array([], dtype=np.int32)) for v in G]
    for u, vertex in enumerate(G):
        for w in vertex.adj:
            Grev[w].adj = np.append(Grev[w].adj, u).astype(np.int32)
    return Grev

def align_naive(query, G, cost_fn, start_vertices="*", end_vertices="*", initial_dist=None):
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else:
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    n = len(G)
    starts = set(range(n)) if start_vertices == "*" else set(start_vertices)
    ends = set(range(n)) if end_vertices == "*" else set(end_vertices)

    INF = float("inf")
    dist = {}
    prev = {}
    counter = itertools.count()
    pq = []

    if initial_dist is None:
        dist[(0, DUMMY_INT)] = 0
        prev[(0, DUMMY_INT)] = None
        heapq.heappush(pq, (0, next(counter), (0, DUMMY_INT)))
        use_dummy = True
    else:
        use_dummy = False
        for v, d in initial_dist.items():
            dist[(0, v)] = d
            prev[(0, v)] = None
            heapq.heappush(pq, (d, next(counter), (0, v)))

    while pq:
        d, _, (i, v) = heapq.heappop(pq)
        if d > dist.get((i, v), INF):
            continue

        if use_dummy and v == DUMMY_INT:
            if i < m:
                qchar = q_ints[i]
                nd = d + cost_fn(qchar, GAP_INT)
                nstate = (i + 1, DUMMY_INT)
                if nd < dist.get(nstate, INF):
                    dist[nstate] = nd
                    prev[nstate] = ((i, v), qchar, GAP_INT)
                    heapq.heappush(pq, (nd, next(counter), nstate))
                for w in starts:
                    nd = d + cost_fn(qchar, G[w].lb)
                    nstate = (i + 1, w)
                    if nd < dist.get(nstate, INF):
                        dist[nstate] = nd
                        prev[nstate] = ((i, v), qchar, G[w].lb)
                        heapq.heappush(pq, (nd, next(counter), nstate))
            continue

        if i < m:
            qchar = q_ints[i]
            for w in G[v].adj:
                nd = d + cost_fn(qchar, G[w].lb)
                nstate = (i + 1, w)
                if nd < dist.get(nstate, INF):
                    dist[nstate] = nd
                    prev[nstate] = ((i, v), qchar, G[w].lb)
                    heapq.heappush(pq, (nd, next(counter), nstate))
            nd = d + cost_fn(qchar, GAP_INT)
            nstate = (i + 1, v)
            if nd < dist.get(nstate, INF):
                dist[nstate] = nd
                prev[nstate] = ((i, v), qchar, GAP_INT)
                heapq.heappush(pq, (nd, next(counter), nstate))

        for w in G[v].adj:
            nd = d + cost_fn(GAP_INT, G[w].lb)
            nstate = (i, w)
            if nd < dist.get(nstate, INF):
                dist[nstate] = nd
                prev[nstate] = ((i, v), GAP_INT, G[w].lb)
                heapq.heappush(pq, (nd, next(counter), nstate))

    best_state, best_dist = None, INF
    for v in ends:
        state = (m, v)
        if dist.get(state, INF) < best_dist:
            best_dist, best_state = dist[state], state

    if best_state is None:
        return INF, np.empty((0, 3), dtype=np.int32)

    alignment = []
    state = best_state
    while prev.get(state) is not None:
        p, qchar, gchar = prev[state]
        node_id = -1 if (use_dummy and state[1] == DUMMY_INT) else state[1]
        alignment.append((qchar, gchar, node_id))
        state = p
    alignment.reverse()
    return best_dist, np.array(alignment, dtype=np.int32)

def align_fast(query, G, cost_fn, start_vertices="*", end_vertices="*", initial_dist=None):
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else:
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    n = len(G)
    starts = set(range(n)) if start_vertices == "*" else set(start_vertices)
    ends = set(range(n)) if end_vertices == "*" else set(end_vertices)
    INF = float("inf")

    if initial_dist is None:
        prev_layer = {DUMMY_INT: 0.0}
        use_dummy = True
    else:
        prev_layer = propagate_insertion(initial_dist, G, cost_fn, use_source_label=False)
        use_dummy = False

    for i in range(1, m + 1):
        qchar = q_ints[i - 1]
        curr_layer = {}
        for v, d in prev_layer.items():
            if use_dummy and v == DUMMY_INT:
                nd = d + cost_fn(qchar, GAP_INT)
                if nd < curr_layer.get(DUMMY_INT, INF):
                    curr_layer[DUMMY_INT] = nd
                for w in starts:
                    nd = d + cost_fn(qchar, G[w].lb)
                    if nd < curr_layer.get(w, INF):
                        curr_layer[w] = nd
            else:
                for w in G[v].adj:
                    nd = d + cost_fn(qchar, G[w].lb)
                    if nd < curr_layer.get(w, INF):
                        curr_layer[w] = nd
                nd = d + cost_fn(qchar, GAP_INT)
                if nd < curr_layer.get(v, INF):
                    curr_layer[v] = nd
        prev_layer = propagate_insertion(curr_layer, G, cost_fn, use_source_label=False)

    best = INF
    for v in ends:
        if prev_layer.get(v, INF) < best:
            best = prev_layer[v]
    return best

def align_hirschberg(query, G, cost_fn, start_vertices="*", end_vertices="*", initial_dist=None, base_case_len=1):
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else:
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    if m <= base_case_len:
        return align_naive(q_ints, G, cost_fn, start_vertices=start_vertices, end_vertices=end_vertices, initial_dist=initial_dist)

    n = len(G)
    mid = m // 2
    left_q, right_q = q_ints[:mid], q_ints[mid:]

    M = forward_layer(left_q, G, cost_fn, start_vertices=start_vertices, initial_dist=initial_dist, use_source_label=False)

    Grev = reverse_graph(G)
    ends = set(range(n)) if end_vertices == "*" else set(end_vertices)
    MR = forward_layer(right_q[::-1], Grev, cost_fn, initial_dist={u: 0.0 for u in ends}, use_source_label=True)

    INF = float("inf")
    best_v, best_cost = None, INF
    for v in range(n):
        c = M.get(v, INF) + MR.get(v, INF)
        if c < best_cost:
            best_cost, best_v = c, v

    dummy_cost = M.get(DUMMY_INT, INF)
    if dummy_cost < INF:
        right_fresh_cost = align_fast(right_q, G, cost_fn, start_vertices=start_vertices, end_vertices=end_vertices, initial_dist=None)
        not_landed_cost = dummy_cost + right_fresh_cost
    else:
        not_landed_cost = INF

    if not_landed_cost < best_cost:
        left_align = np.empty((len(left_q), 3), dtype=np.int32)
        for idx, val in enumerate(left_q):
            left_align[idx] = [val, GAP_INT, -1]
        right_dist, right_align = align_hirschberg(right_q, G, cost_fn, start_vertices=start_vertices, end_vertices=end_vertices, initial_dist=None, base_case_len=base_case_len)
        return dummy_cost + right_dist, np.concatenate([left_align, right_align], axis=0)

    if best_v is None:
        return INF, np.empty((0, 3), dtype=np.int32)

    left_dist, left_align = align_hirschberg(left_q, G, cost_fn, start_vertices=start_vertices, end_vertices={best_v}, initial_dist=initial_dist, base_case_len=base_case_len)
    right_dist, right_align = align_hirschberg(right_q, G, cost_fn, start_vertices={best_v}, end_vertices=end_vertices, initial_dist={best_v: 0.0}, base_case_len=base_case_len)
    return left_dist + right_dist, np.concatenate([left_align, right_align], axis=0)