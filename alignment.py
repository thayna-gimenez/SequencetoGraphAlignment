import numpy as np
import heapq

CHAR_TO_INT = {'-': 0, 'A': 1, 'C': 2, 'G': 3, 'T': 4, 'DUMMY': 5}
INT_TO_CHAR = {0: '-', 1: 'A', 2: 'C', 3: 'G', 4: 'T', 5: 'δ'}
GAP_INT = 0

def edit_distance_cost(x: int, y: int) -> int:
    return 0 if x == y else 1

def propagate_insertion(dist: dict, g_flat: np.ndarray, cost_fn, use_source_label: bool) -> dict:
    """
    Relaxamento de caminhos de inserção dentro de uma mesma camada (Dijkstra interno).
    """
    dist = dict(dist)
    INF = float("inf")
    total_vertices = len(g_flat) // 5
    dummy_id = total_vertices - 1
    pq = [(d, v) for v, d in dist.items() if v != dummy_id]
    heapq.heapify(pq) 
    visited = set()
    offset_map = {1: 1, 2: 2, 3: 3, 4: 4}

    while pq:
        d, v = heapq.heappop(pq)
        if v in visited:
            continue
        if d > dist.get(v, INF):
            continue
        visited.add(v)
        v_start = 5 * v
        lbl_v = g_flat[v_start]
        for target_char, offset in offset_map.items():
            w = g_flat[v_start + offset]
            if w != -1:
                lbl = lbl_v if use_source_label else target_char
                nd = d + cost_fn(GAP_INT, lbl)
                if nd < dist.get(w, INF):
                    dist[w] = nd
                    heapq.heappush(pq, (nd, w))
    return dist

def forward_layer(query, g_flat, cost_fn, start_vertices="*", initial_dist=None, use_source_label=False):
    """
    Computa a programação dinâmica para uma camada completa usando espaço linear.
    """
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else:
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    total_vertices = len(g_flat) // 5
    dummy_id = total_vertices - 1
    starts = set(range(dummy_id)) if start_vertices == "*" else set(start_vertices)
    INF = float("inf")

    if initial_dist is None:
        prev_layer = {dummy_id: 0.0}
        use_dummy = True
    else:
        prev_layer = propagate_insertion(initial_dist, g_flat, cost_fn, use_source_label)
        use_dummy = False

    offset_map = {1: 1, 2: 2, 3: 3, 4: 4}

    for i in range(1, m + 1):
        qchar = q_ints[i - 1]
        curr_layer = {}
        for v, d in prev_layer.items():
            v_start = 5 * v
            if use_dummy and v == dummy_id:
                nd = d + cost_fn(qchar, GAP_INT)
                if nd < curr_layer.get(dummy_id, INF):
                    curr_layer[dummy_id] = nd
                for w in starts:
                    w_start = 5 * w
                    label_w = g_flat[w_start]
                    nd = d + cost_fn(qchar, label_w)
                    if nd < curr_layer.get(w, INF):
                        curr_layer[w] = nd
            else: 
                lbl_v = g_flat[v_start]
                for target_char, offset in offset_map.items():
                    w = g_flat[v_start + offset]
                    if w != -1:
                        lbl = lbl_v if use_source_label else target_char
                        nd = d + cost_fn(qchar, lbl)
                        if nd < curr_layer.get(w, INF):
                            curr_layer[w] = nd
                nd = d + cost_fn(qchar, GAP_INT)
                if nd < curr_layer.get(v, INF):
                    curr_layer[v] = nd

        prev_layer = propagate_insertion(curr_layer, g_flat, cost_fn, use_source_label)

    return prev_layer

def reverse_graph(g_flat: np.ndarray) -> np.ndarray:
    """
    Inverte todas as arestas de um grafo flat gerando uma estrutura reversa.
    """
    total_vertices = len(g_flat) // 5
    dummy_id = total_vertices - 1
    rev_flat = np.full(total_vertices * 5, -1, dtype=np.int32)

    for u in range(total_vertices):
        rev_flat[5 * u] = g_flat[5 * u]

    offset_map = {1: 1, 2: 2, 3: 3, 4: 4}
    for u in range(dummy_id):
        u_start = 5 * u
        for target_char, offset in offset_map.items():
            w = g_flat[u_start + offset]
            if w != -1:
                label_u = g_flat[5 * u]
                offset_u = offset_map[label_u]
                rev_flat[5 * w + offset_u] = u
    return rev_flat

def align_naive(query, g_flat, cost_fn, start_vertices="*", end_vertices="*", initial_dist=None):
    """
    Algoritmo de Dijkstra ingênuo sobre o grafo expandido para recuperar o traceback ótimo.
    """
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else: 
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    total_vertices = len(g_flat) // 5
    dummy_id = total_vertices - 1
    starts = set(range(dummy_id)) if start_vertices == "*" else set(start_vertices)
    ends = set(range(dummy_id)) if end_vertices == "*" else set(end_vertices)
    INF = float("inf")

    dist = {}
    prev = {}
    pq = []

    if initial_dist is None:
        dist[(0, dummy_id)] = 0.0
        prev[(0, dummy_id)] = None
        heapq.heappush(pq, (0.0, (0, dummy_id)))
        use_dummy = True
    else:
        use_dummy = False
        for v, d in initial_dist.items():
            dist[(0, v)] = d
            prev[(0, v)] = None
            heapq.heappush(pq, (d, (0, v)))

    offset_map = {1: 1, 2: 2, 3: 3, 4: 4}

    while pq:
        d, (i, v) = heapq.heappop(pq)
        if d > dist.get((i, v), INF):
            continue

        v_start = 5 * v
        if use_dummy and v == dummy_id:
            if i < m:
                qchar = q_ints[i]
                nd = d + cost_fn(qchar, GAP_INT)
                nstate = (i + 1, dummy_id)
                if nd < dist.get(nstate, INF):
                    dist[nstate] = nd
                    prev[nstate] = ((i, v), qchar, GAP_INT)
                    heapq.heappush(pq, (nd, nstate))
                for w in starts:
                    w_start = 5 * w
                    label_w = g_flat[w_start]
                    nd = d + cost_fn(qchar, label_w)
                    nstate = (i + 1, w)
                    if nd < dist.get(nstate, INF):
                        dist[nstate] = nd
                        prev[nstate] = ((i, v), qchar, label_w)
                        heapq.heappush(pq, (nd, nstate))
            continue

        if i < m:
            qchar = q_ints[i]
            for target_char, offset in offset_map.items():
                w = g_flat[v_start + offset]
                if w != -1:
                    nd = d + cost_fn(qchar, target_char)
                    nstate = (i + 1, w)
                    if nd < dist.get(nstate, INF):
                        dist[nstate] = nd
                        prev[nstate] = ((i, v), qchar, target_char)
                        heapq.heappush(pq, (nd, nstate))

            nd = d + cost_fn(qchar, GAP_INT)
            nstate = (i + 1, v)
            if nd < dist.get(nstate, INF):
                dist[nstate] = nd
                prev[nstate] = ((i, v), qchar, GAP_INT)
                heapq.heappush(pq, (nd, nstate))

        for target_char, offset in offset_map.items():
            w = g_flat[v_start + offset]
            if w != -1:
                nd = d + cost_fn(GAP_INT, target_char)
                nstate = (i, w)
                if nd < dist.get(nstate, INF):
                    dist[nstate] = nd
                    prev[nstate] = ((i, v), GAP_INT, target_char)
                    heapq.heappush(pq, (nd, nstate))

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
        node_id = -1 if (use_dummy and state[1] == dummy_id) else state[1]
        alignment.append((qchar, gchar, node_id))
        state = p
    alignment.reverse()
    return best_dist, np.array(alignment, dtype=np.int32)

def align_hirschberg(query, g_flat, cost_fn, start_vertices="*", end_vertices="*", initial_dist=None, base_case_len=1):
    """
    Hirschberg adaptado de espaço linear O(|V|) que recupera o traceback completo.
    """
    if isinstance(query, str):
        q_ints = np.array([CHAR_TO_INT.get(c, 1) for c in query], dtype=np.int32)
    else:
        q_ints = np.asarray(query, dtype=np.int32)

    m = len(q_ints)
    if m <= base_case_len:
        return align_naive(q_ints, g_flat, cost_fn, start_vertices=start_vertices, end_vertices=end_vertices, initial_dist=initial_dist)

    total_vertices = len(g_flat) // 5
    dummy_id = total_vertices - 1
    mid = m // 2
    left_q, right_q = q_ints[:mid], q_ints[mid:]

    M = forward_layer(left_q, g_flat, cost_fn, start_vertices=start_vertices, initial_dist=initial_dist, use_source_label=False)

    Grev = reverse_graph(g_flat)
    ends = set(range(dummy_id)) if end_vertices == "*" else set(end_vertices)
    MR = forward_layer(right_q[::-1], Grev, cost_fn, initial_dist={u: 0.0 for u in ends}, use_source_label=True)

    INF = float("inf")
    best_v, best_cost = None, INF
    for v in range(dummy_id):
        c = M.get(v, INF) + MR.get(v, INF)
        if c < best_cost:
            best_cost, best_v = c, v

    dummy_cost = M.get(dummy_id, INF)
    if dummy_cost < INF:
        right_fresh_layer = forward_layer(right_q, g_flat, cost_fn, start_vertices=start_vertices, initial_dist=None, use_source_label=False)
        right_fresh_cost = min(right_fresh_layer.get(v, INF) for v in ends) if ends else INF
        not_landed_cost = dummy_cost + right_fresh_cost
    else:
        not_landed_cost = INF

    if not_landed_cost < best_cost:
        left_align = np.empty((len(left_q), 3), dtype=np.int32)
        for idx, val in enumerate(left_q):
            left_align[idx] = [val, GAP_INT, -1]

        right_dist, right_align = align_hirschberg(
            right_q, g_flat, cost_fn, start_vertices=start_vertices, end_vertices=end_vertices,
            initial_dist=None, base_case_len=base_case_len
        )
        return dummy_cost + right_dist, np.concatenate([left_align, right_align], axis=0)

    if best_v is None:
        return INF, np.empty((0, 3), dtype=np.int32)

    left_dist, left_align = align_hirschberg(
         left_q, g_flat, cost_fn, start_vertices=start_vertices, end_vertices={best_v},
         initial_dist=initial_dist, base_case_len=base_case_len
    )
    right_dist, right_align = align_hirschberg(
         right_q, g_flat, cost_fn, start_vertices={best_v}, end_vertices=end_vertices,
         initial_dist={best_v: 0.0}, base_case_len=base_case_len
    )

    return left_dist + right_dist, np.concatenate([left_align, right_align], axis=0)