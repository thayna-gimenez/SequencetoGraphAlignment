import numpy as np

# Reimportações locais para isolamento
CHAR_TO_INT = {'-': 0, 'A': 1, 'C': 2, 'G': 3, 'T': 4, 'DUMMY': 5}

def build_de_bruijn_graph(seq: str, k: int) -> dict:
    """
    Constrói o grafo de de Bruijn de uma sequência.
    """
    if k < 1:
        raise ValueError("k deve ser >= 1.")
    if len(seq) < k:
        raise ValueError(f"A sequência (tamanho {len(seq)}) deve ter pelo menos tamanho k={k}.")

    kmers = [seq[i:i + k] for i in range(len(seq) - k + 1)]
    graph = {km: [] for km in kmers}
    seen_edges = set()
    for i in range(len(kmers) - 1):
        u, v = kmers[i], kmers[i + 1]
        if (u, v) not in seen_edges:
            graph[u].append(v)
            seen_edges.add((u, v))
    return graph

def build_flat_sequence_graph(debruijn_graph: dict) -> np.ndarray:
    """
    Gera o Grafo de Sequências simples (com 1 caractere por nó) no vetor plano do NumPy
    diretamente a partir do grafo de de Bruijn de dicionários.
    """
    # Calcula os in-degrees de cada k-mer
    in_degrees = {kmer: 0 for kmer in debruijn_graph}
    for u, neighbors in debruijn_graph.items():
        for v in neighbors:
            if v in in_degrees:
                in_degrees[v] += 1

    # Reconstrói os nós expandidos usando a regra do paper
    # (k-mers com in-degree 0 viram cadeias de k nós; in-degree >= 1 viram 1 único nó)
    expanded_nodes = []
    kmer_to_flat_ids = {}
    current_id = 0

    for kmer, in_deg in sorted(debruijn_graph.items()):
        k = len(kmer)
        if in_deg == 0:
            # Cria uma cadeia de k vértices individuais
            ids = []
            for char in kmer:
                lbl_int = CHAR_TO_INT.get(char, 1)
                expanded_nodes.append([lbl_int, []])
                ids.append(current_id)
                current_id += 1
            kmer_to_flat_ids[kmer] = ids
            # Conecta a cadeia internamente
            for i in range(len(ids) - 1):
                expanded_nodes[ids[i]][1].append(ids[i+1])
        else:
            # Cria um único nó rotulado com o último caractere do k-mer
            lbl_int = CHAR_TO_INT.get(kmer[-1], 1)
            expanded_nodes.append([lbl_int, []])
            kmer_to_flat_ids[kmer] = [current_id]
            current_id += 1

    # Conecta as arestas de de Bruijn no grafo plano expandido
    for u, neighbors in debruijn_graph.items():
        u_last_id = kmer_to_flat_ids[u][-1]
        for v in neighbors:
            v_first_id = kmer_to_flat_ids[v][0]
            if v_first_id not in expanded_nodes[u_last_id][1]:
                expanded_nodes[u_last_id][1].append(v_first_id)

    num_real_vertices = len(expanded_nodes)
    total_vertices = num_real_vertices + 1
    dummy_id = num_real_vertices

    # Aloca e preenche o vetor flat de 5 posições por nó
    flat_graph = np.full(total_vertices * 5, -1, dtype=np.int32)
    offset_map = {1: 1, 2: 2, 3: 3, 4: 4}

    for u in range(num_real_vertices):
        lbl, neighbors = expanded_nodes[u]
        u_start = 5 * u
        flat_graph[u_start] = lbl
        for w in neighbors:
            lbl_w = expanded_nodes[w][0]
            if lbl_w in offset_map:
                offset = offset_map[lbl_w]
                flat_graph[u_start + offset] = w

    # Configura o nó Dummy
    dummy_start = 5 * dummy_id
    flat_graph[dummy_start] = 5

    # Conecta o Dummy a nós de in-degree 0
    flat_in_degrees = np.zeros(num_real_vertices, dtype=np.int32)
    for u in range(num_real_vertices):
        for offset in [1, 2, 3, 4]:
            target = flat_graph[5 * u + offset]
            if target != -1:
                flat_in_degrees[target] += 1

    for u in range(num_real_vertices):
        if flat_in_degrees[u] == 0:
            lbl_u = expanded_nodes[u][0]
            if lbl_u in offset_map:
                offset = offset_map[lbl_u]
                if flat_graph[dummy_start + offset] == -1:
                    flat_graph[dummy_start + offset] = u

    return flat_graph