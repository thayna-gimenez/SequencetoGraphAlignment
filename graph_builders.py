"""
Contém as lógicas de construção do Grafo de de Bruijn e a conversão dele para o Grafo de Sequências Simples
"""

import numpy as np
from models import Vertex, CHAR_TO_INT

def build_de_bruijn_graph(seq: str, k: int) -> dict:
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

def build_sequence_graph(debruijn_graph: dict) -> list[Vertex]:
    indegree = {km: 0 for km in debruijn_graph}
    for u, neighbors in debruijn_graph.items():
        for v in neighbors:
            indegree[v] = indegree.get(v, 0) + 1

    G = []
    last_id = {}

    for kmer in debruijn_graph:
        if indegree.get(kmer, 0) == 0:
            prev = None
            for ch in kmer:
                idx = len(G)
                ch_int = CHAR_TO_INT.get(ch, 1)
                G.append(Vertex(lb=ch_int, adj=np.array([], dtype=np.int32)))
                if prev is not None:
                    G[prev].adj = np.append(G[prev].adj, idx).astype(np.int32)
                prev = idx
            last_id[kmer] = prev
        else: 
            idx = len(G)
            ch_int = CHAR_TO_INT.get(kmer[-1], 1)
            G.append(Vertex(lb=ch_int, adj=np.array([], dtype=np.int32)))
            last_id[kmer] = idx

    for u, neighbors in debruijn_graph.items():
        for v in neighbors:
            G[last_id[u]].adj = np.append(G[last_id[u]].adj, last_id[v]).astype(np.int32)

    return G