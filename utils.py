"""
Isola ferramentas de desenho de grafos (usando matplotlib/networkx), 
parser do formato .gfa e funções auxiliares de depuração e formatação de alinhamento.
"""

import numpy as np
import networkx as nx
import matplotlib.pyplot as plt
from models import Vertex, INT_TO_CHAR, GAP_INT

def parse_gfa(path: str):
    labels = {}
    edges = []
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\\n").split("\\t")
            if not parts or parts[0] == "":
                continue
            if parts[0] == "S":
                seg_id, seq = parts[1], parts[2]
                assert len(seq) == 1, f"esperava rótulo de 1 caractere, veio {seq!r}"
                labels[seg_id] = seq
            elif parts[0] == "L":
                src, src_o, dst, dst_o, overlap = parts[1], parts[2], parts[3], parts[4], parts[5]
                assert src_o == "+" and dst_o == "+", "orientação inesperada"
                assert overlap == "0M", "overlap inesperado"
                edges.append((src, dst))

    id_map = {gfa_id: i for i, gfa_id in enumerate(labels.keys())}
    G = [Vertex(lb=labels[gfa_id], adj=np.array([], dtype=int)) for gfa_id in labels.keys()]
    for src, dst in edges:
        G[id_map[src]].adj = np.append(G[id_map[src]].adj, id_map[dst])
    return G, id_map

def validate_alignment(query, G, alignment, cost_fn, expected_dist):
    reconstructed_query = "".join(INT_TO_CHAR[int(q)] for q, g, v in alignment if q != GAP_INT)
    if reconstructed_query != query:
        return False, f"query reconstruída {reconstructed_query!r} != {query!r}"

    c = sum(cost_fn(q, g) for q, g, _ in alignment)
    if abs(c - expected_dist) > 1e-9:
        return False, f"custo do alinhamento {c} != distância esperada {expected_dist}"

    real_vids = [int(v) for q, g, v in alignment if v != -1]
    for a, b in zip(real_vids, real_vids[1:]):
        if a == b:
            continue
        if b not in G[a].adj:
            return False, f"transição inválida: {a} -> {b} não é aresta"
    for q, g, v in alignment:
        if v != -1 and g != GAP_INT and g != G[int(v)].lb:
            return False, f"rótulo incompatível: ({q},{g},{v})"
    return True, "ok"

def print_alignment_wrapped(alignment, width=100):
    top = "".join(INT_TO_CHAR[int(a[0])] for a in alignment)
    bot = "".join(INT_TO_CHAR[int(a[1])] if a[2] != -1 else "-" for a in alignment)
    mid = "".join("|" if top[i] == bot[i] else " " for i in range(len(top)))
    for i in range(0, len(top), width):
        print("query: " + top[i:i + width])
        print("       " + mid[i:i + width])
        print("path : " + bot[i:i + width])
        print()