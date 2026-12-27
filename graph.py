"""Grafo de sequências simples: cada vértice tem um único caractere."""

from collections import Counter


class SequenceGraph:
    """
    labels[v] : caractere do vértice v
    succ[v]   : lista de vértices w com arco v -> w
    pred[v]   : lista de vértices u com arco u -> v

    Usamos listas de adjacência, e não um vetor com uma posição por letra
    (A, C, G, T), porque um vértice pode ter vários vizinhos com o MESMO rótulo.
    Guardar também `pred` evita construir o grafo reverso a cada chamada.
    """

    def __init__(self, labels=()):
        self.labels = list(labels)
        self.succ = [[] for _ in self.labels]
        self.pred = [[] for _ in self.labels]

    def __len__(self):
        return len(self.labels)

    def num_edges(self):
        return sum(len(neighbors) for neighbors in self.succ)

    def add_edge(self, u, v):
        """Adiciona o arco u -> v (arcos repetidos são ignorados)."""
        if v not in self.succ[u]:
            self.succ[u].append(v)
            self.pred[v].append(u)

    def add_chain(self, text):
        """Cria um caminho que soletra `text` e devolve os vértices criados."""
        first = len(self.labels)
        ids = list(range(first, first + len(text)))
        for char in text:
            self.labels.append(char)
            self.succ.append([])
            self.pred.append([])
        for u, v in zip(ids, ids[1:]):
            self.add_edge(u, v)
        return ids


def build_de_bruijn_graph(sequences, k):
    """
    Constrói o grafo de De Bruijn das sequências e o converte em grafo de
    sequências simples (Jain et al., Seção 4.5.4):
      - k-mer com grau de entrada 0  -> cadeia com os k caracteres;
      - k-mer com grau de entrada >= 1 -> um vértice com o último caractere.
    """
    if k < 1:
        raise ValueError("k deve ser >= 1")

    kmers, edges = {}, {}  # dicionários usados como conjuntos ordenados
    for seq in sequences:
        if len(seq) < k:
            raise ValueError(f"sequência de tamanho {len(seq)} é menor que k={k}")
        previous = None
        for i in range(len(seq) - k + 1):
            kmer = seq[i:i + k]
            kmers[kmer] = True
            if previous is not None:
                edges[previous, kmer] = True
            previous = kmer

    in_degree = Counter(v for _, v in edges)
    graph = SequenceGraph()
    vertices = {}
    for kmer in kmers:
        text = kmer if in_degree[kmer] == 0 else kmer[-1]
        vertices[kmer] = graph.add_chain(text)
    for u, v in edges:
        graph.add_edge(vertices[u][-1], vertices[v][0])
    return graph
