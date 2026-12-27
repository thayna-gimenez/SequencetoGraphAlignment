"""Desenho opcional do grafo (requer networkx e matplotlib)."""


def draw_graph(graph, path):
    """Salva em `path` uma figura do grafo. Só é legível para grafos pequenos."""
    import matplotlib
    matplotlib.use("Agg")  # salva em arquivo, sem abrir janela
    import matplotlib.pyplot as plt
    import networkx as nx

    drawing = nx.DiGraph()
    drawing.add_nodes_from(range(len(graph)))
    drawing.add_edges_from((u, v) for u in range(len(graph)) for v in graph.succ[u])
    names = {v: f"{v}:{label}" for v, label in enumerate(graph.labels)}
    plt.figure(figsize=(8, 6))
    nx.draw(drawing, nx.spring_layout(drawing, seed=42), labels=names,
            node_color="lightgreen", node_size=900, font_size=9,
            connectionstyle="arc3,rad=0.15")
    plt.savefig(path, dpi=150)
    plt.close()
