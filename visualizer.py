import numpy as np
import networkx as nx
import matplotlib.pyplot as plt

INT_TO_CHAR = {0: '-', 1: 'A', 2: 'C', 3: 'G', 4: 'T', 5: 'δ'}

def draw_flat_sequence_graph(g_flat: np.ndarray, title="Grafo de Sequências Plano", layout="row"):
    """
    Desenha o grafo a partir de sua estrutura matemática plana unidimensional.
    """
    Gnx = nx.DiGraph()
    total_vertices = len(g_flat) // 5
    dummy_id = total_vertices - 1

    for u in range(total_vertices):
        lbl_code = g_flat[5 * u]
        lbl_char = INT_TO_CHAR.get(lbl_code, str(lbl_code))
        role = f"v_{u}" if u != dummy_id else "DUMMY"
        Gnx.add_node(u, label=f"{role}:{lbl_char}")

    for u in range(total_vertices):
        for offset in [1, 2, 3, 4]:
            v = g_flat[5 * u + offset]
            if v != -1:
                Gnx.add_edge(u, v)

    if layout == "row":
        pos = {u: (u, 0 if u != dummy_id else 1) for u in range(total_vertices)}
    else:
        pos = nx.spring_layout(Gnx, seed=42, k=0.9)

    plt.figure(figsize=(max(6, total_vertices * 1.2), 4 if layout == "row" else 7))
    nx.draw(
        Gnx, pos,
        labels=nx.get_node_attributes(Gnx, "label"),
        with_labels=True,
        node_color="lightgreen", node_size=1200,
        font_size=8, font_weight="bold",
        arrowsize=14, connectionstyle="arc3,rad=0.2",
    )
    plt.title(title)
    plt.axis("off")
    plt.show()