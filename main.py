"""
Alinha sequências (FASTA) em um grafo (GFA ou De Bruijn de um FASTA).

  python3 main.py data/sample_ref.fasta data/sample_query.fasta -k 3
  python3 main.py grafo.gfa consultas.fasta --compare
  python3 main.py grafo.gfa consultas.fasta --source 0 --target 5
"""

import argparse

from alignment import DUMMY, GAP, align_full, align_hirschberg, get_walk
from file_io import read_fasta, read_gfa
from graph import build_de_bruijn_graph
from metrics import measure


def load_graph(path, k):
    if path.lower().endswith(".gfa"):
        return read_gfa(path)
    return build_de_bruijn_graph([seq for _, seq in read_fasta(path)], k)


def vertex_name(graph, v):
    return "dummy" if v == DUMMY else f"Vértice {v} ({graph.labels[v]})"


def print_vertices(graph):
    """Lista os números dos vértices, para escolher --source e --target."""
    for v, label in enumerate(graph.labels):
        print(f"{v}: {label} -> {graph.succ[v]}")
    print()


def print_alignment(text, width=70):
    """Mostra as três linhas do alinhamento em blocos de `width` colunas."""
    sequence, operations, walk = text.split("\n")
    for i in range(0, max(len(sequence), 1), width):
        print("Seq:  ", sequence[i:i + width])
        print("      ", operations[i:i + width])
        print("Grafo:", walk[i:i + width])
        print()


def print_result(graph, source, distance, columns, text):
    """Alinhamento, distância, extremos e passeio."""
    if distance == float("inf"):
        print("Distância de edição ótima: infinita")
        print("Não existe passeio entre o source e o target escolhidos.\n")
        return
    print_alignment(text)
    print(f"Distância de edição ótima: {distance}")
    spelled = "".join(b for _, b, _ in columns if b != GAP)
    print(f"Alinhamento ótimo: {spelled}\n")

    walk = get_walk(columns, source)
    if walk:  # só é vazio quando a sequência é vazia
        print(f"Source: {vertex_name(graph, walk[0])}")
        print(f"Target: {vertex_name(graph, walk[-1])}\n")
    print("Passeio:", " -> ".join("dummy" if v == DUMMY else str(v) for v in walk))
    removed = sum(v == DUMMY for _, _, v in columns)
    print(f"Caracteres removidos no dummy: {removed}\n")


def print_comparison(inputs):
    """Mede tempo e espaço dos dois algoritmos."""
    for name, algorithm in (("economia de espaço (gimenez):", align_hirschberg),
                            ("todas as camadas (jain):", align_full)):
        (distance, *_), seconds, peak = measure(algorithm, *inputs)
        print(f"{name:<29} distância {distance} | tempo {seconds:.4f} s | "
              f"pico de {peak / 1024:.1f} KiB")
    print()


def vertex(text):
    """Converte o valor de --source/--target: um número ou a palavra 'dummy'."""
    return DUMMY if text.lower() == "dummy" else int(text)


def main():
    parser = argparse.ArgumentParser(description="Alinhamento de sequências em grafos")
    parser.add_argument("graph", help="arquivo .gfa, ou FASTA para gerar o De Bruijn")
    parser.add_argument("query", help="FASTA com uma ou mais sequências")
    parser.add_argument("-k", type=int, default=3, help="tamanho do k-mer (padrão: 3)")
    parser.add_argument("--compare", action="store_true",
                        help="mede tempo e espaço das duas versões")
    parser.add_argument("--draw", metavar="PNG", help="salva um desenho do grafo")
    parser.add_argument("--source", type=vertex,
                        help="vértice inicial do passeio (número ou dummy)")
    parser.add_argument("--target", type=vertex,
                        help="vértice final do passeio (número ou dummy)")
    parser.add_argument("--vertices", action="store_true",
                        help="lista os vértices do grafo e seus sucessores")
    args = parser.parse_args()

    graph = load_graph(args.graph, args.k)
    for v in (args.source, args.target):
        if v not in (None, DUMMY) and not 0 <= v < len(graph):
            parser.error(f"vértice {v} não existe (use de 0 a {len(graph) - 1})")
    records = read_fasta(args.query)
    for name, query in records:
        if len(records) > 1:
            print(f"=== {name} ===")
        print(f"Sequência({len(query)} bases): {query}")
        print(f"Grafo: {len(graph)} vértices, {graph.num_edges()} arcos\n")
        if args.vertices:
            print_vertices(graph)
        inputs = (query, graph, args.source, args.target)
        print_result(graph, args.source, *align_hirschberg(*inputs))
        if args.compare:
            print_comparison(inputs)
    if args.draw:
        from visualizer import draw_graph
        draw_graph(graph, args.draw)


if __name__ == "__main__":
    main()
