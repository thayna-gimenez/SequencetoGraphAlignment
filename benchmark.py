"""
Compara tempo e espaço das duas versões com DNA mitocondrial verdadeiro:
trechos do chimpanzé alinhados no grafo de De Bruijn do humano.

  python3 benchmark.py [--bases 2000] [-k 11] [--sizes 25 50 100 200 400 800]
"""

import argparse
import os

from alignment import align_full, align_hirschberg
from file_io import read_fasta
from graph import build_de_bruijn_graph
from metrics import measure

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def main():
    parser = argparse.ArgumentParser(description="Mede tempo e espaço na prática")
    parser.add_argument("--bases", type=int, default=2000, help="bases da referência")
    parser.add_argument("-k", type=int, default=11)
    parser.add_argument("--sizes", type=int, nargs="+",
                        default=[25, 50, 100, 200, 400, 800], help="valores de m")
    args = parser.parse_args()

    human = read_fasta(os.path.join(DATA, "MT-human.fa"))[0][1]
    chimp = read_fasta(os.path.join(DATA, "MT-chimp.fa"))[0][1]
    graph = build_de_bruijn_graph([human[:args.bases]], args.k)
    print(f"Grafo: {len(graph)} vértices, {graph.num_edges()} arcos (k={args.k})\n")
    print("              |        tempo (s)         |     pico de memória (KiB)")
    print("    m  dist.  |  completo  econ.  razão  |  completo    econ.  razão")
    print("-" * 68)
    for m in args.sizes:
        query = chimp[300:300 + m]
        (dist_a, *_), time_a, peak_a = measure(align_full, query, graph)
        (dist_b, *_), time_b, peak_b = measure(align_hirschberg, query, graph)
        if dist_a != dist_b:
            raise AssertionError(f"distâncias diferentes: {dist_a} e {dist_b}")
        print(f"{m:5d}  {dist_a:5d}  |  {time_a:8.3f} {time_b:6.2f} {time_b / time_a:5.1f}x  |"
              f"  {peak_a / 1024:8.0f} {peak_b / 1024:8.0f} {peak_b / peak_a:5.2f}x")


if __name__ == "__main__":
    main()
