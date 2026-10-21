"""
Orquestra a execução do programa, incluindo a definição de dados de entrada, 
construção dos grafos, execução do alinhamento e validação do resultado.
"""

import numpy as np
from models import Vertex, CHAR_TO_INT, INT_TO_CHAR, GAP_INT
from graph_builders import build_de_bruijn_graph, build_sequence_graph
from alignment import align_fast, align_hirschberg, align_naive, edit_distance_cost
from utils import validate_alignment, print_alignment_wrapped

def main():
    # 1. Definindo dados de entrada
    referencia = "ATATAT"
    k = 3
    query = "ACT"
    
    print("--- Configurações Iniciais ---")
    print(f"Sequência de Referência: {referencia}")
    print(f"Tamanho de K-mer (k): {k}")
    print(f"Sequência Query para Alinhamento: {query}\n")
    
    # 2. Construindo os Grafos
    print("Construindo grafo de de Bruijn...")
    db_graph = build_de_bruijn_graph(referencia, k)
    print(f"Grafo de de Bruijn: {db_graph}\n")
    
    print("Convertendo para Grafo de Sequências...")
    G = build_sequence_graph(db_graph)
    for i, v in enumerate(G):
        print(f"  Vértice v_{i}: Rótulo={v.lb}, Vizinhos={v.adj.tolist()}")
    print()
    
    # 3. Realizando o Alinhamento (Hirschberg adaptado)
    print("Executando o alinhamento com economia de espaço (Hirschberg adaptado)...")
    dist, alignment = align_hirschberg(query, G, edit_distance_cost, start_vertices="*", end_vertices="*")

    # 4. Realizando o Alinhamento com Dijkstra ingênuo (para validação)
    print("Executando o alinhamento com economia de espaço (Dijkstra ingênuo)...")
    dist_naive, alignment_naive = align_naive(query, G, edit_distance_cost, start_vertices="*", end_vertices="*")

    # 5. Realizando o Alinhamento com economia de espaço para validação
    print("Executando o alinhamento com economia de espaço (Dijkstra otimizado)...")
    dist_fast = align_fast(query, G, edit_distance_cost, start_vertices="*", end_vertices="*")
    
    print(f"\nDistância de Edição Ótima Calculada com Hirschberg adaptado: {dist}")
    print(f"Distância de Edição Ótima Calculada com Dijkstra ingênuo: {dist_naive}")
    print(f"Distância de Edição Ótima Calculada com Dijkstra otimizado: {dist_fast}\n")
    
    # 6. Validando o alinhamento obtido
    valido, msg = validate_alignment(query, G, alignment, edit_distance_cost, dist)
    print(f"O alinhamento é válido? {valido} ({msg})\n")
    
    # 7. Imprimindo o alinhamento formatado
    print("Alinhamento Final:")
    print_alignment_wrapped(alignment)

if __name__ == '__main__':
    main()