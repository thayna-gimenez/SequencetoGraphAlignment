import os
import numpy as np

# Importações modulares locais
from utils import read_fasta, parse_gfa_to_flat, INT_TO_CHAR
from graph_builder import build_de_bruijn_graph, build_flat_sequence_graph
from alignment import align_hirschberg, edit_distance_cost
from visualizer import draw_flat_sequence_graph

def run_pipeline(ref_path: str, query_path: str, is_gfa: bool = False, k: int = 3):
    """
    Executa o pipeline completo de forma automatizada recebendo caminhos de arquivos de referência e query.
    """
    print("=== Iniciando Pipeline de Alinhamento Sequência-Grafo ===")
    
    # 1. Carrega ou Constrói o Grafo de Sequências
    if is_gfa:
        print(f"Carregando Grafo de Sequências direto do arquivo GFA: '{ref_path}'")
        g_flat = parse_gfa_to_flat(ref_path)
    else:
        print(f"Lendo referência FASTA: '{ref_path}'")
        ref_seq = read_fasta(ref_path)
        print(f"Construindo Grafo de de Bruijn com k={k}...")
        db = build_de_bruijn_graph(ref_seq, k)
        print("Convertendo para Grafo de Sequências Plano...")
        g_flat = build_flat_sequence_graph(db)

    # 2. Carrega a query a partir do arquivo FASTA
    print(f"Lendo arquivo de Query FASTA: '{query_path}'")
    query = read_fasta(query_path)

    print(f"Estrutura Plana do Grafo gerada com {len(g_flat)//5} vértices.")
    print(f"Tamanho da Query a ser alinhada: {len(query)} bases.")

    # 3. Executa o Alinhamento Otimizado Hirschberg de Espaço Linear
    print("Alinhando via Hirschberg Adaptado (Espaço O(|V|))...")
    dist, alignment = align_hirschberg(query, g_flat, edit_distance_cost, base_case_len=1)

    print(f"\nDistância de edição ótima encontrada: {dist}\n")
    
    # Exibe a representação visual amigável do alinhamento ótimo
    q_aligned = ""
    path_aligned = ""
    match_bar = ""
    
    for q_int, g_int, node_id in alignment:
        q_char = INT_TO_CHAR[q_int]
        g_char = INT_TO_CHAR[g_int]
        
        q_aligned += q_char
        path_aligned += g_char
        match_bar += "|" if q_char == g_char else " "

    print("Alinhamento ótimo resultante:")
    print(f"Query: {q_aligned}")
    print(f"       {match_bar}")
    print(f"Grafo: {path_aligned}")

    # 4. Desenha a topologia plano do Grafo
    draw_flat_sequence_graph(g_flat, title="Estrutura do Grafo de Sequências Utilizado", layout="spring")

if __name__ == '__main__':
    # Arquivos de exemplo criados localmente apenas para teste rápido
    with open("sample_ref.fasta", "w") as f:
        f.write(">ref\nATATAT\n")
    with open("sample_query.fasta", "w") as f:
        f.write(">query\nACT\n")

    run_pipeline("sample_ref.fasta", "sample_query.fasta", is_gfa=False, k=3)