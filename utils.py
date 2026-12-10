import numpy as np

# Mapeamentos globais de caracteres e inteiros para o alfabeto DNA + Dummy
CHAR_TO_INT = {'-': 0, 'A': 1, 'C': 2, 'G': 3, 'T': 4, 'DUMMY': 5}
INT_TO_CHAR = {0: '-', 1: 'A', 2: 'C', 3: 'G', 4: 'T', 5: 'δ'}
GAP_INT = 0

def read_fasta(filepath: str) -> str:
    """
    Lê um arquivo FASTA de referência ou query e retorna a sequência completa concatenada.
    """
    sequence = []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('>'):
                continue
            sequence.append(line.upper())
    return "".join(sequence)

def parse_gfa_to_flat(filepath: str) -> np.ndarray:
    """
    Lê um arquivo GFA simplificado (contendo linhas S e L) e o converte
    diretamente em um vetor plano do NumPy estruturado de 5 posições por vértice.
    """
    vertices = {}  # {node_id: label_char}
    edges = []     # list of (u_id, v_id)

    with open(filepath, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if not parts:
                continue
            if parts[0] == 'S':
                node_id = int(parts[1])
                seq = parts[2].upper()
                # Se o segmento do GFA tiver mais de um caractere, desmembramos em nós simples
                vertices[node_id] = seq
            elif parts[0] == 'L':
                u = int(parts[1])
                v = int(parts[3])
                edges.append((u, v))

    # Como o GFA original pode conter nós com sequências de tamanho > 1,
    # fazemos a expansão topológica para garantir que cada vértice tenha exatamente 1 caractere.
    expanded_nodes = [] # Lista de (label_int, list_of_neighbors)
    # Mapeamento para rastrear ID original do GFA + offset para ID único do vetor plano
    gfa_to_flat_map = {} 
    current_flat_id = 0

    # 1. Aloca os IDs planos correspondentes a cada caractere dos nós do GFA
    for node_id, seq in sorted(vertices.items()):
        gfa_to_flat_map[node_id] = []
        for i, char in enumerate(seq):
            lbl_int = CHAR_TO_INT.get(char, 1)
            gfa_to_flat_map[node_id].append(current_flat_id)
            expanded_nodes.append([lbl_int, []])
            current_flat_id += 1

    # 2. Conecta internamente as cadeias criadas a partir de nós longos
    for node_id, seq in vertices.items():
        flat_ids = gfa_to_flat_map[node_id]
        for idx in range(len(flat_ids) - 1):
            u_flat = flat_ids[idx]
            v_flat = flat_ids[idx + 1]
            expanded_nodes[u_flat][1].append(v_flat)

    # 3. Conecta as arestas entre nós distintos vindos das linhas 'L' do GFA
    for u, v in edges:
        # O último caractere da cadeia de 'u' conecta ao primeiro caractere da cadeia de 'v'
        u_flat = gfa_to_flat_map[u][-1]
        v_flat = gfa_to_flat_map[v][0]
        if v_flat not in expanded_nodes[u_flat][1]:
            expanded_nodes[u_flat][1].append(v_flat)

    num_real_vertices = len(expanded_nodes)
    total_vertices = num_real_vertices + 1
    dummy_id = num_real_vertices

    # Constrói o array plano final de 5 posições por vértice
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

    # Configura o nó Dummy no final
    dummy_start = 5 * dummy_id
    flat_graph[dummy_start] = 5  # Rótulo do Dummy

    # Dummy aponta para todos os vértices reais de entrada (aqueles com in-degree 0 ou os primeiros de cada cadeia)
    in_degrees = np.zeros(num_real_vertices, dtype=np.int32)
    for u in range(num_real_vertices):
        for offset in [1, 2, 3, 4]:
            target = flat_graph[5 * u + offset]
            if target != -1:
                in_degrees[target] += 1

    for u in range(num_real_vertices):
        if in_degrees[u] == 0:
            lbl_u = expanded_nodes[u][0]
            if lbl_u in offset_map:
                offset = offset_map[lbl_u]
                if flat_graph[dummy_start + offset] == -1:
                    flat_graph[dummy_start + offset] = u

    return flat_graph