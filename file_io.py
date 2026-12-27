"""Leitura de arquivos FASTA e GFA."""

from graph import SequenceGraph

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_fasta(path):
    """Devolve uma lista de pares (nome, sequência), um para cada registro."""
    records = []
    with open(path) as file:
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                records.append((line[1:].strip(), []))
            elif line:
                if not records:
                    raise ValueError(f"{path}: falta o cabeçalho '>' do FASTA")
                records[-1][1].append(line.upper())
    if not records:
        raise ValueError(f"{path}: nenhuma sequência encontrada")
    return [(name, "".join(parts)) for name, parts in records]


def read_gfa(path):
    """
    Lê as linhas S (segmentos) e L (ligações) de um GFA 1.
    Cada segmento vira uma cadeia de vértices de um caractere. Se alguma ligação
    usa a orientação '-', o complemento reverso de todos os segmentos também é
    criado (Jain et al., Seção 4.5.5). Só aceita ligações sem sobreposição.
    """
    segments, links = {}, []
    with open(path) as file:
        for line in file:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S":
                if fields[2] in ("", "*"):
                    raise ValueError(f"{path}: segmento {fields[1]} sem sequência")
                segments[fields[1]] = fields[2].upper()
            elif fields[0] == "L":
                overlap = fields[5] if len(fields) > 5 else "*"
                if overlap not in ("*", "0M"):
                    raise ValueError(f"{path}: sobreposição {overlap} não suportada")
                links.append(tuple(fields[1:5]))

    both_strands = any("-" in (sign_u, sign_v) for _, sign_u, _, sign_v in links)
    graph = SequenceGraph()
    chains = {}
    for name, text in segments.items():
        chains[name, "+"] = graph.add_chain(text)
        if both_strands:
            chains[name, "-"] = graph.add_chain(text.translate(COMPLEMENT)[::-1])

    flip = {"+": "-", "-": "+"}
    for u, sign_u, v, sign_v in links:
        if u not in segments or v not in segments:
            raise ValueError(f"{path}: ligação {u} -> {v} usa segmento inexistente")
        graph.add_edge(chains[u, sign_u][-1], chains[v, sign_v][0])
        if both_strands:  # a mesma ligação, lida na outra fita
            graph.add_edge(chains[v, flip[sign_v]][-1], chains[u, flip[sign_u]][0])
    return graph
