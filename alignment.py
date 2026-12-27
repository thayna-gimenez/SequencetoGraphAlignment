"""
Alinhamento ótimo de uma sequência s (tamanho m) em um grafo de sequências,
com distância de edição e edições apenas na sequência.

  align_full       : guarda todas as camadas.  Tempo O(m(V+E)),       espaço O(mV)
  align_hirschberg : divisão e conquista.      Tempo O(m(V+E) log m), espaço O(V+E+m)

As duas devolvem (distância, colunas, texto).

`texto` é o alinhamento em uma string de três linhas (ver format_alignment).
`colunas` traz também os vértices: (char de s, char do grafo, vértice).
  ('A', 'A', v) casamento      ('A', 'C', v) substituição
  ('-', 'C', v) inserção       ('A', '-', v) remoção, parado em v
Só s é editada: '-' na parte do grafo indica que um caractere de s foi removido.
Se v == DUMMY, a remoção ocorreu no vértice dummy, antes de entrar no grafo.

Uma "camada" i é um vetor D em que D[v] é o menor custo de alinhar i caracteres
de s com um passeio que termina em v (algoritmo de Jain et al., 2020).
"""

from array import array
from collections import deque
from heapq import merge

from graph import SequenceGraph

GAP = "-"
DUMMY = -1  # número do vértice dummy (delta) para quem usa o módulo
UNREACHABLE = 1 << 30  # "infinito" que cabe em um inteiro de 32 bits


# ---------------------------------------------------------------- interface

def align_hirschberg(s, graph, source=None, target=None):
    """Alinhamento ótimo com economia de espaço (GSMPst do artigo)."""
    return _run(_solve, s, graph, source, target)


def align_full(s, graph, source=None, target=None):
    """Alinhamento ótimo guardando todas as camadas (usado como referência)."""
    return _run(_solve_full, s, graph, source, target)


def _run(solver, s, graph, source, target):
    """
    Prepara os extremos e chama o algoritmo.
    source/target fixam o primeiro/último vértice do passeio; None significa
    "qualquer". O passeio pode repetir vértices e arcos (não é um caminho simples).

    Os dois também podem ser DUMMY. O dummy tem arcos para todos os vértices e não
    recebe nenhum. Por isso, começar nele equivale a ter o início livre, e terminar
    nele significa nunca entrar no grafo, removendo s inteira.
    """
    for v in (source, target):
        if v not in (None, DUMMY) and not 0 <= v < len(graph):
            raise ValueError(f"vértice {v} não existe (use de 0 a {len(graph) - 1})")
    free_start = source in (None, DUMMY)
    if target == DUMMY and not free_start:
        return float("inf"), [], ""  # nenhum arco volta para o dummy

    graph, delta = _add_delta(graph, None if free_start else source)
    if target == DUMMY:
        ends = [delta]
    elif target is not None:
        ends = [target]
    elif free_start:
        ends = range(delta + 1)  # o passeio pode ficar só no dummy
    else:
        ends = range(delta)
    distance, columns = solver(graph, s, delta, ends)
    if distance >= UNREACHABLE:
        return float("inf"), [], ""
    return distance, columns, format_alignment(columns)


def get_walk(columns, source=None):
    """
    Vértices do passeio, em ordem. DUMMY aparece no início se algum caractere foi
    removido nele, ou se ele foi pedido como `source`.
    """
    walk = [v for _, b, v in columns if b != GAP]
    starts_in_dummy = source == DUMMY or (columns and columns[0][2] == DUMMY)
    return [DUMMY] + walk if starts_in_dummy else walk


def format_alignment(columns):
    """
    Alinhamento como string de três linhas: s, operações e passeio no grafo.
    Operações: '|' casamento, '*' substituição, '+' inserção em s, 'x' remoção de s.
    """
    def symbol(a, b):
        if a == b:
            return "|"
        if a == GAP:
            return "+"
        return "x" if b == GAP else "*"

    return "\n".join(("".join(a for a, _, _ in columns),
                      "".join(symbol(a, b) for a, b, _ in columns),
                      "".join(b for _, b, _ in columns)))


def _add_delta(graph, start):
    """
    Copia o grafo e acrescenta o vértice fictício delta, com arcos para os
    possíveis inícios. Todo passeio passa a começar em delta, e remover um
    prefixo de s é simplesmente continuar parado em delta.
    """
    delta = len(graph)
    starts = list(range(delta)) if start is None else [start]
    extended = SequenceGraph()
    extended.labels = graph.labels + [None]
    extended.succ = graph.succ + [starts]
    extended.pred = graph.pred + [[]]
    for v in starts:
        extended.pred[v] = graph.pred[v] + [delta]  # lista nova: não altera o original
    return extended, delta


# ------------------------------------------------------ cálculo das camadas

def _propagate_insertions(neighbors, dist, queue):
    """
    Estágio PropagateInsertion (Algoritmo 3 de Jain et al.).
    `queue` tem pares (distância, vértice) em ordem não decrescente. Como toda
    inserção custa 1, os pares novos também surgem em ordem, e duas filas comuns
    substituem o heap. Atualiza `dist` e devolve os vértices ordenados por distância.
    """
    new = deque()
    done = bytearray(len(dist))
    order = []
    while queue or new:
        use_queue = not new or (queue and queue[0][0] <= new[0][0])
        d, u = queue.popleft() if use_queue else new.popleft()
        if done[u]:
            continue
        done[u] = 1
        order.append(u)
        for v in neighbors[u]:
            if d + 1 < dist[v]:
                dist[v] = d + 1
                new.append((d + 1, v))
    return order


def _first_layer(graph, sources, reverse):
    """Camada 0: nenhum caractere de s foi usado, só há inserções."""
    neighbors = graph.pred if reverse else graph.succ
    dist = array("i", [UNREACHABLE]) * len(graph)
    for v in sources:
        dist[v] = 0
    order = _propagate_insertions(neighbors, dist, deque((0, v) for v in sources))
    return dist, order


def _next_layer(graph, dist, order, char, reverse):
    """
    Consome `char` e calcula a próxima camada em O(V+E).
    Estágio InitializeDistance: percorrendo os vértices em ordem de distância,
    os candidatos de custo d e os de custo d+1 já saem em duas listas ordenadas.
    """
    labels = graph.labels
    neighbors = graph.pred if reverse else graph.succ
    new = array("i", [UNREACHABLE]) * len(graph)
    same, plus_one = [], []

    for u in order:
        d = dist[u]
        if d + 1 < new[u]:  # remoção de char: continua em u
            new[u] = d + 1
            plus_one.append((d + 1, u))
        for v in neighbors[u]:  # casamento ou substituição
            # o arco original é u->v, ou v->u no sentido reverso; o caractere
            # consumido é sempre o do vértice de chegada do arco ORIGINAL
            label = labels[u] if reverse else labels[v]
            if label == char:
                if d < new[v]:
                    new[v] = d
                    same.append((d, v))
            elif d + 1 < new[v]:
                new[v] = d + 1
                plus_one.append((d + 1, v))

    queue = deque(merge(same, plus_one, key=lambda pair: pair[0]))
    return new, _propagate_insertions(neighbors, new, queue)


def _last_layer(graph, text, sources, reverse=False):
    """Consome `text` inteiro mantendo só duas camadas na memória."""
    dist, order = _first_layer(graph, sources, reverse)
    for char in (reversed(text) if reverse else text):
        dist, order = _next_layer(graph, dist, order, char, reverse)
    return dist


# ----------------------------------------------------- divisão e conquista

def _find_cut(graph, left, right, source, ends):
    """
    Vértice por onde passa um alinhamento ótimo entre `left` e `right`.
      forward[v]  = custo de alinhar left  saindo de source e parando em v
      backward[v] = custo de alinhar right saindo de v e parando em ends
    Os vetores são liberados no retorno, ANTES da recursão. É isso que mantém
    o espaço em O(V+E+m), e não O((V+E) log m).
    """
    forward = _last_layer(graph, left, [source])
    backward = _last_layer(graph, right, ends, reverse=True)
    return min(range(len(graph)), key=lambda v: forward[v] + backward[v])


def _solve(graph, s, source, ends):
    """Alinha s com um passeio que sai de `source` (já consumido) e para em `ends`."""
    if len(s) <= 1:
        return _solve_full(graph, s, source, ends)
    middle = len(s) // 2
    left, right = s[:middle], s[middle:]
    cut = _find_cut(graph, left, right, source, ends)
    left_distance, left_columns = _solve(graph, left, source, [cut])
    if left_distance >= UNREACHABLE:
        return UNREACHABLE, []
    right_distance, right_columns = _solve(graph, right, cut, ends)
    return left_distance + right_distance, left_columns + right_columns


# ------------------------------------------- versão com todas as camadas

def _solve_full(graph, s, source, ends):
    """Mesmo problema de _solve, com todas as camadas. É também o caso base."""
    dist, order = _first_layer(graph, [source], reverse=False)
    layers = [dist]
    for char in s:
        dist, order = _next_layer(graph, dist, order, char, reverse=False)
        layers.append(dist)
    end = min(ends, key=lambda v: dist[v])
    if dist[end] >= UNREACHABLE:
        return UNREACHABLE, []
    return dist[end], _traceback(graph, s, layers, source, end)


def _traceback(graph, s, layers, source, v):
    """Refaz o caminho de trás para frente, vendo qual operação explica cada custo."""
    columns = []
    i = len(s)
    while i > 0 or v != source:
        cost, label = layers[i][v], graph.labels[v]
        if i > 0:
            mismatch = int(s[i - 1] != label)
            u = _find(graph.pred[v], layers[i - 1], cost - mismatch)
            if u is not None:  # casamento ou substituição
                columns.append((s[i - 1], label, v))
                i, v = i - 1, u
                continue
            if layers[i - 1][v] + 1 == cost:  # remoção
                columns.append((s[i - 1], GAP, DUMMY if label is None else v))
                i -= 1
                continue
        u = _find(graph.pred[v], layers[i], cost - 1)  # inserção
        columns.append((GAP, label, v))
        v = u
    columns.reverse()
    return columns


def _find(vertices, dist, value):
    """Primeiro vértice u da lista com dist[u] == value (ou None)."""
    return next((u for u in vertices if dist[u] == value), None)
