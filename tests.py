"""
Testes automáticos:  python3 -m unittest -v tests

Cada resultado é conferido de duas formas: a distância é comparada com uma força
bruta que não usa nada de alignment.py, e o alinhamento é validado coluna a coluna.
"""

import math
import os
import random
import tempfile
import unittest
from unittest import mock

import alignment
from alignment import DUMMY, GAP, align_full, align_hirschberg, get_walk
from file_io import read_fasta, read_gfa
from graph import SequenceGraph, build_de_bruijn_graph
from metrics import measure

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


# ------------------------------------------------------------- ferramentas

def make_graph(labels, edges):
    graph = SequenceGraph(labels)
    for u, v in edges:
        graph.add_edge(u, v)
    return graph


def random_graph(rng, alphabet="ACGT"):
    n = rng.randint(1, 6)
    edges = [(u, v) for u in range(n) for v in range(n) if rng.random() < 0.3]
    return make_graph([rng.choice(alphabet) for _ in range(n)], edges)


def random_text(rng, size, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(size))


def brute_force(s, graph, start=None, end=None):
    """
    Enumera os passeios e calcula a distância de edição clássica (Levenshtein)
    para cada um. Um passeio ótimo tem no máximo 2m + V vértices.
    """
    free_start = start in (None, DUMMY)
    # ficar só no dummy: remove s inteira
    best = len(s) if free_start and end in (None, DUMMY) else math.inf
    if end == DUMMY:
        return best
    limit = 2 * len(s) + len(graph)

    def extend(v, row, size):
        nonlocal best
        new = [row[0] + 1]
        for j, char in enumerate(s, 1):
            new.append(min(new[-1] + 1, row[j] + 1,
                           row[j - 1] + (char != graph.labels[v])))
        if end is None or v == end:
            best = min(best, new[-1])
        if size < limit and min(new) < best:  # poda: o custo nunca diminui
            for w in graph.succ[v]:
                extend(w, new, size + 1)

    for v in (range(len(graph)) if free_start else [start]):
        extend(v, list(range(len(s) + 1)), 1)
    return best


class AlignmentTestCase(unittest.TestCase):
    def check_alignment(self, s, graph, distance, columns, start=None, end=None):
        """O alinhamento soletra s, segue arcos do grafo e tem o custo informado."""
        self.assertEqual("".join(a for a, _, _ in columns if a != GAP), s)
        self.assertEqual(sum(a != b for a, b, _ in columns), distance)
        walk = [v for _, b, v in columns if b != GAP]
        position = DUMMY  # todo alinhamento parte do dummy
        for a, b, v in columns:
            self.assertFalse(a == GAP and b == GAP)
            if b == GAP:
                self.assertEqual(v, position)  # remoção: não sai do lugar
            else:
                self.assertEqual(b, graph.labels[v])
                position = v
        for u, v in zip(walk, walk[1:]):
            self.assertIn(v, graph.succ[u])
        if start not in (None, DUMMY):
            self.assertEqual(walk[0], start)
        if end is not None:
            self.assertEqual(position, end)

    def check(self, s, graph, expected, start=None, end=None):
        for algorithm in (align_hirschberg, align_full):
            with self.subTest(algorithm=algorithm.__name__, s=s, start=start, end=end):
                distance, columns, _ = algorithm(s, graph, start, end)
                self.assertEqual(distance, expected)
                if distance < math.inf:
                    self.check_alignment(s, graph, distance, columns, start, end)


# ------------------------------------------------------------ casos à mão

class HandMadeCases(AlignmentTestCase):
    # Grafo da Figura 1 do artigo: v1..v4 = A C G T
    figure = make_graph("ACGT", [(0, 1), (0, 2), (1, 2), (2, 3), (3, 2)])

    def test_paper_figure(self):
        self.check("ACT", self.figure, 1, start=0, end=3)

    def test_match_using_cycle(self):
        self.check("ACGTGTGT", self.figure, 0)

    def test_each_operation(self):
        path = make_graph("ACGT", [(0, 1), (1, 2), (2, 3)])
        self.check("ACGT", path, 0)
        self.check("AGGT", path, 1)   # substituição
        self.check("AGT", path, 1)    # inserção
        self.check("ACCGT", path, 1)  # remoção
        self.check("TTACGT", path, 2)  # remoção de prefixo
        self.check("ACGTAA", path, 2)  # remoção de sufixo

    def test_alignment_as_string(self):
        path = make_graph("ACGT", [(0, 1), (1, 2), (2, 3)])
        for s, expected in [("ACGT", "ACGT\n||||\nACGT"),
                            ("AGGT", "AGGT\n|*||\nACGT"),
                            ("AGT", "A-GT\n|+||\nACGT"),
                            ("TTACGT", "TTACGT\nxx||||\n--ACGT"),
                            ("", "\n\n")]:
            for algorithm in (align_hirschberg, align_full):
                # source=0 desempata "AGT": sem ele, alinhar com CGT também custa 1
                source = 0 if s == "AGT" else None
                self.assertEqual(algorithm(s, path, source)[2], expected)

    def test_only_the_sequence_is_edited(self):
        """O grafo não muda, e aplicar as edições em s soletra o passeio."""
        rng = random.Random(6)
        for _ in range(300):
            graph = random_graph(rng)
            before = repr((graph.labels, graph.succ, graph.pred))
            s = random_text(rng, rng.randint(1, 8))
            _, columns, text = align_hirschberg(s, graph)
            self.assertEqual(repr((graph.labels, graph.succ, graph.pred)), before)
            top, operations, bottom = text.split("\n")
            self.assertEqual(top.replace(GAP, ""), s)
            edited = "".join({"|": a, "*": b, "+": b, "x": ""}[op]
                             for a, op, b in zip(top, operations, bottom))
            walk = [v for v in get_walk(columns) if v != DUMMY]
            self.assertEqual(edited, "".join(graph.labels[v] for v in walk))

    def test_empty_sequence(self):
        self.check("", self.figure, 0)
        self.check("", self.figure, 3, start=0, end=3)  # insere A, G, T

    def test_source_and_target_change_the_result(self):
        self.check("CGT", self.figure, 0)
        self.check("CGT", self.figure, 0, start=1, end=3)
        self.check("CGT", self.figure, 1, start=0)         # precisa passar por A
        self.check("CGT", self.figure, 1, end=2)           # precisa terminar em G
        self.check("CGT", self.figure, 2, start=1, end=1)  # só o vértice C

    def test_walk_may_repeat_vertices(self):
        _, columns, _ = align_hirschberg("GTGTGT", self.figure, 2, 3)
        self.assertEqual([v for _, _, v in columns], [2, 3, 2, 3, 2, 3])

    def test_dummy_in_the_walk(self):
        path = make_graph("ACG", [(0, 1), (1, 2)])
        for algorithm in (align_hirschberg, align_full):
            _, columns, _ = algorithm("TTACG", path)  # prefixo removido no dummy
            self.assertEqual([v for _, _, v in columns], [DUMMY, DUMMY, 0, 1, 2])
            self.assertEqual(get_walk(columns), [DUMMY, 0, 1, 2])
            _, columns, _ = algorithm("ACGTT", path)  # sufixo removido no vértice 2
            self.assertEqual([v for _, _, v in columns], [0, 1, 2, 2, 2])
            self.assertEqual(get_walk(columns), [0, 1, 2])
            self.assertEqual(get_walk(columns, DUMMY), [DUMMY, 0, 1, 2])

    def test_dummy_as_source_and_target(self):
        self.check("ACT", self.figure, 1, start=DUMMY, end=3)
        self.check("ACT", self.figure, 3, start=DUMMY, end=DUMMY)
        self.check("ACT", self.figure, 3, end=DUMMY)
        self.check("ACT", self.figure, math.inf, start=0, end=DUMMY)

    def test_invalid_vertex(self):
        for vertex in (-2, 4):
            with self.assertRaises(ValueError):
                align_hirschberg("A", self.figure, vertex)

    def test_unreachable_end(self):
        self.check("ACGT", make_graph("AC", [(0, 1)]), math.inf, start=1, end=0)


# --------------------------------- um teste para cada erro do código original

class Regressions(AlignmentTestCase):
    def test_predecessors_with_same_label(self):
        """reverse_graph guardava só um predecessor por rótulo (dava 2)."""
        self.check("CAC", build_de_bruijn_graph(["TCTCGTC"], 2), 1)

    def test_successors_with_same_label(self):
        """O vetor plano guardava só um sucessor por rótulo."""
        graph = make_graph("ACACG", [(0, 1), (1, 2), (0, 3), (3, 4)])
        self.check("ACA", graph, 0)
        self.check("ACG", graph, 0)

    def test_de_bruijn_keeps_first_kmer(self):
        """O primeiro k-mer perdia os k-1 caracteres iniciais."""
        graph = build_de_bruijn_graph(["ACGT"], 3)
        self.assertEqual(graph.labels, list("ACGT"))
        self.check("ACGT", graph, 0)

    def test_insertion_before_first_match(self):
        """Com início fixo, inserir o vértice inicial não era permitido (dava 2)."""
        self.check("C", make_graph("AC", [(0, 1)]), 1, start=0, end=1)

    def test_unknown_character_is_not_A(self):
        """'N' era trocado silenciosamente por 'A'."""
        self.check("N", make_graph("A", []), 1)

    def read_gfa_text(self, text):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "g.gfa")
            with open(path, "w") as file:
                file.write(text)
            return read_gfa(path)

    def test_gfa_names_and_orientation(self):
        """Nomes não numéricos falhavam e a orientação '-' era ignorada."""
        graph = self.read_gfa_text("S\ts1\tAA\nS\ts2\tCC\nL\ts1\t+\ts2\t-\t0M\n")
        self.check("AAGG", graph, 0)

    def test_gfa_overlap_is_rejected(self):
        with self.assertRaises(ValueError):
            self.read_gfa_text("S\t1\tAC\nS\t2\tCG\nL\t1\t+\t2\t+\t1M\n")

    def test_fasta_records_are_not_joined(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "q.fa")
            with open(path, "w") as file:
                file.write(">a\nAC\ngt\n>b\nTT\n")
            self.assertEqual(read_fasta(path), [("a", "ACGT"), ("b", "TT")])


# ------------------------------------------------ comparação com força bruta

class AgainstBruteForce(AlignmentTestCase):
    def test_random_graphs(self):
        rng = random.Random(1)
        for _ in range(1500):
            alphabet = rng.choice(["AC", "ACGT"])
            graph = random_graph(rng, alphabet)
            s = random_text(rng, rng.randint(0, 5), alphabet)
            self.check(s, graph, brute_force(s, graph))

    def test_random_graphs_with_fixed_ends(self):
        rng = random.Random(2)
        for _ in range(1500):
            graph = random_graph(rng, "AC")
            s = random_text(rng, rng.randint(0, 4), "AC")
            start = rng.choice([None, DUMMY, rng.randrange(len(graph))])
            end = rng.choice([None, DUMMY, rng.randrange(len(graph))])
            self.check(s, graph, brute_force(s, graph, start, end), start, end)

    def test_random_de_bruijn_graphs(self):
        rng = random.Random(3)
        for _ in range(500):
            reference = random_text(rng, rng.randint(5, 25))
            graph = build_de_bruijn_graph([reference], rng.randint(2, 4))
            s = random_text(rng, rng.randint(1, 7))
            self.check(s, graph, brute_force(s, graph))
            self.check(reference, graph, 0)  # a referência sempre está no grafo


# ----------------------------------------------- DNA mitocondrial verdadeiro

class RealData(AlignmentTestCase):
    @classmethod
    def setUpClass(cls):
        cls.human = read_fasta(os.path.join(DATA, "MT-human.fa"))[0][1]
        cls.chimp = read_fasta(os.path.join(DATA, "MT-chimp.fa"))[0][1]

    def test_human_fragment_has_distance_zero(self):
        graph = build_de_bruijn_graph([self.human[:1000]], 11)
        self.check(self.human[300:500], graph, 0)

    def test_chimp_fragment_against_human_graph(self):
        graph = build_de_bruijn_graph([self.human[:1000]], 11)
        s = self.chimp[300:500]
        distance, columns, _ = align_full(s, graph)
        self.assertGreater(distance, 0)
        self.check(s, graph, distance)

    def test_pangenome_gfa(self):
        """Fragmento que atravessa a junção entre dois segmentos do GFA."""
        graph = read_gfa(os.path.join(DATA, "MT.gfa"))
        s = self.human[3990:4020]  # MTh0 termina na posição 4001
        distance, columns, _ = align_hirschberg(s, graph)
        self.assertEqual(distance, 0)
        self.check_alignment(s, graph, distance, columns)


# --------------------------------------------------------- tempo e espaço

class Complexity(unittest.TestCase):
    def setUp(self):
        self.reference = random_text(random.Random(4), 300)
        self.graph = build_de_bruijn_graph([self.reference], 9)

    def test_number_of_layers_is_m_log_m(self):
        for m in (16, 64, 256):
            with mock.patch.object(alignment, "_next_layer",
                                   wraps=alignment._next_layer) as counter:
                align_hirschberg(self.reference[:m], self.graph)
            self.assertEqual(counter.call_count, m * (math.log2(m) + 1))

    def test_memory_does_not_grow_with_the_layers(self):
        def growth(algorithm):
            peaks = [measure(algorithm, self.reference[:m], self.graph)[2]
                     for m in (32, 256)]
            return peaks[1] - peaks[0]
        extra_layers = 4 * len(self.graph) * (256 - 32)  # 4 bytes por vértice
        self.assertGreaterEqual(growth(align_full), extra_layers)
        self.assertLess(growth(align_hirschberg), extra_layers / 4)


if __name__ == "__main__":
    unittest.main()
