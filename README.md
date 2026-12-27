<<<<<<< HEAD
# Alinhamento de sequências em grafos com economia de espaço

Dada uma sequência `s` (tamanho m) e um grafo de sequências G = (V, E), calcula a
distância de edição e um alinhamento ótimo, com edições apenas em `s`.

| Função             | Tempo             | Espaço       |
|--------------------|-------------------|--------------|
| `align_hirschberg` | O(m(V+E) log m)   | O(V + E + m) |
| `align_full`       | O(m(V+E))         | O(mV)        |

## Arquivos

| Arquivo         | Conteúdo                                                 |
|-----------------|----------------------------------------------------------|
| `alignment.py`  | os dois algoritmos                                       |
| `graph.py`      | grafo de sequências e conversão do grafo de De Bruijn    |
| `file_io.py`    | leitura de FASTA e GFA                                   |
| `metrics.py`    | medição de tempo e de pico de memória                    |
| `main.py`       | linha de comando                                         |
| `tests.py`      | testes automáticos                                       |
| `benchmark.py`  | tabela de tempo e espaço para vários valores de m        |
| `visualizer.py` | desenho do grafo (opcional: networkx e matplotlib)       |

Requer apenas Python 3.10 ou mais novo; só o desenho usa bibliotecas externas.

## Uso
    python main.py graph_file query_file

    python main.py data/sample_ref.fasta data/sample_query.fasta -k 3
    python main.py data/human_reference.fasta data/chimp_fragment.fasta -k 11 --compare
    python -m unittest -v tests
    python benchmark.py

Para escolher o início e o fim do passeio, liste os vértices e use os números deles
(cada opção pode ser usada sozinha):

    python3 main.py data/figure.gfa data/sample_query.fasta --vertices
    python3 main.py data/figure.gfa data/sample_query.fasta --source 0 --target 3

Em Python: `align_hirschberg(s, graph, source=0, target=3)`.

As duas opções também aceitam o vértice dummy (`--source dummy`, ou `DUMMY` em Python).
Ele tem arcos para todos os vértices e não recebe nenhum: começar nele equivale ao
início livre, e terminar nele significa remover a sequência inteira. `get_walk(columns)`
devolve o passeio, com `DUMMY` no início quando algum caractere foi removido nele.

O resultado é um
passeio: vértices e arcos podem se repetir. Se não houver passeio entre os dois
vértices, a distância é infinita.

Tempo e pico de memória aparecem com `--compare`, que roda as duas versões.
O comando com `data/human_reference.fasta` deve dar distância 14 nas duas versões.

Em Python, as funções devolvem a distância, as colunas (com os vértices) e o
alinhamento como string de três linhas:

    distance, columns, text = align_hirschberg(s, graph)

Na linha do meio: `|` casamento, `*` substituição, `+` inserção em s, `x` remoção de s.
Só a sequência é editada: `-` na linha do grafo indica um caractere removido de s.

## Limitações

- Custo unitário para inserção, remoção e substituição. As filas simples de
  `_propagate_insertions` dependem de toda inserção ter o mesmo custo.
- GFA apenas com ligações sem sobreposição (`0M` ou `*`).
- Caracteres são comparados literalmente: `N` só casa com `N`.
- O pico de memória não inclui o grafo e a sequência de entrada.

## Dados

`MT-human.fa`, `MT-chimp.fa`, `MT-orangA.fa` e `MT.gfa` são genomas mitocondriais
distribuídos com o minigraph (https://github.com/lh3/minigraph, licença MIT em
`data/LICENSE-minigraph.txt`). `human_reference.fasta` (bases 1 a 1000) e
`chimp_fragment.fasta` (bases 301 a 420) são recortes deles.
=======

>>>>>>> f0e0d0016757b17a60cc9c0506d881e8387681a9
