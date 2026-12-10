sequence-to-graph/
│
├── README.md               # Explicação do projeto, instalação e como rodar
├── requirements.txt        # Dependências do projeto (numpy, networkx, matplotlib)
│
└── seq2graph/              # Pacote principal
    ├── __init__.py
    ├── models.py           # Definição do Vertex e constantes globais (CHAR_TO_INT, etc.)
    ├── graph_builders.py   # Construção do de Bruijn e conversão para Grafo de Sequências
    ├── alignment.py        # Implementações: align_naive, align_fast, align_hirschberg
    ├── utils.py            # Validação de alinhamento, desenho do grafo (NetworkX) e parser de GFA
    └── main.py             # Script de execução principal CLI para o usuário rodar localmente