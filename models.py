"""
Contém a definição da estrutura de dados do vértice (Vertex) e as constantes globais do alfabeto, 
garantindo que todos os módulos usem o mesmo mapeamento de caracteres para inteiros NumPy.
"""

from dataclasses import dataclass, field
import numpy as np

# Mapeamentos Globais de Caractere <-> Inteiro
CHAR_TO_INT = {'-': 0, 'A': 1, 'C': 2, 'G': 3, 'T': 4, '\u03b4': 5}
INT_TO_CHAR = {v: k for k, v in CHAR_TO_INT.items()}
GAP_INT = 0
DUMMY_INT = 5

@dataclass
class Vertex:
    lb: int  # Rótulo mapeado como inteiro
    adj: np.ndarray = field(default_factory=lambda: np.array([], dtype=np.int32))