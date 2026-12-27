"""Medição prática de tempo e de espaço."""

import gc
import time
import tracemalloc


def measure(function, *args):
    """
    Devolve (resultado, segundos, pico de memória em bytes).

    A função roda DUAS vezes: tracemalloc deixa o Python bem mais lento, então
    medir tempo e memória juntos distorceria o tempo. O pico conta só o que a
    função alocou, ou seja, não inclui o grafo e a sequência de entrada.
    """
    start = time.perf_counter()
    result = function(*args)
    seconds = time.perf_counter() - start

    del result  # só a segunda execução conta para o espaço
    gc.collect()
    tracemalloc.start()
    result = function(*args)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return result, seconds, peak
