"""Generisanje tabele sindroma i korektora."""

from itertools import combinations

from gf2 import rank_gf2, syndrome


def error_vector(n, positions):
    """Pravi vektor greske sa jedinicama na zadatim pozicijama."""
    vector = [0] * n

    for position in positions:
        vector[position] = 1

    return vector


def build_syndrome_table(matrix_h):
    """Pravi tabelu: sindrom -> korektor minimalne tezine.

    Obrasci greske se obilaze po rastucoj Hammingovoj tezini, pa prvi
    korektor koji dobijemo za sindrom ima minimalnu tezinu.
    """
    n = len(matrix_h[0])
    rank = rank_gf2(matrix_h)
    number_of_reachable_syndromes = 2 ** rank

    table = {}

    for weight in range(n + 1):
        for positions in combinations(range(n), weight):
            error = error_vector(n, positions)
            s = tuple(syndrome(matrix_h, error))

            if s not in table:
                table[s] = error

            if len(table) == number_of_reachable_syndromes:
                return table

    return table


def syndrome_to_text(s):
    return "".join(str(bit) for bit in s)


def vector_to_text(vector):
    return "".join(str(bit) for bit in vector)


def table_as_lines(table):
    """Pretvara tabelu sindroma u tekst pogodan za izvestaj."""
    items = sorted(table.items(), key=lambda item: item[0])
    lines = []

    for s, correction in items:
        lines.append(
            f"{syndrome_to_text(s)} -> {vector_to_text(correction)} "
            f"(tezina {sum(correction)})"
        )

    return lines
