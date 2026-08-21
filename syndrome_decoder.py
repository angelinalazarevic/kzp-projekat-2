"""Dekodiranje pomocu sindroma."""

from gf2 import syndrome, xor_vectors


def decode_with_syndrome(matrix_h, received, syndrome_table):
    """Ispravlja primljenu rec pomocu unapred generisane tabele."""
    s = tuple(syndrome(matrix_h, received))

    if s not in syndrome_table:
        raise ValueError("Za dobijeni sindrom ne postoji korektor u tabeli.")

    correction = syndrome_table[s]
    decoded = xor_vectors(received, correction)

    return decoded, correction, list(s)
