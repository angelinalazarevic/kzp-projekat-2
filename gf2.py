"""Osnovne operacije nad GF(2).

Sve matrice i vektori su obicne Python liste koje sadrze samo 0 i 1.
Nisu potrebne spoljne biblioteke.
"""


def vector_from_int(value, length):
    """Pretvara ceo broj u binarni vektor zadate duzine."""
    return [(value >> (length - 1 - i)) & 1 for i in range(length)]


def hamming_weight(vector):
    """Vraca broj jedinica u binarnom vektoru."""
    return sum(vector)


def xor_vectors(a, b):
    """Sabiranje dva binarna vektora modulo 2."""
    return [x ^ y for x, y in zip(a, b)]


def syndrome(matrix_h, word):
    """Racuna s = H * word^T nad GF(2)."""
    result = []

    for row in matrix_h:
        value = 0
        for h_value, bit in zip(row, word):
            value ^= h_value & bit
        result.append(value)

    return result


def is_codeword(matrix_h, word):
    """Proverava da li rec pripada kodu."""
    return all(bit == 0 for bit in syndrome(matrix_h, word))


def rank_gf2(matrix):
    """Racuna rang binarne matrice Gaussovom eliminacijom nad GF(2)."""
    if not matrix:
        return 0

    a = [row[:] for row in matrix]
    rows = len(a)
    cols = len(a[0])

    rank = 0
    pivot_col = 0

    while rank < rows and pivot_col < cols:
        pivot_row = None

        for r in range(rank, rows):
            if a[r][pivot_col] == 1:
                pivot_row = r
                break

        if pivot_row is None:
            pivot_col += 1
            continue

        a[rank], a[pivot_row] = a[pivot_row], a[rank]

        for r in range(rows):
            if r != rank and a[r][pivot_col] == 1:
                a[r] = [x ^ y for x, y in zip(a[r], a[rank])]

        rank += 1
        pivot_col += 1

    return rank
