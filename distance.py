"""Odredjivanje minimalnog kodnog rastojanja."""

from gf2 import hamming_weight, is_codeword, vector_from_int


def find_minimum_distance(matrix_h):
    """Brute-force nalazi minimalnu tezinu nenulte kodne reci.

    Za linearni kod minimalno kodno rastojanje jednako je minimalnoj
    Hammingovoj tezini nenulte kodne reci.

    Za n = 15 postoji samo 2^15 = 32768 binarnih vektora, pa je ovaj
    pristup dovoljno mali i veoma jednostavan za proveru.
    """
    n = len(matrix_h[0])
    best_distance = None
    best_codeword = None

    for value in range(1, 2 ** n):
        word = vector_from_int(value, n)

        if is_codeword(matrix_h, word):
            weight = hamming_weight(word)

            if best_distance is None or weight < best_distance:
                best_distance = weight
                best_codeword = word

                if best_distance == 1:
                    break

    return best_distance, best_codeword


def explain_minimum_codeword(matrix_h, minimum_codeword):
    """Objasnjava zasto minimalna kodna rec ima bas tu tezinu.

    Minimalna kodna rec je nula-vektor kernela H, sto znaci da kolone H na
    pozicijama gde je rec 1 sabrane po modulu 2 daju nula-vektor. Za tezinu
    2 to je najjednostavnije: te dve kolone H su medjusobno identicne.
    """
    columns = [i for i, bit in enumerate(minimum_codeword) if bit == 1]

    if len(columns) == 2:
        i, j = columns
        col_i = [row[i] for row in matrix_h]
        col_j = [row[j] for row in matrix_h]
        assert col_i == col_j, "Kolone bi morale biti identicne za tezinu 2."
        return (
            f"Kolone H na pozicijama {i + 1} i {j + 1} (1-based) su "
            "identicne, pa je njihov XOR nula-vektor i formiraju kodnu "
            "rec tezine 2."
        )

    positions = ", ".join(str(c + 1) for c in columns)
    return (
        f"Kolone H na pozicijama {positions} (1-based) sabrane po "
        "modulu 2 daju nula-vektor, pa je odgovarajuca kodna rec "
        f"tezine {len(columns)} u kernelu H."
    )
