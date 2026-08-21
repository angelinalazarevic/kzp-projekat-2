"""Pretraga gresaka koje Gallager B ne uspeva da ispravi."""

from itertools import combinations
from math import comb

from gallager_b import gallager_b_decode


def make_error(n, positions):
    """Pravi n-torku greske sa jedinicama na zadatim pozicijama."""
    error = [0] * n

    for position in positions:
        error[position] = 1

    return error


def find_smallest_failing_error(
    matrix_h,
    th0=0.5,
    th1=0.5,
    max_iterations=100,
):
    """Nalazi najmanju tezinu za koju postoji neispravljena greska.

    Posmatra se slanje nulte kodne reci, pa je primljena rec jednaka
    vektoru greske e. Ovo je opravdano samo kada je th0 == th1: tada za
    proizvoljnu kodnu rec x i y = x XOR e, Gallager B na y racuna tacno
    x XOR (Gallager B na e), pa je "e ne uspeva" ekvivalentno "y ne uspeva"
    za bilo koje x, i dovoljno je proveriti slucaj x = 0.
    Tezine se obilaze redom 1, 2, ... tako da je prvi pronadjeni neuspeh
    zaista minimalne tezine (sve manje tezine su prethodno potvrdjene
    kao uspesno ispravljene, jer se svaki obrazac te tezine testira).
    """
    if th0 != th1:
        raise ValueError(
            "Pretraga preko nulte kodne reci vazi samo za th0 == th1."
        )

    n = len(matrix_h[0])
    zero_codeword = [0] * n
    checked_weights = []

    for weight in range(1, n + 1):
        total_patterns = comb(n, weight)
        tested_patterns = 0

        for positions in combinations(range(n), weight):
            tested_patterns += 1
            error = make_error(n, positions)

            decoded, iterations, history = gallager_b_decode(
                matrix_h,
                error,
                th0=th0,
                th1=th1,
                max_iterations=max_iterations,
            )

            if decoded != zero_codeword:
                checked_weights.append(
                    {
                        "weight": weight,
                        "tested": tested_patterns,
                        "total": total_patterns,
                        "all_corrected": False,
                    }
                )

                return {
                    "weight": weight,
                    "positions": positions,
                    "error": error,
                    "decoded": decoded,
                    "iterations": iterations,
                    "history": history,
                    "tested_at_this_weight": tested_patterns,
                    "total_at_this_weight": total_patterns,
                    "checked_weights": checked_weights,
                }

        checked_weights.append(
            {
                "weight": weight,
                "tested": tested_patterns,
                "total": total_patterns,
                "all_corrected": True,
            }
        )

    return None
