"""Glavni program za Projektni zadatak 2."""

from pathlib import Path

from config import (
    COL_WEIGHT,
    M,
    MAX_GALLAGER_ITERATIONS,
    N,
    ROW_WEIGHT,
    SEED,
    TH0,
    TH1,
)
from distance import explain_minimum_codeword, find_minimum_distance
from error_search import find_smallest_failing_error
from gf2 import rank_gf2
from matrix_generator import generate_h, matrix_is_regular
from report import build_report
from syndrome import build_syndrome_table


def main():
    matrix_h, permutations = generate_h(
        n=N,
        m=M,
        row_weight=ROW_WEIGHT,
        col_weight=COL_WEIGHT,
        seed=SEED,
    )

    if not matrix_is_regular(matrix_h, ROW_WEIGHT, COL_WEIGHT):
        raise RuntimeError("Generisana matrica H nije regularna.")

    rank = rank_gf2(matrix_h)
    syndrome_table = build_syndrome_table(matrix_h)
    d_min, minimum_codeword = find_minimum_distance(matrix_h)
    d_min_explanation = explain_minimum_codeword(matrix_h, minimum_codeword)

    failure = find_smallest_failing_error(
        matrix_h,
        th0=TH0,
        th1=TH1,
        max_iterations=MAX_GALLAGER_ITERATIONS,
    )

    text = build_report(
        matrix_h,
        permutations,
        rank,
        syndrome_table,
        d_min,
        minimum_codeword,
        d_min_explanation,
        failure,
    )

    print(text)

    report_path = Path("report.txt")
    report_path.write_text(text, encoding="utf-8")
    print(f"\nIzvestaj je sacuvan u: {report_path.resolve()}")


if __name__ == "__main__":
    main()
