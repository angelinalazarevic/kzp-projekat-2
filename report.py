"""Pravljenje tekstualnog izvestaja projekta."""

from config import (
    COL_WEIGHT,
    INDEX,
    M,
    N,
    ROW_WEIGHT,
    SEED,
    TH0,
    TH1,
)
from matrix_generator import (
    column_weights,
    format_matrix,
    format_permutation,
    row_weights,
)
from syndrome import table_as_lines


def vector_text(vector):
    return "".join(str(bit) for bit in vector)


def build_report(
    matrix_h,
    permutations,
    rank,
    syndrome_table,
    d_min,
    minimum_codeword,
    d_min_explanation,
    failure,
):
    """Sastavlja sve rezultate u jedan txt tekst."""
    lines = []

    lines.append("KOMPRESIJA I ZASTITA PODATAKA - PROJEKTNI ZADATAK 2")
    lines.append("=" * 68)
    lines.append(f"Broj indeksa: {INDEX}")
    lines.append("")

    lines.append("PARAMETRI")
    lines.append("-" * 68)
    lines.append(f"n = {N}")
    lines.append(f"n-k = {M}")
    lines.append(f"wr = {ROW_WEIGHT}")
    lines.append(f"wc = {COL_WEIGHT}")
    lines.append(f"seed = {SEED}")
    lines.append(f"th0 = {TH0}")
    lines.append(f"th1 = {TH1}")
    lines.append("")

    lines.append("1. KONSTRUKCIJA MATRICE H")
    lines.append("-" * 68)

    for number, permutation in enumerate(permutations, start=2):
        lines.append(
            f"p{number} = {format_permutation(permutation)}"
        )

    lines.append("")
    lines.append("H =")
    lines.append(format_matrix(matrix_h))
    lines.append("")
    lines.append(f"Tezine redova: {row_weights(matrix_h)}")
    lines.append(f"Tezine kolona: {column_weights(matrix_h)}")
    lines.append(f"rang(H) nad GF(2) = {rank}")
    lines.append(
        "Napomena: H ima n-k = 9 redova iz zadatka, ali su neki od njih "
        f"linearno zavisni nad GF(2), pa je rang(H) = {rank} < 9. Stvarna "
        f"dimenzija kernela H (broj informacionih bita) je zato n - rang(H) "
        f"= {N - rank}, a ne n - (n-k); to ne narusava konstrukciju H iz "
        "zadatka, samo znaci da odabrane kontrolne jednacine nisu sve "
        "medjusobno nezavisne."
    )
    lines.append("")

    lines.append("2. TABELA SINDROMA I KOREKTORA")
    lines.append("-" * 68)
    lines.append(
        f"Broj razlicitih dostiznih sindroma = {len(syndrome_table)}"
    )
    lines.append(
        "Za svaki sindrom izabran je korektor najmanje Hammingove tezine."
    )
    lines.append("")
    lines.extend(table_as_lines(syndrome_table))
    lines.append("")

    lines.append("KODNO RASTOJANJE")
    lines.append("-" * 68)
    lines.append(f"d_min = {d_min}")
    lines.append(
        "Primer nenulte kodne reci tezine d_min: "
        + vector_text(minimum_codeword)
    )
    lines.append(d_min_explanation)
    lines.append("")

    lines.append("3. GALLAGER B")
    lines.append("-" * 68)
    lines.append(
        "Implementiran je iterativni hard-decision postupak razmene "
        "binarnih poruka iz literature."
    )
    lines.append(
        "Check cvor salje XOR svih ostalih susednih bitova, a variable "
        "cvor novu vrednost bira prema broju pristiglih 0 i 1."
    )
    lines.append(
        f"Korisceni pragovi su th0 = {TH0} i th1 = {TH1}."
    )
    lines.append("")

    lines.append("4. NAJMANJA GRESKA KOJU GALLAGER B NE ISPRAVLJA")
    lines.append("-" * 68)

    if failure is None:
        lines.append("Nije pronadjena neuspesna greska.")
    else:
        for item in failure["checked_weights"]:
            if item["all_corrected"]:
                lines.append(
                    f"Tezina {item['weight']}: ispravljeno svih "
                    f"{item['total']} obrazaca greske."
                )
            else:
                lines.append(
                    f"Tezina {item['weight']}: neuspeh pronadjen nakon "
                    f"{item['tested']} od {item['total']} ispitanih obrazaca."
                )

        lines.append("")
        positions_one_based = [p + 1 for p in failure["positions"]]
        lines.append(f"Minimalna neuspesna tezina = {failure['weight']}")
        lines.append(
            "Pozicije jedinica (1-based): "
            + ", ".join(str(p) for p in positions_one_based)
        )
        lines.append("e = " + vector_text(failure["error"]))
        lines.append(
            "Rezultat Gallager B algoritma = "
            + vector_text(failure["decoded"])
        )
        lines.append(f"Broj iteracija = {failure['iterations']}")
        lines.append("")
        guaranteed_t = (d_min - 1) // 2
        lines.append(
            "Poredjenje sa kodnim rastojanjem: minimalna neuspesna "
            f"tezina je {failure['weight']}, dok je d_min = {d_min}."
        )
        lines.append(
            f"Za d_min = {d_min}, poluprecnik garantovanog jednoznacnog "
            f"ispravljanja je t = floor((d_min-1)/2) = {guaranteed_t}. "
            "Zato samo kodno rastojanje ne garantuje ispravku nijedne "
            "greske tezine 1; Gallager B ovde konkretno ne ispravlja "
            f"navedeni obrazac tezine {failure['weight']}."
        )

    return "\n".join(lines)
