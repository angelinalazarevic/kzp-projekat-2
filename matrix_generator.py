"""Konstrukcija regularne Gallager LDPC matrice H."""

import random


def validate_parameters(n, m, row_weight, col_weight):
    """Proverava da li su zadati parametri medjusobno saglasni."""
    if n <= 0 or m <= 0:
        raise ValueError("n i n-k moraju biti pozitivni.")

    if row_weight <= 0 or col_weight <= 0:
        raise ValueError("wr i wc moraju biti pozitivni.")

    if n * col_weight != m * row_weight:
        raise ValueError("Mora da vazi n * wc = (n-k) * wr.")

    if m % col_weight != 0:
        raise ValueError("n-k mora biti deljivo sa wc.")


def build_first_group(n, m, row_weight, col_weight):
    """Pravi prvu, deterministicku grupu redova H1."""
    rows_per_group = m // col_weight
    first_group = []

    for row_index in range(rows_per_group):
        row = [0] * n
        start = row_index * row_weight
        end = start + row_weight

        for column in range(start, end):
            row[column] = 1

        first_group.append(row)

    return first_group


def permute_group(first_group, permutation):
    """Pravi Hk prema formuli [Hk]ij = [H1]i,p(j).

    permutation[j] govori iz koje kolone H1 se uzima element
    koji ide u kolonu j nove grupe.
    """
    group = []
    n = len(permutation)

    for first_row in first_group:
        new_row = []

        for column in range(n):
            source_column = permutation[column]
            new_row.append(first_row[source_column])

        group.append(new_row)

    return group


def generate_h(n, m, row_weight, col_weight, seed):
    """Generise H i vraca i permutacije koriscene za grupe 2, 3, ..."""
    validate_parameters(n, m, row_weight, col_weight)

    rows_per_group = m // col_weight

    if rows_per_group * row_weight != n:
        raise ValueError("Za ovu konstrukciju mora da vazi n = m' * wr.")

    first_group = build_first_group(
        n,
        m,
        row_weight,
        col_weight,
    )

    matrix_h = [row[:] for row in first_group]
    permutations = []

    rng = random.Random(seed)

    for _ in range(1, col_weight):
        permutation = list(range(n))
        rng.shuffle(permutation)
        permutations.append(permutation[:])

        group = permute_group(first_group, permutation)
        matrix_h.extend(group)

    return matrix_h, permutations


def row_weights(matrix_h):
    return [sum(row) for row in matrix_h]


def column_weights(matrix_h):
    if not matrix_h:
        return []

    number_of_columns = len(matrix_h[0])
    result = []

    for column in range(number_of_columns):
        result.append(sum(row[column] for row in matrix_h))

    return result


def matrix_is_regular(matrix_h, row_weight, col_weight):
    """Proverava da svaki red ima wr, a svaka kolona wc jedinica."""
    return (
        all(weight == row_weight for weight in row_weights(matrix_h))
        and all(weight == col_weight for weight in column_weights(matrix_h))
    )


def format_matrix(matrix_h):
    """Pretvara matricu u citljiv tekst."""
    return "\n".join(" ".join(str(value) for value in row) for row in matrix_h)


def format_permutation(permutation):
    """Prikazuje permutaciju kao 1-based, kao u literaturi."""
    return "(" + ", ".join(str(value + 1) for value in permutation) + ")"
