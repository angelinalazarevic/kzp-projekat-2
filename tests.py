"""Jednostavne automatske provere bez dodatnih biblioteka.

Provere su nezavisne od main.py toka: svaka funkcija testira jedan deo
projekta i, gde je to moguce, racuna ocekivanu vrednost drugim putem nego
kod koji se testira (a ne samo poziva istu funkciju i poredi sa samom
sobom).
"""

from itertools import combinations

from config import (
    COL_WEIGHT,
    M,
    N,
    ROW_WEIGHT,
    SEED,
    TH0,
    TH1,
)
from distance import explain_minimum_codeword, find_minimum_distance
from error_search import find_smallest_failing_error, make_error
from gallager_b import (
    decide_bit,
    gallager_b_decode,
    make_check_messages,
)
from gf2 import hamming_weight, is_codeword, rank_gf2, syndrome, xor_vectors
from matrix_generator import build_first_group, generate_h, matrix_is_regular
from syndrome import build_syndrome_table
from syndrome_decoder import decode_with_syndrome


def test_parameter_relations():
    """Provera osnovnih relacija iz zadatka, ne samo koda."""
    assert N * COL_WEIGHT == M * ROW_WEIGHT
    assert M % COL_WEIGHT == 0
    assert (M // COL_WEIGHT) * ROW_WEIGHT == N


def test_matrix():
    h, permutations = generate_h(N, M, ROW_WEIGHT, COL_WEIGHT, SEED)

    assert len(h) == M
    assert len(h[0]) == N
    assert len(permutations) == COL_WEIGHT - 1
    assert matrix_is_regular(h, ROW_WEIGHT, COL_WEIGHT)
    assert all(value in (0, 1) for row in h for value in row)

    # Isti seed mora svaki put dati potpuno isti rezultat.
    h_again, permutations_again = generate_h(N, M, ROW_WEIGHT, COL_WEIGHT, SEED)
    assert h == h_again
    assert permutations == permutations_again

    # Prva grupa je deterministicka: uzastopni blokovi od wr jedinica.
    first_group = build_first_group(N, M, ROW_WEIGHT, COL_WEIGHT)
    rows_per_group = M // COL_WEIGHT
    assert h[:rows_per_group] == first_group
    for row_index, row in enumerate(first_group):
        start = row_index * ROW_WEIGHT
        expected = [0] * N
        for column in range(start, start + ROW_WEIGHT):
            expected[column] = 1
        assert row == expected

    # Grupe 2, 3, ... moraju TACNO zadovoljavati [Hk]ij = [H1]i,p(j).
    for group_index, permutation in enumerate(permutations):
        group = h[(group_index + 1) * rows_per_group : (group_index + 2) * rows_per_group]
        assert sorted(permutation) == list(range(N))
        for i in range(rows_per_group):
            for j in range(N):
                assert group[i][j] == first_group[i][permutation[j]]

    return h


def test_gf2_operations():
    """GF(2) operacije provereni na malim, rucno proverenim primerima."""
    assert xor_vectors([1, 0, 1], [1, 1, 0]) == [0, 1, 1]
    assert hamming_weight([1, 0, 1, 1, 0]) == 3

    small_h = [[1, 1, 0], [0, 1, 1]]
    assert syndrome(small_h, [1, 0, 0]) == [1, 0]
    assert syndrome(small_h, [1, 1, 1]) == [0, 0]
    assert is_codeword(small_h, [1, 1, 1])
    assert not is_codeword(small_h, [1, 0, 0])

    # Rang: dve jednake vrste -> rang 1, ne 2.
    assert rank_gf2([[1, 1, 0], [1, 1, 0]]) == 1
    assert rank_gf2([[1, 0], [0, 1]]) == 2
    assert rank_gf2([[0, 0], [0, 0]]) == 0


def test_rank(h):
    rank = rank_gf2(h)
    # H ima 9 redova, pa rang ne moze biti veci od 9, a mora biti pozitivan
    # jer H nije nula-matrica.
    assert 0 < rank <= M


def test_syndromes(h):
    table = build_syndrome_table(h)
    rank = rank_gf2(h)

    # Broj dostiznih sindroma je 2^rank(H), ne nuzno 2^(n-k).
    assert len(table) == 2 ** rank

    zero = [0] * N

    for s, correction in table.items():
        # Korektor iz tabele mora zaista imati bas taj sindrom.
        assert tuple(syndrome(h, correction)) == s

        # Dekodiranje korektora njim samim mora vratiti nulu.
        decoded, used_correction, _ = decode_with_syndrome(h, correction, table)
        assert decoded == zero
        assert used_correction == correction

    # Nezavisna, iscrpna provera minimalnosti: jedan prolaz kroz svih 2^n
    # vektora, za svaki sindrom pamti se najmanja pronadjena tezina. Ovo je
    # nezavisno od build_syndrome_table (ne koristi ranu terminaciju po
    # rastucoj tezini), pa potvrdjuje da tabela zaista sadrzi korektore
    # minimalne tezine.
    best_weight = {}
    for value in range(2 ** N):
        word = [(value >> (N - 1 - i)) & 1 for i in range(N)]
        s = tuple(syndrome(h, word))
        weight = sum(word)
        if s not in best_weight or weight < best_weight[s]:
            best_weight[s] = weight

    assert set(best_weight.keys()) == set(table.keys())
    for s, correction in table.items():
        assert sum(correction) == best_weight[s]


def test_distance(h):
    d_min, codeword = find_minimum_distance(h)

    assert d_min is not None
    assert codeword is not None
    assert codeword != [0] * N
    assert is_codeword(h, codeword)
    assert sum(codeword) == d_min

    # Nezavisno prebrojavanje kodnih reci: mora biti 2^(n - rang(H)).
    rank = rank_gf2(h)
    codeword_count = sum(1 for v in range(2 ** N) if is_codeword(h, [(v >> (N - 1 - i)) & 1 for i in range(N)]))
    assert codeword_count == 2 ** (N - rank)

    # d_min = 2 mora imati konkretno matematicko objasnjenje (npr. dve
    # identicne kolone H), a ne samo brojnu vrednost.
    explanation = explain_minimum_codeword(h, codeword)
    assert explanation
    if d_min == 2:
        i, j = (idx for idx, bit in enumerate(codeword) if bit == 1)
        col_i = [row[i] for row in h]
        col_j = [row[j] for row in h]
        assert col_i == col_j


def test_gallager_decide_bit():
    """Rucno proverene odluke Gallager B praga za wc = 3, th0 = th1 = 0.5."""
    # 2 od 3 jedinice -> stroga vecina -> odluka 1.
    assert decide_bit([1, 1, 0], received_bit=0, th0=0.5, th1=0.5) == 1
    # 2 od 3 nule -> stroga vecina -> odluka 0.
    assert decide_bit([0, 0, 1], received_bit=1, th0=0.5, th1=0.5) == 0
    # 1 od 2: ni jedna strana nema strogu vecinu -> zadrzava se y_j.
    assert decide_bit([0, 1], received_bit=1, th0=0.5, th1=0.5) == 1
    assert decide_bit([0, 1], received_bit=0, th0=0.5, th1=0.5) == 0
    # Nema poruka -> zadrzava se y_j.
    assert decide_bit([], received_bit=1, th0=0.5, th1=0.5) == 1


def test_gallager_manual_check_step(h):
    """Rucno izracunata prva check->variable poruka na stvarnom H.

    Prva grupa H je uvek [1,1,1,1,1,0,...,0] za prvi red, nezavisno od
    seed-a, pa se ova provera moze uraditi napamet i ne zavisi od
    konkretne permutacije.
    """
    e = [0] * N
    e[0] = 1  # x = e^(0) = y, samo bit 0 je jedinica

    messages = make_check_messages(h, e)
    # Check 0 gleda susede {0,1,2,3,4}. Sa x = [1,0,0,0,0,...]:
    #   poruka ka 0 = XOR(x1,x2,x3,x4) = 0
    #   poruka ka 1 = XOR(x0,x2,x3,x4) = 1
    #   poruka ka 2..4 = XOR ostalih = 1 (jer je samo x0 = 1)
    assert messages[0][0] == 0
    assert messages[0][1] == 1
    assert messages[0][2] == 1
    assert messages[0][3] == 1
    assert messages[0][4] == 1


def test_gallager_fixed_point(h):
    """Kodna rec kao primljena rec je vec x^(0), pa se odmah zaustavlja."""
    zero = [0] * N
    decoded, iterations, history = gallager_b_decode(h, zero, th0=TH0, th1=TH1)
    assert decoded == zero
    assert iterations == 0
    assert history == [zero]


def test_gallager_stop_criterion(h):
    """Kriterijum zaustavljanja je tacno H*x^T = 0 (Primer 8.8.3 u knjizi).

    Algoritam se zaustavlja kad je trenutno stanje kodna rec, a ne kad se
    stanje ponovi. Ako se to nikad ne desi, mora otici do max_iterations.
    """
    for weight in (1, 2):
        for positions in combinations(range(N), weight):
            error = make_error(N, positions)
            decoded, iterations, history = gallager_b_decode(
                h, error, th0=TH0, th1=TH1, max_iterations=30
            )

            assert decoded == history[-1]
            assert iterations == len(history) - 1

            if iterations < 30:
                # Zaustavilo se pre granice samo ako je H*x^T = 0.
                assert is_codeword(h, decoded)
            else:
                # Dostignut je max_iterations bez kodne reci.
                assert not is_codeword(h, decoded)


def test_minimum_failing_error(h):
    """Iscrpna potvrda da je vracena minimalna neuspesna tezina zaista
    minimalna: sve manje tezine moraju biti prijavljene kao potpuno
    ispravljene, a prijavljena tezina mora sadrzati bar jedan neuspeh.
    """
    result = find_smallest_failing_error(h, th0=TH0, th1=TH1)
    assert result is not None

    weight = result["weight"]
    zero = [0] * N

    for item in result["checked_weights"]:
        if item["weight"] < weight:
            assert item["all_corrected"]
            assert item["tested"] == item["total"]

    assert result["decoded"] != zero
    assert sum(result["error"]) == weight

    # Nezavisna potvrda da SVAKI obrazac tezine manje od "weight" zaista
    # uspeva (ponovo se racuna, ne samo cita se izvestaj pretrage).
    for smaller_weight in range(1, weight):
        for positions in combinations(range(N), smaller_weight):
            error = make_error(N, positions)
            decoded, _, _ = gallager_b_decode(h, error, th0=TH0, th1=TH1)
            assert decoded == zero

    # Iscrpna pretraga iznad je dovoljna potvrda minimalnosti neuspeha.


def run_tests():
    test_parameter_relations()
    test_gf2_operations()
    test_gallager_decide_bit()
    h = test_matrix()
    test_rank(h)
    test_syndromes(h)
    test_distance(h)
    test_gallager_manual_check_step(h)
    test_gallager_fixed_point(h)
    test_gallager_stop_criterion(h)
    test_minimum_failing_error(h)
    print("Sve automatske provere su uspesno prosle.")


if __name__ == "__main__":
    run_tests()
