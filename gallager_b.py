"""Gallager B algoritam prema postupku razmene binarnih poruka."""

from gf2 import is_codeword


def check_neighbors(matrix_h, check_index):
    """Promenljivi cvorovi povezani sa zadatim kontrolnim cvorom."""
    result = []

    for bit_index, value in enumerate(matrix_h[check_index]):
        if value == 1:
            result.append(bit_index)

    return result


def bit_neighbors(matrix_h, bit_index):
    """Kontrolni cvorovi povezani sa zadatim promenljivim cvorom."""
    result = []

    for check_index, row in enumerate(matrix_h):
        if row[bit_index] == 1:
            result.append(check_index)

    return result


def make_check_messages(matrix_h, current_word):
    """Korak check -> variable.

    Poruka c_i -> x_j je XOR svih ostalih bitova povezanih sa c_i.
    """
    m = len(matrix_h)
    n = len(matrix_h[0])
    messages = [[None] * n for _ in range(m)]

    for check_index in range(m):
        neighbors = check_neighbors(matrix_h, check_index)

        for target_bit in neighbors:
            value = 0

            for other_bit in neighbors:
                if other_bit != target_bit:
                    value ^= current_word[other_bit]

            messages[check_index][target_bit] = value

    return messages


def decide_bit(messages, received_bit, th0, th1):
    """Donosi novu odluku za jedan bit.

    d0 i d1 su broj pristiglih nula i jedinica. Vrednosti th0 i th1
    primenjuju se na udeo pristiglih poruka. Za wc=3 i th0=th1=0.5
    odluku daje stroga vecina, tj. najmanje dve od tri iste poruke.
    """
    if not messages:
        return received_bit

    d0 = messages.count(0)
    d1 = messages.count(1)
    degree = len(messages)

    if d0 / degree >= th0 and d0 > d1:
        return 0

    if d1 / degree >= th1 and d1 > d0:
        return 1

    return received_bit


def next_iteration(matrix_h, received, current, th0, th1):
    """Izracunava x^(k+1) iz x^(k)."""
    messages = make_check_messages(matrix_h, current)
    n = len(current)
    next_word = []

    for bit_index in range(n):
        incoming = []

        for check_index in bit_neighbors(matrix_h, bit_index):
            incoming.append(messages[check_index][bit_index])

        next_word.append(
            decide_bit(
                incoming,
                received[bit_index],
                th0,
                th1,
            )
        )

    return next_word


def gallager_b_decode(
    matrix_h,
    received,
    th0=0.5,
    th1=0.5,
    max_iterations=100,
):
    """Pokrece Gallager B i vraca rezultat i istoriju iteracija.

    Pocetak: x^(0) = y. Algoritam generise x^(0), x^(1), ... i zaustavlja
    se kada su sve kontrolne jednacine zadovoljene, tj. kada je H*x^T = 0
    (tacan kriterijum zaustavljanja iz literature). Ako se to ne desi do
    max_iterations, dekodiranje se prijavljuje kao neuspesno i vraca se
    poslednje dobijeno stanje.
    """
    current = received[:]
    history = [current[:]]

    if is_codeword(matrix_h, current):
        return current, 0, history

    for iteration in range(max_iterations):
        current = next_iteration(matrix_h, received, current, th0, th1)
        history.append(current[:])

        if is_codeword(matrix_h, current):
            return current, iteration + 1, history

    return current, max_iterations, history
