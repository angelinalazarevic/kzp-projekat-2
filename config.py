"""Parametri projektnog zadatka."""

# Podaci studentkinje (broj indeksa u standardnom zapisu redni-broj/godina)
INDEX = "66-2022"

# Za fiksni numericki seed u ovoj implementaciji koristi se broj indeksa
# bez separatora: 66-2022 -> 662022.
SEED = int(INDEX.replace("-", ""))

# Parametri iz zadatka
N = 15
M = 9                  # n - k, odnosno broj redova matrice H
ROW_WEIGHT = 5         # w_r
COL_WEIGHT = 3         # w_c

# Pragovi za Gallager B
TH0 = 0.5
TH1 = 0.5

# Maksimalan broj iteracija; algoritam se normalno zaustavlja ranije,
# kada je H * x^T = 0 (sve kontrolne jednacine zadovoljene).
MAX_GALLAGER_ITERATIONS = 100
