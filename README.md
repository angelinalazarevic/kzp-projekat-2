# Kompresija i zaštita podataka - Projektni zadatak 2


## Podaci zadatka

- broj indeksa: `66-2022`
- `n = 15`
- `n-k = 9`
- `wr = 5`
- `wc = 3`
- `th0 = th1 = 0.5`

Pythonov standardni generator `random` koristi `662022` (broj indeksa
zapisan bez crtice) kao fiksni celobrojni seed, tako da se pri svakom
pokretanju dobijaju iste permutacije i ista matrica `H`.

## Zahtevi

- Python 3.10 ili noviji (testirano na 3.12);
- samo standardna biblioteka (`random`, `itertools`, `math`, `pathlib`), bez
  spoljnih paketa.

## Šta program radi

1. konstruiše regularnu Gallager LDPC matricu `H`;
2. generiše drugu i treću grupu redova pseudoslučajnim permutacijama;
3. pravi tabelu sindroma i korektora minimalne težine;
4. određuje minimalno kodno rastojanje iscrpnom proverom svih 15-bitnih reči;
5. implementira Gallager B algoritam razmene binarnih poruka;
6. automatski proverava greške težine 1, 2, 3, ... i nalazi najmanju težinu
   za koju postoji greška koju Gallager B ne ispravlja;
7. pravi `report.txt` sa svim rezultatima.

## Pokretanje

U folderu projekta pokrenuti:

```bash
python main.py
```

Nije potrebno unositi parametre ručno. Broj indeksa i svi parametri zadatka
nalaze se u `config.py`.

Za automatsku proveru:

```bash
python tests.py
```

## Fajlovi

- `config.py` - parametri zadatka i broj indeksa;
- `matrix_generator.py` - konstrukcija matrice `H` i permutacije;
- `gf2.py` - osnovne operacije nad GF(2);
- `syndrome.py` - generisanje tabele sindroma i korektora;
- `syndrome_decoder.py` - dekodiranje pomoću sindroma;
- `distance.py` - određivanje minimalnog kodnog rastojanja;
- `gallager_b.py` - Gallager B algoritam;
- `error_search.py` - traženje najmanje neuspešne greške;
- `report.py` - sastavljanje tekstualnog izveštaja;
- `main.py` - pokretanje celog projekta;
- `tests.py` - jednostavne automatske provere;
- `report.txt` - konkretni rezultati za indeks `66-2022`.
