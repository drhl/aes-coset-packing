# Weryfikacja kandydata: 256 referencji w 7r AES-128

## Zakres

Celem było sprawdzenie konstrukcji, w której każdy pełny delta-set dostarcza 256 zakotwiczonych partial delta-setów `T[a XOR i]`, `i=0..31`, a każda taka instancja wykonuje procedurę online Bao z tą samą tablicą offline. Testy obejmują reindeskację, pokrycie właściwego rekordu, lokalny rozkład fixed-target oraz hit-selected mini-slice key recovery. Nie wykonano pełnego ataku o koszcie ponad 2^112 Enc i nie zmierzono pełnej tablicy offline.

## Środowisko i integralność

- Serwer obliczeniowy, Linux x86-64, GCC 14.4.1, 48 CPU; testy używały `OMP_NUM_THREADS=16`.
- GPU były dostępne, ale nie były potrzebne do tych testów CPU.
- Końcowe warianty skompilowano z `-O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp` (testy fixed7r również z `-lm`).
- `SHA256SUMS` opisuje lokalne źródła i logi. Źródła użyte w tym środowisku miały zgodne skróty z lokalnymi odpowiednikami.

## Wyniki

| Test | Źródło i log | Wynik | Zakres |
|---|---|---|---|
| Pierwotny baseline 7r | `baseline_suite1.c`, `logs/baseline_suite1.log` | 10/10 dla `last_mc=0` i 10/10 dla `last_mc=1` | Kontrola istniejącej implementacji z rzeczywistymi tablicami RAM |
| Wszystkie 256 referencje, planted targets | `candidate_verify.c`, `logs/candidate_verify.log` | 1024/1024 przy każdej konwencji; łącznie 2048/2048 | Poprawność reindeskacji i mini-slice recovery; nie jest to pomiar fixed-target success |
| Dodatkowy deterministyczny filtr, planted targets | `candidate_verify.c` z `-DEXTRA4`, `logs/candidate_extra4.log` | 46/46 i 50/50; łącznie 96/96 | Pokrycie właściwego rekordu po dodatkowym filtrze; planted, nie success-rate ataku |
| Fixed-target 7r, cztery różnice, 4-bit output | `fixed7r_mc4.c`, `logs/fixed7r_mc4.log` | 6338/10000 = 63.38%; model 63.196333%; Wilson 95% [62.430787%,64.318937%]; 10046 raw hits | Wszystkie 256 referencji, 256 pełnych setów na klucz, wspólny klucz w obrębie próby |
| Fixed-target 7r + deterministyczny EXTRA4 | `fixed7r_extra4.c`, `logs/fixed7r_extra4.log` | 6302/10000 = 63.02%; model 63.206863%; Wilson 95% [62.068995%,63.961005%]; 9971 raw hits | 4096 pełnych setów na klucz, wszystkie referencje; model z rangami par |
| Fixed-target, hit-selected mini-slice | `fixedhit_verify.c` z `-DEXTRA4`, `logs/fixedhit_verify.log` | 10/10 przy każdej konwencji; łącznie 20/20 | Referencja znaleziona przez wyszukiwanie fixed-target hit, następnie pełny mini-slice H/S i odzyskanie właściwych pól klucza |
| Rekonstrukcja master key z final round key | `keyrec_verify.c`, `logs/keyrec_verify.log` | 100000/100000 poprawnych rekonstrukcji; 0/100000 zaakceptowanych negatywnych kontroli | Odwrotne AES-128 key expansion i test szyfrowania; nie jest to wykonanie pełnej fazy online |
| GPU fixed-target full-byte + low4 | `gpu_fixedhit_search.cu`, `logs/gpu_fixedhit_search.log` | Hit w 1.125 s; host CPU potwierdził wszystkie warunki | Dokładnie wariant full-byte + low4 używany w dowodzie; test hit-selected |
| CPU replay GPU hit | `fixedhit_gpu_replay.c`, `logs/fixedhit_gpu_replay.log` | 1/1 dla każdej konwencji, łącznie 2/2 | Realny mini-slice H/S, poprawne pola klucza, zero coverage failure; nie jest to pełny atak |
| Wczesny 36-bitowy join C | `fixedhit_earlyjoin.c`, `logs/fixedhit_earlyjoin.log` | 1/1 dla każdej konwencji, łącznie 2/2 | Ten sam GPU-hit, cztery pełne bajty + low4(C5), wszystkie kolizje zachowane; nie jest to pomiar pełnego outer |
| Kontrola filtrów i rang | `verify_filters.py`, `logs/verify_filters.log` | Full-byte + low4: 16/16 `unsat`; low4 + high4: rangi 4×32 i 12×36 | Rozstrzyga wyłączność i poprawny model EXTRA4 w modelu random-output |

### Model EXTRA4

Dla 16 par między połówkami cosetu bezpośrednia analiza liniowa daje cztery pary rangu 32 i dwanaście par rangu 36. Wszystkie układy affine są spójne. Benchmark używa zatem

```
h = 8*2^-20 - (4*2^-32 + 12*2^-36)
P = 1 - (1-h)^(4096*32) = 0.6320686308624324...
```

W logu ta sama wartość jest wypisana procentowo jako **63.206863086%**. Obserwacje to 6302/10000 i 9971 surowych trafień; przedziały ufności podano w tabeli powyżej.

## Co te testy ustalają

1. Dla każdej referencji `a`, partial set `T[a XOR i]` ma te same różnice wejściowe `i` co oryginalna instancja Bao, o ile indeksacja odbywa się według aktywnego bajta na wejściu distinguisherra.
2. W realnie wykonanych mini-slice'ach wszystkie 2048 planted referencji zachowały pokrycie i właściwe pola klucza; po dodatkowym filtrze wszystkie 96 akceptowane referencje również zachowały pokrycie.
3. Dla z góry ustalonych targetów rozkłady lokalne na właściwej funkcji 7r AES są zgodne z modelami w granicach przedziałów ufności.
4. Dwadzieścia hit-selected przypadków fixed-target przeszło przez rzeczywiste tablice H/S i dało właściwe pola klucza. Selekcja trafienia była użyta wyłącznie do skrócenia testu; częstość trafień mierzono w niezależnych, nieselekcjonowanych seriach.
5. `verify_filters.py` potwierdziło w Z3 16/16 `unsat` dla pełnobajtowych różnic + `low4(Delta z_5)=0`. W `PROOF.md` daje to dokładny model bez retencji. Wczesny join i jego koszty są zapisane osobno.
6. GPU znalazło hit dokładnie dla pełnobajtowego wariantu, host go potwierdził, a CPU replay dał 2/2 poprawnych mini-slice wyników.
7. Wczesny 36-bitowy join został wykonany w kodzie `fixedhit_earlyjoin.c`, z pełnym indeksem C i zachowaniem kolizji; ten sam hit dał 2/2 poprawnych wyników. To sprawdza regułę joinu, nie pełny koszt outer.

## Czego te testy nie ustalają

- Nie wykonano pełnej tablicy offline ani pełnego ataku o docelowej złożoności.
- Nie jest to bezwarunkowy dowód wspólnego rozkładu przy ustalonym kluczu AES; serię traktujemy jako walidację modelu, nie twierdzenie o wszystkich kluczach.
- Hit-selected mini-slice nie dowodzi pełnoskalowej kompletności wszystkich parametrów offline ani wykonania pełnego strumienia kandydatów.
- Wariant `D=2^36` ma w `PROOF.md` wczesny 36-bitowy join zamiast losowej retencji: pełny outer `2^32`, `2^112` par A/B i sond C oraz oczekiwane `2^116` zwróconych rekordów (16 na sondę). Pełny konserwatywny ledger obejmuje budowę i indeksowanie list, odczyty A/B, sondy/odczyty C, suffixy i zapisy H. Daje `2^74.099535673551...` Enc dla S-boxów, pełną arytmetykę `2^113.584962500724... < 2^113.9` Enc, Medium MA `<2^116.2`, Huge MA `2^116` i wszystkie MA `<2^117.1`. Subtotal suffixów wynosi `2^112.0`; pełne MA obejmują dodatkowo wszystkie listy. Oba rachunki false-matchów jawnie dają `2^8`: przed nibble'em `2^116*2^108*2^-216`, a po nim `2^116*2^104*2^-212`. Nie wykonano pełnej tablicy ani pełnego ataku w docelowej skali.
- Nie zmierzono pełnego 216-bitowego rozkładu wrong-key false matches ani pełnego master-key recovery w docelowej skali.
- `correct_here` porównuje cztery wybrane pola klucza; nie jest to ani rekonstrukcja pełnego AES-128 master key, ani test odrzucania wszystkich fałszywych kandydatów.
- Test planted EXTRA4 (`candidate_verify.c`) używa zerowego **low nibble** \(\Delta z_5\), natomiast fixed-target EXTRA4 (`fixed7r_extra4.c` i `fixedhit_verify.c`) używa zerowego **high nibble**. Są to osobne sanity checki i ich wyników nie wolno łączyć jako jednego eksperymentu.
- Model EXTRA4 jest dokładny dla jednej 8-referencyjnej komórki przy niezależnych jednorodnych wyjściach; potęga po cosetach dodatkowo zakłada niezależność komórek i delta-setów. Nie jest to udowodniona dokładna wartość dla AES.
- Dla jednego delta-setu modelowy any-hit wynosi w przybliżeniu 0.390% bez EXTRA4 i 0.0244% z EXTRA4. Wysokie 63% odnosi się dopiero do odpowiednio 256 i 4096 delta-setów na klucz, czyli \(2^{16}\) lub \(2^{20}\) plaintextów na klucz.

## Polecenia

Po skopiowaniu źródeł do pustego katalogu na serwerze z GCC:

```sh
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp candidate_verify.c -o candidate_verify -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp -DEXTRA4 candidate_verify.c -o candidate_extra4 -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp fixed7r_mc4.c -o fixed7r_mc4 -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp fixed7r_extra4.c -o fixed7r_extra4 -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp -DEXTRA4 fixedhit_verify.c -o fixedhit_verify -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp keyrec_verify.c -o keyrec_verify -lm
nvcc -O3 -arch=sm_120 -Xcompiler -fopenmp,-Wall,-Wextra gpu_fixedhit_search.cu -o gpu_fixedhit_search -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp -DEXTRA4 fixedhit_gpu_replay.c -o fixedhit_gpu_replay -lm
gcc -O3 -Wall -Wextra -Werror -Wno-unused-function -fopenmp -DEXTRA4 fixedhit_earlyjoin.c -o fixedhit_earlyjoin -lm

OMP_NUM_THREADS=16 ./candidate_verify
OMP_NUM_THREADS=16 ./candidate_extra4
OMP_NUM_THREADS=16 ./fixed7r_mc4
OMP_NUM_THREADS=16 ./fixed7r_extra4
OMP_NUM_THREADS=16 ./fixedhit_verify
OMP_NUM_THREADS=16 ./keyrec_verify
./gpu_fixedhit_search
OMP_NUM_THREADS=16 ./fixedhit_gpu_replay
OMP_NUM_THREADS=16 ./fixedhit_earlyjoin
python -B verify_filters.py  # wymaga z3-solver
```

Wyniki należy porównać z plikami w `logs/`. `make_*.py` zachowują pochodzenie modyfikacji, ale końcowe pliki C/CUDA są samodzielne i nie wymagają tych skryptów do kompilacji. Replay `fixedhit_gpu_replay.c` używa dołączonego `found_hit.inc` wygenerowanego przez GPU search.

Osobny dokument `PROOF.md` zawiera pełny rachunek dla wariantu `D=2^32` bez retencji oraz wariantu `D=2^36` z deterministycznym 36-bitowym joinem. Obejmuje pokrycie, dane, koszty, sukces w modelu i weryfikację końcową. Zakres modelu idealizowanego oraz brak pełnej implementacji w docelowej skali są jawnie zaznaczone.
