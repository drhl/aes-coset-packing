# Kandydat na pełne twierdzenie w modelu idealizowanym

## Model

Niech funkcja wyjściowa distinguisherra dla każdego pełnego delta-setu będzie niezależną jednorodną funkcją losową na ośmiobitowym wejściu aktywnym. Dla każdego błędnego kandydata, który przechodzi wszystkie wcześniejsze filtry, przyjmujemy jednorodną sygnaturę na pozostałej przestrzeni i niezależność od zawartości H. Jest to warunek po selekcji, nie tylko jednorodność przed nią. Dla joinu offline każda sonda `J_AB` jest jednorodna na 36-bitowych indeksach i niezależna od zawartości bieżącej Listy C; liczności zwróconych rekordów, pamięć i MA są wartościami oczekiwanymi. Nie zakładamy niezależności między sondami. Weryfikacja końcowa jest wykonywana na rzeczywistej parze plaintext–ciphertext i nie używa modelu losowego dla poprawnego kandydata.

## Konstrukcja

Offline stosujemy bez zmian pełną tablicę Bao dla 7r AES-128 `+MC`: cztery pełnobajtowe warunki różnicowe oraz 27-bajtowe sygnatury. Nie przerzedzamy tablicy.

Online odpytujemy jedną strukturę `D_3` zawierającą `2^32` plaintexty. Dla każdego wymaganego początkowego zgadnięcia klucza struktura daje `2^24` pełnych delta-setów. Dla każdego setu i każdego `a` w `F_2^8` tworzymy partial set `(T[a XOR i])`, `i=0..31`, i wykonujemy niezmienione Online1/Online2. Każde dopasowanie H kończy się zgadnięciem ośmiu pozostałych bajtów `Khat_7` i pełnym testem szyfrowania.

## Poprawność

Dla ustalonego `a` różnica aktywnego bajta między tekstem `i` i referencją wynosi `(a XOR i) XOR a = i`. Zatem jest to dokładnie instancja Bao z permutacją etykiet. Pełna enumeracja referencyjnych parametrów offline obejmuje właściwą trajektorię dla każdego `a`.

W wariancie `+MC` online daje osiem bajtów `Khat_7[2,3,5,6,8,9,12,15]`; pozostaje osiem `[0,1,4,7,10,11,13,14]`, czyli `2^64` uzupełnień. Dla każdego uzupełnienia oblicza się `K_7=MC(Khat_7)` i odwraca AES-128 key expansion do master key. Przed akceptacją należy sprawdzić zgodność z aktualnymi `K_0/K_1` oraz relacjami `Khat_6`, a następnie wykonać pełne szyfrowanie znanych par. Porównanie z prawdziwym master key nie jest częścią ataku. Dla `last_mc=0` uzupełnia się bezpośrednio `K_7`, bez przenoszenia tożsamości z daszkiem.

Ten rachunek nie zastępuje pełnej, nieprzypiętej ścieżki black-box do odzyskania ośmiu znanych bajtów. Testy mini-slice porównują jedynie wybrane pola i nie dowodzą kompletności całego strumienia kandydatów.

## Dane i zdarzenia

Jedna struktura daje `2^24 * 256 = 2^32` instancji referencyjnych przy `2^32` CP. Każda instancja ma prawdopodobieństwo `2^-32` czterech warunków różnicowych. Oczekiwana liczba surowych trafień wynosi 1.

Dla wyjątku czterech różnic, w jednym cosecie ośmiu baz:

```
h(1) = 8*256^-4 - 16*256^-7 = 2^-29 - 2^-52.
```

Wszystkie `2^24 * 32 = 2^29` cosety są niezależne w modelu. Zatem

```
P_raw = 1 - (1 - (2^-29 - 2^-52))^(2^29)
      = 0.63212051531652262980063190049199...
```

Nie ma żadnej retencji ani dodatkowego założenia o niezależnych monetach.

## Koszt

Liczba instancji online jest równa liczbie instancji w bazowym ataku Bao przed końcowym trade-offem. Można je wykonywać sekwencyjnie, bez współdzielenia obliczeń i bez zwiększania pamięci roboczej. Stąd dziedziczone średnie koszty:

- online: `2^108.7` Enc;
- offline: `2^117.9` Enc;
- pamięć: `2^120.8` stanów dla `2^120` rekordów po 27 bajtów.

Dla porównania, bazowy punkt Bao przed końcowym trade-offem używa `2^40` CP przy tych samych zasobach. Konstrukcja zmniejsza dane 256-krotnie do `2^32` CP.

## Fałszywe dopasowania i pełna weryfikacja

W modelu wrong-key oczekiwana liczba pełnych dopasowań wynosi

```
2^120 * 2^104 * 2^-216 = 2^8.
```

Każde dopasowanie wymaga co najwyżej `2^64` dopełnień `Khat_7`, więc oczekiwany końcowy koszt to `2^72` weryfikacji. Dla jednej 128-bitowej pary plaintext–ciphertext oczekiwana liczba zaakceptowanych błędnych kluczy w modelu idealnego szyfru wynosi `2^8 * 2^64 * 2^-128 = 2^-56`. Poprawny klucz zawsze przechodzi weryfikację.

## Zakres twierdzenia

Jest to pełny rachunek w powyższym modelu idealizowanym, nie bezwarunkowy dowód prawdopodobieństwa dla deterministycznego AES pod ustalonym kluczem. Pełna implementacja black-box w docelowej skali nie została wykonana.

## Wariant `D=2^36` bez niezależnej retencji

Losową redukcję tablicy można zastąpić deterministycznym warunkiem `low4(Delta z_5)=0`, stosowanym offline i online. Dla czterech pełnobajtowych różnic ze stałymi `1,2,4,8` pojedyncze zdarzenie ma `p=2^-36`.

### Deterministyczna wyłączność i sukces

Oprócz par już wykluczonych przez Sidona, wszystkie 16 par między połówkami cosetu staje się niespójnych po dodaniu tego warunku. Niezależna kontrola `verify_filters.py` daje 16/16 `unsat` w Z3. Zatem zdarzenia są parami wykluczane w cosecie, a

```
h = 8 * 2^-36 = 2^-33
P = 1 - (1 - 2^-33)^(2^33)
  = 0.63212055884997108017425811219344...
```

Nie ma założenia RET. Właściwy rekord po takim trafieniu jest obecny deterministycznie.

Dla wspólnego punktu odniesienia końcowy Bao ma `2^36` instancji z jedną referencją, `p=2^-32` i retencję `2^-4`. W modelu RF+RET:

```
P_Bao = 1 - (1 - 2^-36)^(2^36)
      = 0.63212055883123435362558535877607...
```

Nasza deterministyczna wartość `0.632120558849971080...` zgadza się z nim na poziomie 63.21%. Po użytecznym zdarzeniu lemat pokrycia i pełna rekonstrukcja końcowa dają pełny klucz; błędni kandydaci są odrzucani przez szyfrowanie bez przerywania dalszego przetwarzania.

### Wczesna enumeracja offline

Nie wolno jedynie odrzucać rekordów po pełnej enumeracji. W Algorytmie 3 stosujemy wczesny 36-bitowy join:

1. Dla każdego z `2^32` outerów budujemy listy A, B i C dokładnie raz; każda ma `2^40` rekordów.
2. Listę C indeksujemy przez `(C_1,C_2,C_3,C_4,low4(C_5))`.
3. Dla każdego A odczytujemy jego rekord raz, po czym skanujemy wszystkie B. Nie przeliczamy wektora B dla kolejnych A.
4. Dla pary A/B obliczamy wymagany indeks
   `(d_1 XOR A_1 XOR B_1, ..., d_4 XOR A_4 XOR B_4, low4(A_5 XOR B_5))`.
5. Dopiero zwrócone trójki dają pełną sygnaturę i zapis do H. Wszystkie kolizje pozostają zachowane.

Jednorodność sondy `J_AB` oraz jej niezależność od bieżącej Listy C dają dla dowolnej zawartości listy:

```
E[returned per probe]
  = sum_j Pr[J_AB=j] * |C_j|
  = 2^-36 * 2^40 = 2^4 = 16.
```

Nie jest potrzebna niezależność między sondami. Oznaczamy przez R łączną liczbę zwróconych trójek. W modelu:

```
probes C = A/B pairs = 2^32 * 2^80 = 2^112
E[R]                  = 2^112 * 2^4 = 2^116.
```

### Pełny konserwatywny ledger arytmetyki

Liczba S-boxów obejmuje propagację outerów i jednokrotną budowę każdej listy:

```
2^32 * (3*2^40*32*5 + 32*4) / 112 = 2^74.099535673551... Enc.
```

Sam subtotal za scalenie suffixów wynosi `2^-4 * E[R] = 2^112.0` Enc. Pełny koszt offline obejmuje wszystkie fazy z celowym nadmiarem:

- jeden pełny Enc na każdą parę A/B za `J_AB` i arytmetykę pętli;
- dwa 32-bajtowe merge'e, czyli `2^-3` Enc, na każdy zwrócony rekord za suffix i przygotowanie rekordu;
- dodatkowo jeden Enc na rekord listy za prace nie-S-box oraz jeden Enc na outer;
- dostępy do pamięci są liczone osobno poniżej.

Zatem

```
E[C_off] <= 2^74.099535673551... + 2^112 + 2^-3*E[R]
            + 3*2^72 + 2^32
         = 2^113.584962500724...
         < 2^113.6 < 2^113.9 Enc.
```

Są to celowe narzuty rachunkowe, nie pomiary czasu. Publikowane `2^113.9` Bao pozostaje jego wartością S-box-only. Nie przeliczamy jego całości XOR-inclusive i nie zgłaszamy przewagi offline.

### Pełny ledger MA i pamięci

Rezerwujemy po 32 bajty na rekord A/B/C, więc każda lista ma `2^45` bajtów i należy do Medium; H jest Huge. Lista C używa bezpośredniej tablicy `2^36` głowic bucketów i rekordów powiązanych, bez sortowania porównaniami. Bardzo luźny budżet `2^75` Medium MA obejmuje budowę i indeksowanie wszystkich list; dokładniejsze ograniczenie tej części to `5*2^72 + 2^68 <= 2^75`. Do tego dochodzą:

- `2^72` odczyty A;
- `2^112` odczyty B i `2^112` sond C;
- oczekiwane `E[R]=2^116` odczyty zwróconych rekordów C;
- oczekiwane `E[R]=2^116` zapisy H.

Stąd

```
E[Medium MA] <= 2^75 + 2^72 + 2^113 + E[R]
             = 2^116.169925001443... < 2^116.2
E[Huge MA]   = E[R] = 2^116
E[all MA]    <= 2^116.169925001443... + 2^116
             = 2^117.087462841251... < 2^117.1.
```

Powyższa suma MA obejmuje wszystkie fazy list i tabel. Pamięć w spakowanych 128-bitowych stanach, z 32-bajtowymi rekordami list i dodatkowymi `2^36` stanami na indeks, wynosi

```
E[memory] <= (27/16)*E[R] + 3*2^40*(32/16) + 2^36
          = 2^116.754887502163... < 2^116.8.
```

Wszystkie liczności zwróconych rekordów, pamięć i MA są wartościami oczekiwanymi w modelu zapytań, nie granicami worst-case dla rzeczywistego AES.

### Online i kandydaci

`D=2^36` daje `2^28` pełnych setów i `2^36` instancji referencyjnych. Zachowane procedury online dają `2^112.7` Enc. Przed zastosowaniem dodatkowego nibble'a mamy `2^108` kandydatów i 216-bitową sygnaturę:

```
2^116 * 2^108 * 2^-216 = 2^8.
```

Równoważnie, wczesne zastosowanie nibble'a redukuje liczbę kandydatów do `2^104` i pozostawia 212-bitową sygnaturę:

```
2^116 * 2^104 * 2^-212 = 2^8.
```

Redukcja liczby sond o cztery bity jest konieczna w drugim rachunku. Pełna weryfikacja kosztuje oczekiwane `2^8 * 2^64 = 2^72` i jest zdominowana przez online.

To zamyka wariant `D=2^36` w tym samym modelu idealizowanym: poprawność, dane, pokrycie, pełny konserwatywny koszt i sukces są zapisane bez niezależnej retencji. Nadal nie jest to wykonanie pełnego ataku ani bezwarunkowy dowód rozkładu dla AES. Rachunek wykonuje `tools/verify_offline_ledger.py`, uruchamiany również przez `tools/verify.py`. Skrypt wyprowadza liczbę zwróconych rekordów z rozmiarów list i kontroluje arytmetykę przyjętych narzutów; nie sprawdza jednorodności faktycznych zapytań AES.

## Walidacja dokładnie pełnobajtowego wariantu

`gpu_fixedhit_search.cu` znalazło fixed-target hit dla pełnych ośmiobitowych warunków i `low4(Delta z_5)=0`; host CPU niezależnie potwierdził hit. `fixedhit_gpu_replay.c` następnie przeszedł mini-slice dla obu konwencji końcowej rundy: 2/2 zgodnych trafień i 2/2 poprawnych wyników, bez coverage failure. `fixedhit_earlyjoin.c` powtórzył to z wczesnym 36-bitowym indeksem C. Są to testy hit-selected z przypiętymi pozostałymi parametrami i porównaniem wybranych pól klucza, nie pełna no-pin black-box implementacja, pomiar sukcesu ani pełnej złożoności.
