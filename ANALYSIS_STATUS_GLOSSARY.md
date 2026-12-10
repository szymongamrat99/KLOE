# Glosariusz statusów analizy tagu 3π⁰

Dotyczy potoku `InitialAnalysis_ks_pm_tag_3pi0`. Kody statusu i błędu są
różnymi liczbami: `Status` opisuje wynik etapu, a `Error` podaje szczegółowy
kod `ErrorHandling::ErrorCodes`.

## Status etapu

| Status | Nazwa | Znaczenie |
|---:|---|---|
| 0 | `NOT_RUN` | Etap wyłączony lub pominięty, bo brakuje poprawnego wyniku etapu zależnego. Sam status nie rozróżnia tych przyczyn. |
| 1 | `PASSED` | Etap zakończony pomyślnie według swoich kontroli. Nie oznacza fizycznej walidacji wyniku. |
| 2 | `FAILED` | Niespełniony warunek wymagany przez dany etap, np. brak kandydatów. |
| 3 | `ERROR` | Nieprawidłowe wejście albo błąd podczas obliczeń lub rekonstrukcji, także niezbieżny fit. |

Przy `NOT_RUN` kod błędu zwykle wynosi 0: nie oznacza to, że etap się udał.
Używaj wyników tylko przy `Status == 1`. Gałęzie niezrealizowanych lub
nieudanych etapów mogą zawierać wartości początkowe, zera lub puste wektory.
Status sam nie odrzuca zdarzenia: decyduje o tym flow analizy.

## Gałęzie etapów

Każda para ma postać `<nazwa>Status`, `<nazwa>Error`.

| Nazwa | Etap |
|---|---|
| `neutralPreselection` | Preselekcja neutralnych klastrów. |
| `neutralSixGamma` | Niezależna rekonstrukcja 6γ. |
| `neutralFourGammaFit` | Rekonstrukcja 4γ z fitem trilateracyjnym. |
| `neutralSixGammaWithFourTaken` | Rekonstrukcja 6γ z użyciem fotonów wybranych przez fit 4γ. |
| `chargedInputs`, `chargedKS` | Przygotowanie danych naładowanych i kandydat KS→π⁺π⁻. |
| `chargedBoostKS`, `chargedIPKS`, `chargedQmissKS` | Boost KS, punkt oddziaływania i Qmiss. |
| `triangleSelected`, `triangleAll` | Triangle odpowiednio dla wybranych 4 klastrów lub wszystkich klastrów. |
| `signalFit`, `threePi0Fit` | Łączony fit 4γ lub 6γ z kandydatem KS. |
| `signalFitPulls`, `threePi0FitPulls` | Osobny wynik kontroli pulli; fit może mieć `PASSED`, a pulle `ERROR`. Niepoprawne pulle nie są zapisywane. |
| `pairSixPi0`, `pairSixFourTakenPi0`, `pairTriFitPi0` | Parowanie odpowiednio niezależnych 6γ, 6γ z wybranymi 4γ i fotonów fitu 4γ. |
| `pairTrianglePi0`, `pairTriangleAllPi0`, `pairSignalFitPi0`, `pairThreePi0FitPi0` | Parowanie wyników obu wariantów triangle i obu fitów. |
| `pairTriFitOmega`, `pairTriangleOmega`, `pairTriangleAllOmega`, `pairSignalFitOmega` | Parowanie do ω z fotonów i śladów. To nie jest fit ω. |

Na przykład `threePi0FitStatus == 0` może oznaczać wyłączony fit albo brak
KS; sprawdź konfigurację i `chargedKSStatus`. `threePi0FitStatus == 3`
wymaga sprawdzenia `threePi0FitError` i logu. Wektor `threePi0FitErrors`
zawiera wejściowe błędy fitu; przy udanym ficie jego elementy 43–45 to
odpowiednio σx, σy, σz neutralnego wierzchołka. `threePi0FitFittedErrors`
dotyczy wyniku fitu.

`generatedErrorCode` to kod pobrania zmiennych generowanych, bez osobnego
statusu. W danych lub przy wyłączonej klasyfikacji MC pozostaje 0, więc 0 nie
dowodzi, że zmienne MC zostały obliczone. `errorcode` i `cutApplied` to
starsze pola, nie są zastępstwem dla statusów etapów ani śladem wszystkich
cięć. `has000`, `hasSemileptonic`, `hasKsPM` i pozostałe flagi `has*` są
adnotacjami MC truth, nie decyzją o tagu.

`has_ks_00` i `has_kl_00` zastępują `has00`: oznaczają odpowiednio rozpad
pierwotnego KS lub KL z φ na dokładnie dwa π⁰, bez innych bezpośrednich
produktów rozpadu. Obie flagi mogą być jednocześnie równe 1. Rozpad
zregenerowanego KS nie jest tu liczony, tak jak w dotychczasowym `has00`.
Dla danych obie flagi mają wartość 0.

`mctruth == 9` oznacza φ→KS KL z rozpadami (π⁺π⁻)(π⁺π⁻π⁰), w obu
przypisaniach do KS i KL, bez dodatkowych bezpośrednich produktów rozpadu
kaonów. Kod 8 pozostaje zarezerwowany dla sumy MC w istniejących mapach.
W dopasowaniu CP ten kanał pozostaje częścią tła `Other`, tak jak przed
wydzieleniem. Sama klasyfikacja nie dodaje rekonstrukcji zmiennych generowanych
dla tego kanału. Starszy `Subanalysis/GeneratedVars/src/split_channels.cpp`
używa innej numeracji `mctruth`: jego kod 8 oznacza (π⁺π⁻)(π⁺π⁻).

## Kody błędów

Pełną definicją jest `ErrorCodes` w [ErrorLogs.h](Include/Codes/inc/ErrorLogs.h).
Nie każdy kod występuje w tym potoku; znaczenie ściśle zależy od etapu.

| Kod | Nazwa | Znaczenie |
|---:|---|---|
| 0 | `NO_ERROR` | Brak zgłoszonego błędu; sprawdź także status. |
| 100–110 | `DATA_TYPE`, `RANGE`, `MENU_RANGE`, `FILE_NOT_EXIST`, `TREE_NOT_EXIST`, `NULL_POINTER`, `INITIALIZATION_FAILED`, `EMPTY_CHAIN`, `BAD_BRANCH`, `TTREEREADER_FAIL`, `ENTRY_READ_FAIL` | Kolejno: zły typ, zakres, wybór menu, plik, drzewo, wskaźnik, inicjalizacja, pusty łańcuch, gałąź, czytnik lub odczyt wpisu. `RANGE` może oznaczać również niepoprawne wejście lub konfigurację segmentu. |
| 200 | `DELTA_LT_ZERO` | Ujemna delta równania kwadratowego. |
| 201 | `DENOM_EQ_ZERO` | Zerowy mianownik. |
| 202 | `DET_ZERO` | Zerowy wyznacznik macierzy. |
| 203 | `NAN_VAL` | Nieskończona lub niepoprawna wartość liczbowa. |
| 204 | `CHI_SQR_STEP` | Zbyt mały krok minimalizacji. |
| 205 | `INVALID_PHOTON_NUMBER` | Nieprawidłowa liczba fotonów. |
| 206 | `FOUR_MOM_NOT_FILLED` | Niewypełniony czteropęd. |
| 300 | `NO_VTX_WITH_TWO_TRACKS` | Brak wierzchołka z dwoma śladami. |
| 301, 302 | `LESS_THAN_FOUR_NEUTRAL_CLUSTERS`, `LESS_THAN_SIX_NEUTRAL_CLUSTERS` | Za mało neutralnych klastrów dla wymaganego etapu. |
| 303 | `NO_VTX_WITH_OPPOSITE_TRACKS` | Brak odpowiedniego wierzchołka ze śladami przeciwnych znaków. |
| 304 | `LESS_THAN_FOUR_CLUSTERS_WITH_GOOD_ENERGY` | Za mało klastrów o wymaganej energii. |
| 305 | `NO_TWO_VTX_WITH_TWO_TRACKS` | Brak dwóch wymaganych wierzchołków ze śladami. |
| 306 | `CHARGED_KAON_MASS_PRE` | Niespełnione wymaganie masy naładowanego kaonu w preselekcji. |
| 307–311 | `TRILATERATION_KIN_FIT`, `NO_VALID_SIX_GAMMA_SOLUTION`, `TRIANGLE_REC`, `SIGNAL_KIN_FIT`, `OMEGA_KIN_FIT` | Niepowodzenie odpowiednio fitu 4γ, rozwiązania 6γ, triangle, fitu sygnału lub fitu ω. |
| 312 | `NOT_SINGLE_VTX_EVENT` | Niespełniony warunek jednego wierzchołka dla hipotezy semileptonowej. |
| 313–315 | `PM_KIN_FIT`, `NEU_KIN_FIT`, `THREE_PI0_KIN_FIT` | Niepowodzenie odpowiednio fitu PM, neutralnego lub 3π⁰. Fit może zwrócić także inny, bardziej szczegółowy kod. |
| 400–405 | `CUT_CHI2_SIGNAL`, `CUT_COMB_MPI0`, `CUT_TRCV`, `CUT_INV_MASS_KCH`, `CUT_INV_MASS_KNE`, `CUT_QMISS` | Kody związane odpowiednio z cięciami χ², mas π⁰, `TrcSum`, mas kaonów i Qmiss; nie są automatycznie per-zdarzeniowym zapisem decyzji `StatisticalCutter`. |
| 666, 667 | `NOT_RECOGNIZED`, `IMPROPER_MCTRUTH` | Nierozpoznany błąd lub niepoprawne informacje MC truth. |

`NUM_CODES` w enumie to stała pomocnicza, nie kod zdarzenia. Szczegóły
problemów mogą pojawić się w `error.log`; logi nie zastępują drzewa decyzji
dla każdego zdarzenia.

Fity signal, 3π⁰, ω, PM i neutralny zwracają szczegółowy błąd numeryczny
albo właściwy dla fitu kod błędu przy braku zbieżności, zamiast zapisywać
wynik nieudanego fitu. Fit trilateracyjny 4γ odrzuca niezbieżne próby
kombinacji klastrów i czasu; jeśli żadna próba nie zostanie przyjęta, zwraca
kod 307. `LastFitConverged()` dla niego dotyczy ostatniej próby, niekoniecznie
wybranej kombinacji; wynik całego etapu opisuje `neutralFourGammaFitStatus`.
Niepoprawne czasy
pojedynczego kaonu mają wartość `-999`; komunikaty o tych błędach są
ograniczone do pierwszych dziesięciu w procesie.

## Odrzucone zdarzenia i przykład ROOT

Drzewo `h1` zawiera zdarzenia po wymaganej preselekcji, rekonstrukcji 6γ
i cięciach. Opcjonalne drzewa `BeforePreselection` i `BeforeCuts` zapisują
odpowiednie wcześniejsze etapy, jeśli włączono `output.saveBeforePreselection`
i `output.saveBeforeCuts`. Nie są włączane samą flagą `saveMCTruthAlways`;
aktualny przykład konfiguracji ma oba wyłączone. Nie jest to osobne drzewo
z gotową decyzją każdego cięcia dla wszystkich zdarzeń.

W tagu 3π⁰ `chargedVtxList` zawiera indeksy `iv` (liczone od 1) wierzchołków
o `QuaLv` równym 1 lub -1, z dokładnie dwoma śladami o przeciwnych, niezerowych
znakach krzywizny. Lista nie jest cięciem tagu; w próbce kontrolnej brak
takiego wierzchołka sam nie usuwa zdarzenia z `h1`. Gałąź wejściowa `QuaLv`
jest wymagana.

Na konsoli liczniki `read`, `neutral preselection`, `6gamma reconstruction`,
`neutral tag cuts` są nieważone i zbiorcze; ich różnice pokazują liczby
utracone między etapami, ale nie identyfikatory zdarzeń. Podsumowanie cięć
`cut.analysis.log` dotyczy zdarzeń, które dotarły do `StatisticalCutter`
(dla wyboru z sygnałem także z KS); to nie jest pełny cutflow preselekcji.
Jeżeli `signalOnly` jest włączone, różnica między `read` a liczbą po
preselekcji obejmuje również odrzucone wcześniej zdarzenia MC.

Po otwarciu drzewa `h1` w ROOT można np. obejrzeć wybrane zdarzenia:

```cpp
h1->Scan("nrun:nev:chargedKSStatus:chargedKSError:threePi0FitStatus:threePi0FitError");
h1->Draw("threePi0FitChi2", "threePi0FitStatus == 1");
h1->Scan("nev:threePi0FitStatus:threePi0FitPullsStatus", "threePi0FitStatus == 1");
```

W trybie `THREE_PI0_CONTROL_SAMPLE_TAG` wymagane są neutralna preselekcja,
rekonstrukcja 6γ i cięcia tagu. KS i późniejsze fity są opcjonalne.
`THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION` dodatkowo wymaga KS i
cięcia masy naładowanej. `signalOnly` jest osobnym filtrem MC.

## Regeneracja MC: KS KL → KS KS → π⁺π⁻ 2π⁰

Gałęzie występują w `h1` obu analiz oraz w włączonych snapshotach 3π⁰:

- `regenerationTruthStatus`: `0` — nie dotyczy, `1` — poprawna topologia,
  `3` — błąd; szczegół w `generatedErrorCode` (np. `667`). Nie używaj
  zerowych wartości ani pustych wektorów przy statusie innym niż `1`.
- `regenerationChargedOrigin` i `regenerationNeutralOrigin`: `1` —
  pierwotny KS z φ, `2` — KS z regeneracji KL, `0` — brak informacji.
  `Kchmc` zawsze oznacza końcowy KS→π⁺π⁻, a `Knemc` końcowy KS→2π⁰.
- `Kchmc`, `Knemc` i `KLBeforeRegenerationMC` mają format
  `[px, py, pz, E, |p|, m, x, y, z]`, w MeV i cm. Wierzchołek wektora KL
  jest punktem regeneracji. `trk1MC` to π⁺, `trk2MC` to π⁻.
- `regenerationPhotonsMC` zawiera cztery kolejne czterowektory
  `[px, py, pz, E]`; po dwa pochodzą z jednego π⁰. To fotony generowane,
  nie pozycje ani czasy zrekonstruowanych klastrów. `kine` i `kinmom`
  pozwalają odtworzyć powiązania cząstek i wierzchołków.
- Dotychczasowe `KaonChTimeLABMC`, `KaonChTimeCMMC` i odpowiedniki `Ne`
  pozostają konwencją jak dla rekonstrukcji: jeden końcowy pęd i odległość
  od IP do końcowego wierzchołka. Nie rozdzielają etapu KL i KS.
- `KaonChTimeLABMCPhysical`, `KaonChTimeCMMCPhysical` i odpowiedniki `Ne`
  uwzględniają dwa odcinki dla zregenerowanego kaonu. `DeltaTimeLABMCPhysical`
  i `DeltaTimeCMMCPhysical` to odpowiednio czas strony naładowanej minus
  neutralnej. `RegenerationKLTimeLABMC`/`CMMC` opisują odcinek IP→regeneracja,
  a `RegenerationKSTimeLABMC`/`CMMC` — regeneracja→rozpad KS.
  `regenerationTimeStatus == 1` oznacza dostępne wyniki; w analizie 3π⁰
  ich zapis jest zależny od `kaonProperTimes`.

Wszystkie powyższe czasy są w jednostkach τS, także te z `LAB` w nazwie.
`CMMCPhysical` dla zregenerowanej strony jest **sumą czasów własnych dwóch
odcinków**, nie czasem w jednym wspólnym układzie spoczynkowym. Obliczenie
używa długości prostych odcinków między wierzchołkami i wygenerowanych pędów
KL oraz KS: `tLAB/τS = L E/(p c τS)`, `tproper/τS = L m/(p c τS)`.
To estymata zakładająca prostoliniowy lot, a nie odczyt rzeczywistych czasów
wierzchołków z generatora. Należy ją zweryfikować fizycznie na MC.

## Tag KS→π⁺π⁻ i sygnał KL→π⁺π⁻

Potok `InitialAnalysis_ks_pm_tag_kl_pm` używa tych samych kodów statusu co
powyżej, ale osobnych nazw etapów: `neutralClusters`, `chargedInputs`,
`tagPreselection`, `tagCuts`, `signalPreselection`, `signalCuts`, a dla obu
stron `KSCandidate`/`KLCandidate`, `KSBoost`/`KLBoost`, `KSIP`/`KLIP`,
`KSQmiss`/`KLQmiss`, `KSPMFit`/`KLPMFit` i `KSPMFitPulls`/`KLPMFitPulls`.
Każda nazwa ma gałęzie `Status` i `Error`. Fit o statusie `ERROR` nie daje
wyniku; kontrola pulli jest osobna. `signalCutsStatus` pozostaje `NOT_RUN`
w trybie samego tagu.

`h1` zawiera zdarzenia po tagu, a w trybie pełnej selekcji także po KL.
`BeforePreselection`, jeśli włączone, zapisuje zdarzenia przed filtrem
`signalOnly` i preselekcją tagu, z już obliczoną listą i statusem.
`BeforeTagCuts` zapisuje zdarzenia z kandydatem KS przed jego cięciami.
`BeforeSignalCuts` występuje tylko w trybie pełnej selekcji, po tagu i
przed odrzuceniem przez preselekcję lub cięcia KL. W snapshotach status
przyszłych cięć to `NOT_RUN`: nie są one zapisem decyzji każdego cięcia dla
każdego zdarzenia.

`EventCounts` zawiera nieważone liczniki według pliku wejściowego i
kategorii Data, MC oraz, po klasyfikacji, `mctruth` i flag MC. Etapy obejmują
`input`, `afterSignalOnly`, `tagPreselection`, `tagCandidate`, kolejne
`tagCut/<cutId>`, `tagCuts`, `signalPreselection`, `signalCandidate`,
`signalCut/<cutId>` i `selected`. Liczniki pojedynczych cięć oznaczają
przejście całego prefiksu cięć, nie niezależną wydajność cięcia. Brak
wiersza oznacza brak naliczeń w danym fragmencie.

`chargedVtxList` jest jednoindeksowa i ogranicza wybór zarówno KS, jak i KL;
`vtakenKS` i `vtakenKL` zachowują konwencję indeksów rekonstrukcji.
Statusy czasów `KSRecTime`, `KSBoostTime`, `KSFitTime` i odpowiedniki KL
warunkują użycie ich gałęzi `LAB` i `CM`. Niedostępne czasy i różnice mają
wartość `-999`. Różnice odpowiadają KL minus KS, przy wspólnym `ipKS` dla
wariantów rec/boost oraz `ipPMFitKS` dla fit/fit. Są wyrażone w τS, nie w ns.

## Tag KS→π⁺π⁻ i sygnał KL→3π⁰

Menu **5** używa tego samego tagu KS, ale po tagu próbuje neutralnej
rekonstrukcji. W trybie tagowym `h1` zawiera wszystkie zdarzenia po tagu:
`signalPreselectionStatus` może być `FAILED`, a `neutralSixGammaStatus`
może być `NOT_RUN` lub `ERROR`. Nie filtrują one tagu. W trybie pełnej
selekcji wymagane są preselekcja, rozwiązanie 6γ i osobne cięcia sygnału.
W obu trybach opcjonalne fity i parowania nie odrzucają zdarzeń.

`neutralPreselection`, `neutralSixGamma`, `neutralFourGammaFit`,
`neutralSixGammaWithFourTaken`, `triangleSelected`, `triangleAll`,
`triangleSix`, `trianglePMFit`, `signalFit`, `threePi0Fit`, `omegaFit` i
`neutralFit` mają osobne gałęzie `Status`/`Error`. Nieudane wyniki fitów
mają puste wektory i χ² `-999`; statusy pulli są osobne. Parowania mają
gałęzie `pair...Status`, `pair...Indices`, `pair...PionN` i ewentualnie
`pair...Omega`. Indeksy parowania odnoszą się do odpowiedniej tablicy
fotonów. `triangleSixIndices` i `g6takenSixFourTaken` są indeksami
zero-based w `neutralCluList`; `g6takenSix` to numery klastrów od 1.
Triangle 6γ używa dokładnie szóstki wybranej przez niezależną rekonstrukcję
6γ, także dla więcej niż sześciu klastrów wejściowych.

`neutralSixGammaTruthMatch`, `neutralFourGammaTruthMatch` oraz
`neutralSixFourTakenTruthMatch` opisują oddzielne dopasowanie klastrów do
MC. Brak lub niespójność asocjacji daje `ERROR` i log, ale nie unieważnia
rekonstrukcji ani tagu. `goodClustersSix` i odpowiedniki zawierają
jednoindeksowe numery dopasowanych klastrów tylko przy udanym dopasowaniu.
W MC o `mctruth == 4` `generatedPhotonsStatus == 1` oznacza sześć dostępnych
generowanych fotonów π⁰; `photonMC1`–`photonMC6` zawierają czteropędy.
W innych kanałach status jest `NOT_RUN`. Flagi truth pozostają adnotacjami.

`KSRecTime`, `KSBoostTime` i `KSFitTime` opisują stronę KS, przy czym
ostatni używa fitu PM. `KLRecTime` używa niezależnej rekonstrukcji 6γ,
`KLLorTime` pędu φ minus boost KS, a `KLTriangleSixTime` wyniku triangle 6γ.
`KSCombinedFitTime` i `KLCombinedFitTime` korzystają z wyniku wspólnego
fitu 3π⁰ i jego IP. `deltaTimeRec`, `deltaTimeBoostLor` i
`deltaTimeCombinedFit` (z sufiksami `CM`/`LAB`) oznaczają KL minus KS.
Czasy mają jednostki τS, a nieudane lub niewykonane wyniki wynoszą `-999`.
W MC czasy `KaonKSTimeCMMC` i `KaonKLTimeCMMC` są dostępne dla
sklasyfikowanego `mctruth == 4`.

`BeforePreselection` poprzedza filtr MC i tag; `BeforeTagCuts` poprzedza
cięcia KS. `BeforeSignalCuts` jest zapisywany tylko w trybie pełnej selekcji
i obejmuje zdarzenia po tagu, również te bez preselekcji lub rozwiązania
6γ. `EventCounts` zlicza osobno `tagPreselection`, `tagCandidate`, `tagCut/*`,
`tagCuts`, `signalPreselection`, `signalCandidate`, `signalCut/*` i
`selected`; liczniki cięć odnoszą się do kolejnych prefiksów. W trybie
tagowym cięcia sygnału nie są wykonywane i nie są tam zliczane: ich
wydajność można badać offline na `h1`.
