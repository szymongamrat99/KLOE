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

### Osobny sygnał KL→π⁺π⁻π⁰ po tagu KS→π⁺π⁻

W inkluzywnym `TAG_KS_PM` pary statusów `KLPMpi0Preselection`,
`KLPMpi0Candidate`, `KLPMpi0KaonFlight`, `KLPMpi0Missing` i
`KLPMpi0Triangle` dotyczą wyłącznie tego sygnału. Preselekcja zlicza dwa
naładowane wierzchołki i dwa neutralne klastry, ale nie blokuje obliczeń:
masa brakująca nie wymaga fotonów, a triangle nie wymaga kandydata KL ze
śladów. Żaden z tych etapów nie odrzuca tagu. Przy dostępnych zależnościach
brak dwóch klastrów daje triangle `FAILED`; brak zależności lub wyłączony
moduł daje `NOT_RUN`.
Liczniki to `signal/KLPMPi0/preselection` i `signal/KLPMPi0/candidate`.

`KLPMpi0ChargedIndices` zawiera indeksy wierzchołka i dwóch śladów liczone od
zera; `KLPMpi0ChargedPair`, `KLPMpi0Track1`, `KLPMpi0Track2` opisują
rekonstrukcję ze śladów. `KLPMpi0KaonFlight` ma format
`[px,py,pz,E,|p|,m,x,y,z,...]`, a `KLPMpi0Missing` to
`pKL - pπ+ - pπ-` w kolejności `[px,py,pz,E]` (MeV). Kwadrat masy
brakującej `KLPMpi0MissingMass2` zapisuje się bez obcinania wartości ujemnych
(MeV²); `KLPMpi0MissingMass = sign(m²) sqrt(abs(m²))` (MeV). Puste wektory
i skalar `-999` oznaczają brak udanego wyniku.

`KLPMpi0PhotonIndices` to indeksy od zera do `neutralCluList`;
`KLPMpi0PhotonClusterNumbers` to numery klastrów od 1. Czteropędy
`KLPMpi0TrianglePhoton1/2` są w kolejności `[px,py,pz,E]`,
`KLPMpi0TrianglePion` ma format `[px,py,pz,E,|p|,m,x,y,z,t]` (MeV, cm,
ns). `KLPMpi0TriangleResiduals`, `KLPMpi0TriangleResidualSum` (ns) i
`KLPMpi0TriangleVertexSpread` (cm) opisują wybraną parę. Wybór pary
minimalizuje rozrzut wierzchołków bez cięcia na masę π⁰. Założenia pędu i
możliwy bias wyboru wierzchołka naładowanego opisuje README; wymagają one
walidacji fizycznej.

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

`hasPM0 == 1` oznacza, że pierwotny KS lub KL z φ rozpada się dokładnie na
π⁺π⁻π⁰, bez innych bezpośrednich produktów rozpadu tego kaonu. Nie obejmuje
rozpadu zregenerowanego KS; produkty drugiego kaonu nie są ograniczane.
Flaga nie rozróżnia KS od KL: kombinacja `hasKsPM == 1 && hasPM0 == 1`
oznacza pierwotne KS→π⁺π⁻ i KL→π⁺π⁻π⁰. Dla danych lub wyłączonej
klasyfikacji MC `hasPM0` wynosi 0. Jest to adnotacja MC, nie decyzja o tagu.
W `EventCounts` kategoria `hasPM0` zlicza zdarzenia MC z tą flagą na danym
etapie; nie zastępuje indywidualnych wpisów w `h1`.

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

## Inkluzywny tag KS→π⁺π⁻ z rekonstrukcjami KL

Menu **4** uruchamia jeden potok KS-tag. Używa `TAG_KS_PM` i
`DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG`; sygnał nie ma osobnego trybu wyboru,
który zmieniałby zawartość próbki. Po przejściu KS tagu zawsze uruchamiane
są niezależne pipeline’y KL→π⁺π⁻ i KL→3π⁰. Niepowodzenie ich preselekcji,
kandydata ani fitu nie odrzuca zdarzenia z `h1`. Można więc badać cięcia
sygnałowe offline na gałęziach i statusach. `signalOnly` i smearing są
odrzucane przez ten inkluzywny producent, aby nie zmniejszyć próbki tagowej.

Wspólne statusy tagu to `neutralClusters`, `chargedInputs`,
`tagPreselection`, `tagCuts` oraz etapy KS: `KSCandidate`, `KSBoost`,
`KSIP`, `KSQmiss`, `KSPMFit` i `KSPMFitPulls`. Każdy etap ma gałęzie
`Status` i `Error`. Preselekcja tagu wymaga co najmniej jednego wierzchołka
`chargedVtxList`; rekonstrukcja KS wybiera wierzchołek najbliższy IP.
`BeforePreselection` i `BeforeTagCuts` są opcjonalnymi snapshotami. Nie ma
`BeforeSignalCuts`, bo sygnałowe cięcia nie są wykonywane w tym producencie.

Pipeline KL→π⁺π⁻ zapisuje `KLPMPreselection`, `KLPMCandidate`,
`KLPMBoost`, `KLPMIP`, `KLPMQmiss`, `KLPMFit`, `KLPMFitPulls` oraz
statusy czasów `KLPMRecTime`, `KLPMBoostTime`, `KLPMFitTime`. Zachowano też
aliasy części gałęzi bez sufiksu `PM`, np. `KLCandidate`, `KLPMFit`,
`KchrecKL`, `KchrecKLPM`, `vtakenKL` i `vtakenKLPM`. Preselekcja wymaga co
najmniej dwóch wierzchołków naładowanych; kandydat KL wybierany jest z
pozostałych po wyłączeniu wierzchołka KS. `KchrecKLPM` to pęd kandydata
naładowanego KL, a statusy jego etapów nie są wymaganiami tagu.

Przy `chargedKinFit` po znalezieniu KL wykonywany jest również łączony fit
PMDouble, niezależnie od wyniku osobnych fitów PM. `PMDoubleFitStatus/Error`
opisuje jego wynik; przy błędzie wektory są puste, a `Chi2PMDoubleKinFit`
wynosi -999. Wyniki to `ParamPMDouble`, `ErrorsPMDouble`,
`ParamPMDoubleFit`, `ErrorsPMDoubleFit`, `trk{1,2}PMDoubleFit{KS,KL}`,
`KchrecPMDoubleFit{KS,KL}`, `KchboostPMDoubleFit{KS,KL}`, `ipPMDoubleFit`
i `phiMomPMDoubleFit`. Wektory parametrów mają kolejno: wierzchołek KL
(0–2), pędy śladów KS (3–8), KL (9–14), czteropęd φ (15–18)
i wierzchołek Bhabha (19–21). Wierzchołek KS nie jest parametrem fitu;
jego zmierzona pozycja służy wyłącznie do wyjściowego położenia i czasu KS.
Sześć ograniczeń narzuca obie masy kaonów oraz zachowanie czteropędu;
pozycje wierzchołków KL i Bhabha nie są nimi ograniczone.
`pullsPMDoubleFit` przy `savePulls` ma dla tych nieograniczonych pozycji
wartość -999. `PMDoubleFitPullsStatus/Error` dotyczy pozostałych pulli;
inne niezdefiniowane pulle również mają wartość -999 i status `ERROR`.
`KSPMDoubleFitTime`, `KLPMDoubleFitTime` i `deltaTimePMDoubleFit` używają
wspólnego IP oraz pędów boost z fitu, w jednostkach τS. Fit oraz założenia
o niepewnościach i IP wymagają walidacji fizycznej.

Pipeline KL→3π⁰ zapisuje `KL3Pi0Preselection` i etapy neutralne:
`neutralPreselection`, `neutralSixGamma`, `neutralFourGammaFit`,
`neutralSixGammaWithFourTaken`, `triangleSelected`, `triangleAll`,
`triangleSix`, `trianglePMFit`, `signalFit`, `threePi0Fit`, `omegaFit`,
`neutralFit`, ich statusy pulli, dopasowania truth oraz parowania
`pair...`. Preselekcja neutralna wymaga co najmniej sześciu nieprzypisanych
klastrów. `g6takenSix` zawiera jednobazowe numery klastrów;
`triangleSixIndices` i `g6takenSixFourTaken` indeksują `neutralCluList`
od zera. Triangle 6γ używa dokładnie szóstki z niezależnej rekonstrukcji
6γ. Nieudane fity mają status błędu i nie powinny być interpretowane jako
wyniki; wartości liczbowe są nieważne przy statusie innym niż `PASSED`.
Pominięte, nieaktywne etapy mogą mieć `NOT_RUN`.

`EventCounts` zawiera nieważone liczniki według pliku i kategorii. Etapy
obejmują `input`, `afterSignalOnly`, `tagPreselection`, `tagCandidate`,
kolejne `tagCut/<cutId>`, `tagCuts`, a osobno dla każdego pipeline’u
`signal/<name>/preselection` i `signal/<name>/candidate`, oraz `selected`.
Nie ma liczników `signalCut/*`, bo sygnałowe cięcia nie są stosowane.
Licznik cięcia tagu oznacza przejście całego prefiksu cięć, nie niezależną
wydajność pojedynczego cięcia. `h1` zawiera wszystkie zdarzenia po cięciach
tagu; `selected` jest w tym flow równoważne przejściu tagu.

`KSRecTime`, `KSBoostTime`, `KSFitTime` i analogiczne gałęzie KL warunkują
użycie czasów `LAB`/`CM`; nieudane lub niedostępne czasy mają wartość
`-999`. `deltaTimeRec`, `deltaTimeBoost`, `deltaTimeFit` (oraz jawne aliasy
`deltaTimePMRec`, `deltaTimePMBoost`, `deltaTimePMFit`) opisują KL→π⁺π⁻.
`deltaTime3Pi0Rec`, `deltaTimeBoostLor` i `deltaTimeCombinedFit` opisują
odpowiednie warianty KL→3π⁰. Gałęzie mają sufiksy `CM`/`LAB`, oznaczają KL
minus KS i są wyrażone w τS. Warianty PM używają `ipKS` dla rec/boost oraz
`ipPMFitKS` dla fit/fit. Neutralne alternatywy mają osobne czasy
`KL3Pi0...`. `Kchmc`/`Knemc`, flagi truth i `photonMC*` są
adnotacjami MC; dla DATA zachowane są wyjściowe gałęzie z pustymi lub
zerowymi wartościami, bez odczytu wejściowych gałęzi MC.

Aby dodać kolejny kanał KL, zaimplementuj `KsTagSignalPipeline` w osobnym
module i zarejestruj go w koordynatorze. Pipeline dostaje kopię wejść
naładowanych, więc modyfikacje jednego kanału nie powinny wpływać na
pozostałe.

## SIGNAL_FULL: nazwy etapów dla `output.requiredStatuses`

Wpis `X` na liście `output.requiredStatuses` oznacza warunek `XStatus == 1`
(`PASSED`). Warunek jest sprawdzany zaraz po fazie rekonstrukcji, w której
etap powstaje; zdarzenie, które go nie spełnia, jest od razu odrzucane (bez
dalszej rekonstrukcji i cięć) i nie trafia do `h1`. W `EventCounts` zostaje
`requiredStatus/X` (przeszło) oraz `requiredStatusFailed/X` (pierwszy
niespełniony etap). `signalPreselection` jest zawsze `PASSED` w tym miejscu.

| Grupa | Nazwy etapów |
|---|---|
| Preselekcja | `neutralPreselection`, `chargedInputs`, `chargedPreselection`, `signalPreselection`, `signalCuts` |
| Tor naładowany | `chargedCandidate`, `chargedClosest`, `chargedElectron`, `chargedMuon`, `chargedBoost`, `chargedElectronBoost`, `chargedMuonBoost`, `chargedIP`, `chargedQmiss`, `chargedPMFit` |
| Rekonstrukcja neutralna | `neutralSixGamma`, `neutralFourGammaFit`, `neutralFourGammaFitPulls`, `neutralSixGammaWithFourTaken` |
| Zgodność z MC truth | `neutralSixGammaTruthMatch`, `neutralFourGammaTruthMatch`, `neutralSixFourTakenTruthMatch` |
| Triangle | `triangleSelected`, `triangleAll`, `triangleSix`, `trianglePMFit` |
| Fity | `signalFit`, `threePi0Fit`, `omegaFit`, `neutralFit` oraz `<fit>Pulls` dla każdego z nich (osobny status pulli) |
| Parowanie | `pairSixPi0`, `pairSixFourTakenPi0`, `pairTriFitPi0`, `pairTriFitOmega`, `pairTrianglePi0`, `pairTriangleOmega`, `pairTriangleAllPi0`, `pairTriangleAllOmega`, `pairTriangleSixPi0`, `pairPMFitPi0`, `pairPMFitOmega`, `pairNeutralFitPi0`, `pairNeutralFitOmega`, `pairOmegaFitPi0`, `pairOmegaFitOmega`, `pairSignalFitPi0`, `pairSignalFitOmega`, `pairThreePi0FitPi0` |
| Czasy życia | `kaonTimes<wariant>`, wariant: `RecRec`, `BoostRec`, `RecLor`, `BoostLor`, `RecTriFit`, `BoostTriFit`, `SignalFit`, `MC` |
| Tylko MC | `classification`, `generated`, `generatedPhotons` |
| Czasy KL3π⁰ | `KL3Pi0Preselection`, `KL3Pi0RecTime`, `KL3Pi0LorTime`, `KL3Pi0TriangleTime`, `KSCombinedFitTime`, `KLCombinedFitTime` |

Etapy wyłączone w konfiguracji (np. `threePi0Fit`, `omegaFit`, `neutralFit`
przy wyłączonych modułach) mają status 0, więc wpisanie ich jako wymaganych
odrzuci wszystkie zdarzenia. Etapy tylko-MC nie nadają się do wymagania dla
danych.
