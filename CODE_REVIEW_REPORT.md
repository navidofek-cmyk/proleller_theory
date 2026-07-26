# Code Review Report

Projekt: `pannel_propeller`

Rozsah kontroly:
- C++ VLM solver
- geneticka optimalizace
- build konfigurace
- dokumentace
- staticky web

Puvodni report nize. Nasledne byly nalezy opraveny — viz sekce
"Stav oprav" na konci souboru.

## Shrnuti

Projekt je maly, prehledny a dobre citelny. Rozdeleni na geometrii, VLM solver, geneticky algoritmus a scenare dava smysl. Nejvetsi problem neni styl kodu, ale spolehlivost vysledku: solver misty tise maskuje numericky nebo fyzikalne podezrele stavy.

To znamena, ze program muze vyrobit presvedcivy report i v pripade, kdy by mel uzivatele varovat, ze vypocet neni validni.

## Overeni

`make` v adresari `solver/` prosel bez varovani.

Beh `./propvlm analyze` nebyl overen, protoze sandbox spadl na:

```text
bwrap: loopback: Failed RTM_NEWADDR: Operation not permitted
```

Nasledne spusteni mimo sandbox bylo preruseno.

## Kriticke nalezy

### 1. Linearni resic nema kontrolu singularity

Soubor: `solver/include/prop/vlm.hpp`

Funkce `solve_linear` dela Gaussovu eliminaci s pivotovanim, ale nekontroluje, jestli je pivot nulovy nebo skoro nulovy.

Dopad:
- u spatne podminene matice muze vzniknout `NaN` nebo `inf`
- nevalidni hodnoty mohou protect do tahu, momentu, ucinnosti, GA fitness i reportu
- vysledek muze vypadat jako platny vypocet, i kdyz numericky selhal

Doporuceni:
- pridat toleranci pivotu
- pri singularnim systemu vratit chybu nebo specialni stav
- v GA takovy navrh penalizovat nebo vyradit

### 2. Zaporny tah a moment se maskuji jako kladne hodnoty

Soubor: `solver/include/prop/vlm.hpp`

V `evaluate` je tento blok:

```cpp
if (T < 0) { T = -T; Q = -Q; }
res.Q = std::abs(Q);
```

Tim se ztraci informace, jestli vrtule opravdu produkuje tah, nebo je v brzdnem / windmilling rezimu.

Dopad:
- sweep pres advance ratio `J` muze byt fyzikalne zavadejici
- prechod pres nulovy tah se v reportu ztrati
- ucinnost muze byt interpretovana mimo realny propulzni rezim

Doporuceni:
- zachovat znamenka `T` a `Q`
- absolutni hodnoty pouzivat jen v prezentacni vrstve, pokud jsou opravdu potreba
- v reportu explicitne oznacit brzdny rezim

### 3. Vystupni soubory se zapisuji bez kontroly otevreni

Soubor: `solver/src/main.cpp`

Funkce `write_gamma_csv`, `write_geometry_csv`, `write_report` a dalsi vytvori `std::ofstream`, ale nekontroluji, jestli se soubor opravdu otevrel.

Dopad:
- pokud neexistuje adresar `out/`, program muze tise nezapsat vystupy
- pri behu z jineho working directory muze zapis selhat
- uzivatel muze dostat hlasku o uspesnem zapisu, i kdyz soubor nevznikl

Doporuceni:
- po otevreni souboru kontrolovat `if (!f)`
- centralizovat zapis vystupu do pomocne funkce
- pred behy vytvorit nebo overit adresar `out/`

## Stredni rizika

### 4. Sweep ignoruje zvoleny wake model

Soubor: `solver/src/main.cpp`

Funkce `compute_sweep` vola:

```cpp
solve_case(bl, 12, 2, op, cs.fl, WakeConfig{})
```

To vzdy pouzije defaultni prescribed wake. Pokud uzivatel spusti scenar s `free`, hlavni provozni bod se pocita relaxed wake modelem, ale sweep v reportu se pocita prescribed modelem.

Dopad:
- jeden report muze michat dva rozdilne fyzikalni modely
- grafy charakteristik nemusi odpovidat rezimu, ktery si uzivatel zvolil

Doporuceni:
- predat do `compute_sweep` aktualni `WakeConfig`
- nebo alespon pouzit `cs.wake`

### 5. Trim tahu/vykonu neoveruje dosazitelnost cile

Soubor: `solver/src/main.cpp`

V `run_design` a `run_thrust` se pitch trimuje binarnim hledanim v rozsahu priblizne `[-15 deg, +15 deg]`. Kod ale neoveruje, jestli cilovy tah nebo vykon v tomto rozsahu opravdu lezi.

Dopad:
- pokud cil neni dosazitelny, algoritmus vrati krajni hodnotu
- report muze pusobit jako uspesne natrimovany navrh, i kdyz cil nebyl realne bracketovany

Doporuceni:
- pred binarnim hledanim spocitat hodnoty na obou krajich
- overit, ze cil lezi mezi nimi
- pri selhani vratit jasnou chybu nebo varovani

### 6. CLI parsovani tahu je prilis benevolentni

Soubor: `solver/src/main.cpp`

Parsovani pouziva `std::atof`:

```cpp
const double T_target = (argc > 2 && std::atof(argv[2]) > 0) ? std::atof(argv[2]) : 1200.0;
```

Prikaz jako:

```bash
./propvlm thrust abc
```

potichu pouzije default `1200 N`.

Dopad:
- uzivatel muze dostat vysledek pro jine zadani, nez zamyslel
- chyba vstupu neni videt

Doporuceni:
- pouzit `std::from_chars` nebo `std::strtod` s kontrolou konce retezce
- pri nevalidnim vstupu skoncit s chybovou hlaskou

## Nizsi rizika

### 7. `Result::dT_strip` je deklarovane, ale neplni se

Soubor: `solver/include/prop/vlm.hpp`

Pole `dT_strip` vypada jako zamyslene API pro rozlozeni tahu po polomeru, ale v `evaluate` se nenaplni.

Dopad:
- mrtve nebo nedokoncene API
- muze mast budouci pouziti `Result`

Doporuceni:
- pole bud naplnit, nebo odstranit

### 8. Build a vystupni artefakty jsou v repozitari

Priklady:
- `solver/propvlm`
- `solver/out/*`

Dopad:
- hure se rozlisuje zdrojovy kod od generovanych vystupu
- reporty mohou byt zastarale vuci aktualnimu kodu
- diffy v repozitari budou sumet vygenerovanymi daty

Doporuceni:
- zvazit `.gitignore` pro binarky a generovane vystupy
- pokud maji byt nektere vystupy referencni, oznacit je jako referencni data

## Doporucene priority oprav

1. Pridat numericke validace do `solve_linear`.
2. Prestavat maskovat znamenko tahu a momentu.
3. Kontrolovat otevreni a zapis vystupnich souboru.
4. Sjednotit wake model ve sweepu s aktualnim scenarem.
5. Pridat chyby pro nevalidni CLI vstupy.
6. Overovat dosazitelnost trimu pred binarnim hledanim.
7. Doplnit male regresni testy pro baseline a zname provozni body.

## Celkove hodnoceni

Projekt je dobry zaklad pro experimenty a vyklad VLM metody. Pro vaznejsi navrharske pouziti je potreba posilit validaci, zachovat fyzikalni znamenka a jasne odlisit platny vypocet od numerickeho selhani.

Hlavni riziko je, ze vystupy mohou pusobit presneji a robustneji, nez ve skutecnosti jsou.

---

## Stav oprav (aplikovano)

| # | Nalez | Stav | Co se udelalo |
|---|-------|------|---------------|
| 1 | `solve_linear` bez kontroly singularity | ✅ opraveno | pri `|pivot| < 1e-14` vraci NaN vektor → `isfinite` v GA navrh zahodi, misto tiche garbage |
| 2 | Maskovani znamenka tahu/momentu (`abs`) | ✅ opraveno | odstranen per-value `abs`; pevna konvence (osa +z = tah), overeno na baseline (T=+561 N, P=+20815 W, η=0.81). Brzdny/windmilling rezim ted zustava zaporny |
| 3 | Zapis souboru bez kontroly | ✅ opraveno | vsechny zapisy jdou pres `ofs()` (varuje pri selhani); `out/` se vytvori pri startu (`create_directories`) → funguje i z jineho adresare |
| 4 | Sweep ignoruje wake model | ✅ opraveno | `compute_sweep` pouziva `wake_cfg(cs, false)` (ctí `cs.wake`) |
| 5 | Trim neoveruje dosazitelnost cile | ✅ opraveno | pred bisekci se overi bracketing (`f_lo`, `f_hi`); pri nedosazitelnem cili varovani |
| 6 | CLI parsovani prilis benevolentni | ✅ opraveno | `std::strtod` s kontrolou celeho retezce; neplatny vstup → chyba + `return 1` (vyjimka: `free`) |
| 7 | `Result::dT_strip` nenaplnene | ✅ opraveno | naplnuje se v `evaluate` (tah po radialnich pruzich, vsechny listy) |
| 8 | Build/vystupni artefakty v repu | ⏳ N/A | projekt zatim neni git repo; `.gitignore` az pri inicializaci |

Overeni: `make` bez varovani (`-Wall -Wextra`), `analyze/design/thrust` bezi,
znamenka fyzikalni, CLI validace a `out/` odjinud otestovany.

Zbyva (nizsi priorita): validace proti mereni/benchmarku (nadale hlavni caveat),
Bezier alokace v teple ceste, cache indukcnich rychlosti, relaxovany uplav je
skalarni aproximace.
