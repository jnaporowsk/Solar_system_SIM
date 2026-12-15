# Symulacja Układu Słonecznego – problem N-ciał

Projekt zaliczeniowy z przedmiotu **Nowoczesny C++**.
Program symuluje ruch Słońca i ośmiu planet pod wpływem grawitacji Newtona i porównuje cztery metody całkowania numerycznego.

![Animacja ruchu planet – metoda RK4](docs/animation_rk4.gif)

## Co robi program

- wczytuje ciała niebieskie (masa, położenie, prędkość) z pliku `data/solar_system.csv`,
- przenosi układ do układu środka masy, tak żeby całkowity pęd był równy zero,
- symuluje 12 lat ruchu (jeden obieg Jowisza) z krokiem 0,25 dnia,
- robi to czterema metodami: **jawny Euler**, **półjawny (symplektyczny) Euler**, **Velocity Verlet**, **Runge-Kutta 4**,
- dla każdej metody wypisuje błąd energii i czas obliczeń,
- zapisuje trajektorie, przebieg energii i stan końcowy do plików CSV,
- skrypty w Pythonie rysują orbity, wykres zachowania energii i animację ruchu planet.

## Wymagania

- CMake ≥ 3.20,
- kompilator z obsługą C++23: GCC ≥ 13 (np. z MSYS2), MSVC z Visual Studio 2022 17.7+ albo Clang ≥ 19,
- Ninja (z MSYS2: pakiet `mingw-w64-ucrt-x86_64-ninja`),
- do wykresów: Python 3 i `pip install matplotlib`.

## Kompilacja i uruchomienie

Wszystkie polecenia uruchamiaj z katalogu głównego projektu (PowerShell):

```
cmake -S . -B build -G Ninja
cmake --build build

.\build\nbody_tests.exe          # testy jednostkowe (albo: ctest --test-dir build)
.\build\nbody_sim.exe            # wszystkie cztery metody
.\build\nbody_sim.exe rk4        # tylko wybrana: euler, symplectic-euler, verlet, rk4
python scripts\plot.py           # wykresy -> output\*.png
python scripts\animate.py        # animacja -> output\animation_rk4.gif (ok. 1 minuta)
```

Animację można zrobić dla dowolnej metody, np. `python scripts\animate.py output\euler`.

Domyślnie budowana jest wersja `Release`, bo jest kilkanaście razy szybsza od `Debug`.

Wyniki trafiają do `output/<metoda>/`:
- `trajectory.csv`: położenia wszystkich ciał co 5 dni (`time_days, body, x_au, y_au, z_au`),
- `energy.csv`: energia kinetyczna, potencjalna, całkowita i jej błąd względny,
- `final_state.csv`: stan końcowy w formacie wejściowym.

Plik `data/solar_system.csv` tworzy skrypt `scripts/generate_solar_system.py`. Każda planeta stoi w peryhelium swojej orbity (elementy orbitalne JPL, epoka J2000), a prędkość wynika z równania vis-viva. Planety nie są więc na swoich prawdziwych pozycjach z konkretnej daty, ale ich orbity są realistyczne.

## Model fizyczny i metody numeryczne

Przyspieszenie ciała *i* to suma przyciągania wszystkich pozostałych ciał:

  **a**ᵢ = Σⱼ G·mⱼ·(**r**ⱼ − **r**ᵢ) / |**r**ⱼ − **r**ᵢ|³

Każda para ciał jest liczona tylko raz, bo siła działająca na drugie ciało wynika z III zasady dynamiki.

| metoda | rząd | symplektyczna | obliczenia sił na krok |
|---|---|---|---|
| Euler jawny | 1 | nie | 1 |
| Euler półjawny | 1 | tak | 1 |
| Velocity Verlet | 2 | tak | 2 |
| Runge-Kutta 4 | 4 | nie | 4 |

## Wyniki

Układ Słoneczny, krok 0,25 dnia, 12 lat (17 532 kroki):

| metoda | maks. względny błąd energii |
|---|---|
| euler | 1,6·10⁻² |
| symplectic-euler | 2,5·10⁻⁵ |
| verlet | 1,8·10⁻⁷ |
| rk4 | 1,0·10⁻¹⁰ |

![Błąd energii dla czterech metod](docs/energy.png)

Wnioski:
1. **Jawny Euler** nie nadaje się do orbit. Energia stale rośnie, a planety oddalają się od Słońca po spirali (wykresy niżej).
2. **Metody symplektyczne** (półjawny Euler, Verlet) mają błąd energii, który oscyluje, ale nie narasta. Półjawny Euler różni się od jawnego tylko kolejnością dwóch linijek kodu.
3. **RK4** jest najdokładniejszy na tym odcinku czasu, ale jego błąd powoli rośnie, bo metoda nie jest symplektyczna. Każdy krok kosztuje 4 obliczenia sił.
4. Rząd metody widać w testach: przy dwukrotnie mniejszym kroku błąd Verleta maleje około 4 razy. Na orbicie eliptycznej to dokładnie 2², a na idealnie kołowej nawet 16 razy, bo wyraz rzędu dt² się zeruje.

Orbity po 12 latach, metoda RK4 i jawny Euler:

![Orbity przy metodzie RK4](docs/trajectories_rk4.png)
![Orbity przy jawnej metodzie Eulera](docs/trajectories_euler.png)

## Struktura projektu

```
CMakeLists.txt             biblioteka nbody_core + program nbody_sim + testy nbody_tests
src/
  vector3d.hpp/.cpp        wektor 3D: operatory constexpr, dot, cross, norm
  body.hpp, constants.hpp  ciało niebieskie, stałe fizyczne
  physics.hpp/.cpp         przyspieszenia, energia, pęd, środek masy
  integrators.hpp/.cpp     koncept Integrator, 4 metody, std::variant do wyboru po nazwie
  simulation.hpp/.cpp      pętla symulacji (szablon ograniczony konceptem), zapis stanu i energii
  parsing.hpp              parseNumber<T>: tekst -> liczba, błędy przez std::expected
  csv_io.hpp/.cpp          odczyt i zapis plików CSV
  main.cpp                 wczytanie danych, symulacja wszystkimi metodami, zapis wyników
tests/tests.cpp            50 sprawdzeń + static_assert, bez zewnętrznych bibliotek
data/solar_system.csv      dane wejściowe
scripts/                   generator danych, wykresy (plot.py) i animacja (animate.py)
docs/                      obrazki i animacja używane w tym pliku
```

## Elementy nowoczesnego C++ w projekcie

| element | gdzie |
|---|---|
| **koncepty** (`concept`, `requires`), szablony ograniczone konceptem | `integrators.hpp` (`Integrator`), `simulation.hpp`, `parsing.hpp` |
| **`std::variant` + `std::visit`**, polimorfizm bez dziedziczenia | `AnyIntegrator` w `integrators.hpp/.cpp`, `simulation.cpp` |
| **`std::expected`** i operacje monadyczne `transform_error`, `and_then` (C++23) | `parsing.hpp`, `csv_io.cpp`, `main.cpp` |
| **ranges**: `views::transform`, `views::zip`, `views::split`, `ranges::fold_left`, `ranges::max` z projekcją, `ranges::find` z projekcją na składową | `physics.cpp`, `integrators.cpp`, `csv_io.cpp`, `simulation.cpp` |
| **`std::span`** jako parametr tylko do odczytu | `physics.hpp`, `csv_io.hpp` |
| **`constexpr`** operatory i `static_assert` sprawdzane podczas kompilacji | `vector3d.hpp`, `integrators.hpp`, `tests.cpp` |
| domyślny `operator==` (C++20) | `vector3d.hpp` |
| `if constexpr`, structured bindings, `std::string_view` | `parsing.hpp`, `csv_io.cpp`, `integrators.cpp` |
| `std::format`, `std::filesystem`, `std::chrono`, `std::source_location` | `main.cpp`, `csv_io.cpp`, `simulation.hpp`, `tests.cpp` |

## Możliwe rozszerzenia

- analiza orbit: okresy obiegu z symulacji porównane z III prawem Keplera,
- scenariusze typu „co jeśli”, np. przelot obcej gwiazdy przez Układ Słoneczny,
- opcje wiersza poleceń (długość symulacji, krok czasowy, plik wejściowy),
- algorytm Barnesa-Huta (O(N log N) zamiast O(N²)) dla tysięcy ciał.
