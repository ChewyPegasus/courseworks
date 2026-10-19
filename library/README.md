# algebra — обобщённая библиотека алгебраических структур на C++20/23

Единая библиотека, объединяющая и развивающая код курсовых проектов:

| Модуль | Откуда | Что содержит |
|---|---|---|
| `core` | новый | категории алгебр (`ring_tag` … `field_tag`), `algebra_traits<T>`, иерархия концептов групп и колец, вывод (`std::format`, `operator<<`) |
| `groups` | курсовой проект «Обобщённые классы математических структур» | `Permutation<N>` (S_n), адаптеры `AdditiveGroupOf<R>`, `UnitGroup<F>` (Z_n и Z_p^* выводятся из колец), порядок элемента, подгруппы, центр, коммутант, таблица Кэли |
| `rings` | курсовая работа «Обобщённая реализация алгоритмов для различных евклидовых колец» | `Integer`, `Rational` (Boost.Multiprecision), `Zmod<N>`, `GFp<P>`, поле частных `Fraction<D>`, обобщённый алгоритм Евклида, тест Миллера–Рабина, ρ-метод Полларда |
| `poly` | курсовая работа «Разработка обобщённой библиотеки многочленов для компьютерной алгебры на основе С++20/23» | плотные `UPoly<R>` (Карацуба, деление, псевдоделение, НОД, бесквадратное разложение, факторизация над GF(p), результант), разреженные `Polynomial<R, Order, Monomial>` (мономиальные порядки, три алгоритма умножения, деление по Коксу, подстановка, производные, парсер); концепты `PolynomialType`, `PolynomialOverField`; обобщённые S-многочлены, редукция, критерий Бухбергера |
| `validation` | оба проекта | проверка аксиом групп и колец с контрпримерами |

## Производительность

Приёмы специализированных систем встроены в обобщённую архитектуру:

- `Integer` — гибридное целое (малые значения в машинном слове, большие — в `cpp_int`), `Rational = Fraction<Integer>` с арифметикой Хенричи;
- `Accumulator<R>` / `RawArithmetic<R>` — отложенная редукция сумм произведений (GF(p): один остаток на коэффициент; малые целые: `__int128`);
- `PackedMonomial<N, O, B>` — показатели в полях машинного слова с раскладкой под порядок и защитными битами;
- умножение: куча с цепочками (Monagan–Pearce) и блочный плотный массив, выбор по плотности; для `UPoly` над Z_n — школьный / Карацуба / NTT по длине;
- деление и редукция на геобакетах.

Тест Фейтмана `(1+x+y+z+t)^n * ((1+x+y+z+t)^n + 1)`, n = 12, один поток (подробности — `bench/results`, глава 4 курсовой):

| | GF(p) | Z |
|---|---|---|
| первая версия | 676 мс | 696 мс |
| текущая версия (`PackedMonomial`) | 3,1 мс | 5,2 мс |
| FLINT 3 (python-flint 0.9) | 1,7 мс | 1,9 мс |
| SymPy 1.14 | 811 мс | 682 мс |

На разреженных данных (6 переменных) скорость на уровне FLINT; при n = 20 разрыв с FLINT 1,6 (GF(p)) и 2,2 раза (Z).

## Сборка

Нужны CMake ≥ 3.20, Ninja и компилятор с C++23 (проверено: clang 22 + MSVC STL на Windows).
Boost.Multiprecision, Boost.Config и doctest скачиваются автоматически (FetchContent).

```bash
make build   # cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release
make test    # модульные тесты
make demo    # демонстрация
make bench   # замеры -> bench/results/*.csv (нужен Python с sympy и python-flint)
make plots   # графики и таблицы для текста курсовой
```

## Пример

```cpp
#include "algebra/algebra.hpp"
using namespace algebra;

PolynomialRing<Rational, Lex> R{"x", "y"};
auto [x, y] = R.vars<2>();
auto [q, r] = divide(R("x^2*y + x*y^2 + y^2"), {x*y - 1, y*y - 1});
std::println("{}", R.to_string(r));          // x + y + 1
```

## Структура

```text
include/algebra/
  core/        traits.hpp concepts.hpp results.hpp format.hpp
  groups/      permutation.hpp adapters.hpp group_algorithms.hpp
  rings/       integer.hpp modular.hpp fraction.hpp gcd.hpp integer_algorithms.hpp
  poly/        univariate.hpp univariate_algorithms.hpp monomial.hpp order.hpp concepts.hpp
               polynomial.hpp division.hpp s_polynomial.hpp operations.hpp ring.hpp random.hpp
  validation/  validators.hpp
tests/         модульные тесты (doctest)
examples/      demo.cpp
bench/         bench_poly.cpp, sympy_bench.py, plot.py, results/
```
