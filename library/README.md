# algebra — обобщённая библиотека алгебраических структур на C++20/23

Единая библиотека, объединяющая и развивающая код курсовых проектов и дипломной работы:

| Модуль | Откуда | Что содержит |
|---|---|---|
| `core` | новый | категории алгебр (`ring_tag` … `field_tag`), `algebra_traits<T>`, иерархия концептов групп и колец, аккумуляторы сумм произведений, вывод |
| `groups` | курсовой проект «Обобщённые классы математических структур» | `Permutation<N>` (S_n), адаптеры `AdditiveGroupOf<R>`, `UnitGroup<F>`, порядок элемента, подгруппы, центр, коммутант, таблица Кэли |
| `rings` | курсовая работа «Обобщённая реализация алгоритмов для различных евклидовых колец» | `Integer`, `Rational` (Boost.Multiprecision), `Zmod<N>`, `GFp<P>`, `ModP` (GF(p) с модулем во время выполнения), поле частных `Fraction<D>`, тест Миллера–Рабина, ρ-метод Полларда |
| `poly` | курсовая работа «Разработка обобщённой библиотеки многочленов для компьютерной алгебры на основе С++20/23» | `UPoly<R>`, `Polynomial<R, Order, Monomial>`, мономиальные порядки, три представления мономов, алгоритмы умножения, деление, геобакеты, S-многочлены, редукция, парсер |
| `groebner` | дипломная работа «Разработка и исследование обобщённых алгоритмов построения базисов Грёбнера на основе С++20/23» | алгоритм Бухбергера (классический и с процедурами обновления: без критериев, критерии Бухбергера, Гебауэр–Мёллер, UpdateEx Агиевича; стратегии normal/sugar), F4, модулярный алгоритм над Q, редуцированные базисы, тестовые системы (cyclic, Katsura), приложения (принадлежность, исключение, решение систем, пересечение идеалов, радикал) |
| `validation` | оба проекта | проверка аксиом групп и колец с контрпримерами |

## Базисы Грёбнера

```cpp
#include "algebra/algebra.hpp"
using namespace algebra;

PolynomialRing<Rational, GrLex> R{"x", "y"};
auto F = R({"x^3 - 2*x*y", "x^2*y - 2*y^2 + x"});
auto G = buchberger<UpdateEx, SugarStrategy>(F);     // y^2 - 1/2*x; x*y; x^2
bool same = G == f4(F) && G == groebner_modular(F);   // true: all return the reduced basis

using P = Polynomial<GFp<32003>, GRevLex>;
GroebnerStats st;
auto C = buchberger<UpdateGebauerMoller>(cyclic<P>(6), &st);   // 45 elements
auto n = quotient_dimension(std::span<const P>(f4(cyclic<P>(5))), 5);   // 70 solutions
```

Политика обновления пар и стратегия выбора — типы, удовлетворяющие концептам `PairUpdate` и `PairStrategy`;
F4 и модулярный алгоритм работают над тем же концептом многочлена `PolynomialOverField`.

## Производительность

Приёмы специализированных систем встроены в обобщённую архитектуру: гибридные целые и дроби Хенричи,
суммы произведений в машинных словах с доказанной оценкой, упакованные мономы, куча с цепочками и плотный
массив по степеням (идеи FLINT реализованы заново, код не копировался), геобакеты, NTT на 62-битных простых,
машинная рекурсия Карацубы; F4 над GF(p) с 64-битным аккумулятором без делений; модулярный алгоритм над Q
(КТО, рациональная реконструкция). Результаты замеров — глава 5 дипломной работы (`bench/results`).

## Сборка

Нужны CMake ≥ 3.20, Ninja и компилятор с C++23 (проверено: clang 22 + MSVC STL на Windows).
Boost.Multiprecision, Boost.Config и doctest скачиваются автоматически (FetchContent).

```bash
make build      # cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release
make test       # модульные тесты
make demo       # демонстрация
make bench      # замеры арифметики -> bench/results/*.csv (нужен Python с sympy и python-flint)
make bench-gb   # замеры алгоритмов Грёбнера и эталоны SymPy/FLINT
make plots      # таблицы и рисунки для текста дипломной работы
```

## Структура

```text
include/algebra/
  core/        traits.hpp concepts.hpp results.hpp format.hpp accumulator.hpp
  groups/      permutation.hpp adapters.hpp group_algorithms.hpp
  rings/       integer.hpp modular.hpp prime_field.hpp fraction.hpp gcd.hpp integer_algorithms.hpp
  poly/        univariate.hpp univariate_algorithms.hpp ntt.hpp monomial.hpp packed_monomial.hpp order.hpp
               concepts.hpp polynomial.hpp geobucket.hpp division.hpp s_polynomial.hpp operations.hpp ring.hpp
  groebner/    basis.hpp buchberger.hpp f4.hpp modular.hpp systems.hpp applications.hpp
  validation/  validators.hpp
tests/         модульные тесты (doctest)
examples/      demo.cpp
bench/         bench_poly.cpp bench_groebner.cpp reference_bench.py reference_groebner.py plot.py plot_groebner.py results/
```
