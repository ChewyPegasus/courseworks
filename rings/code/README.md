# Euclidean Rings in C++20

Проект содержит учебную реализацию алгебраических структур и алгоритма Евклида на языке C++20.

## Структура проекта

```text
code/
|-- CMakeLists.txt
|-- Makefile
|-- README.md
|-- include/
|   |-- concepts/
|   |   `-- euclidean_concepts.hpp
|   |-- core/
|   |   `-- division_result.hpp
|   |-- rings/
|   |   |-- integer.hpp
|   |   |-- gfp.hpp
|   |   `-- polynomial.hpp
|   |-- algorithms/
|   |   |-- gcd.hpp
|   |   `-- extended_gcd.hpp
|   `-- validation/
|       `-- validation.hpp
|-- src/
|   `-- main.cpp
|-- examples/
|   `-- demo.cpp
|-- tests/
|   `-- basic_tests.cpp
`-- build/
```

## Требования

Для сборки нужны:

- компилятор с поддержкой C++20;
- CMake версии 3.16 или выше;
- make или mingw32-make.

## Сборка на Windows

### Вариант 1. MinGW / MSYS2

В терминале из папки `code`:

```bash
make configure
```

```bash
make build
```

Запуск основной программы:

```bash
make run
```

Запуск демонстрационного примера:

```bash
make demo
```

Запуск тестов:

```bash
make test
```

Очистка:

```bash
make clean
```

### Вариант 2. Если используется mingw32-make

Вместо `make` можно запускать:

```bash
mingw32-make build
mingw32-make run
mingw32-make test
```

## Ручная сборка через CMake

```bash
cmake -S . -B build
cmake --build build
```

После этого исполняемые файлы появятся в папке `build`.

## Назначение целей

- `main` — основной исполняемый файл проекта;
- `demo` — демонстрационный пример;
- `basic_tests` — базовые тесты без внешнего тестового фреймворка.