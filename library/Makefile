BUILD_DIR = build
CMAKE = cmake
GENERATOR = Ninja
CONFIG = Release
CXX_COMPILER = clang++
PYTHON = d:/uni/ai/.venv/Scripts/python.exe
TEX_DIR = ../diploma/tex
POWER = $(PYTHON) -I bench/check_power.py

ifeq ($(OS),Windows_NT)
	EXE = .exe
else
	EXE =
endif

.PHONY: all configure build demo test bench bench-gb plots clean rebuild help

all: build

configure:
	$(CMAKE) -S . -B $(BUILD_DIR) -G "$(GENERATOR)" -DCMAKE_CXX_COMPILER=$(CXX_COMPILER) -DCMAKE_BUILD_TYPE=$(CONFIG)

build: configure
	$(CMAKE) --build $(BUILD_DIR)

demo: build
	$(BUILD_DIR)/demo$(EXE)

test: build
	$(BUILD_DIR)/tests$(EXE)

bench: build
	$(POWER)
	$(BUILD_DIR)/bench_poly$(EXE) > bench/results/bench_poly.csv
	$(POWER)
	$(PYTHON) -I bench/reference_bench.py > bench/results/reference.csv
	$(POWER)
	$(BUILD_DIR)/bench_poly$(EXE) > bench/results/bench_poly_run2.csv
	$(POWER)
	$(PYTHON) -I bench/reference_bench.py > bench/results/reference_run2.csv

bench-gb: build
	$(POWER)
	$(BUILD_DIR)/bench_groebner$(EXE) > bench/results/bench_groebner.csv
	$(POWER)
	$(PYTHON) -I bench/reference_groebner.py > bench/results/reference_groebner.csv
	$(POWER)
	$(BUILD_DIR)/bench_groebner$(EXE) > bench/results/bench_groebner_run2.csv
	$(POWER)
	$(PYTHON) -I bench/reference_groebner.py > bench/results/reference_groebner_run2.csv

plots:
	$(PYTHON) -I bench/plot.py bench/results $(TEX_DIR)
	$(PYTHON) -I bench/plot_groebner.py bench/results $(TEX_DIR)

clean:
	$(CMAKE) -E rm -rf $(BUILD_DIR)

rebuild: clean build

help:
	@echo make build  - configure and build (clang++, C++23, Release)
	@echo make test   - run unit tests (doctest)
	@echo make demo   - run the demonstration program
	@echo make bench    - polynomial arithmetic benchmarks, CSV in bench/results
	@echo make bench-gb - Groebner basis benchmarks and SymPy/FLINT references
	@echo make plots    - figures and tables for the diploma text
