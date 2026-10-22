BUILD_DIR = build
CMAKE = cmake
GENERATOR = Ninja
CONFIG = Release
CXX_COMPILER = clang++
PYTHON = d:/uni/ai/.venv/Scripts/python.exe
TEX_DIR = ../polynomials/tex

ifeq ($(OS),Windows_NT)
	EXE = .exe
else
	EXE =
endif

.PHONY: all configure build demo test bench plots clean rebuild help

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
	$(BUILD_DIR)/bench_poly$(EXE) > bench/results/bench_poly.csv
	$(PYTHON) -I bench/reference_bench.py > bench/results/reference.csv
	$(BUILD_DIR)/bench_poly$(EXE) > bench/results/bench_poly_run2.csv
	$(PYTHON) -I bench/reference_bench.py > bench/results/reference_run2.csv

plots:
	$(PYTHON) -I bench/plot.py bench/results $(TEX_DIR)

clean:
	$(CMAKE) -E rm -rf $(BUILD_DIR)

rebuild: clean build

help:
	@echo make build  - configure and build (clang++, C++23, Release)
	@echo make test   - run unit tests (doctest)
	@echo make demo   - run the demonstration program
	@echo make bench  - run benchmarks, write CSV to bench/results
	@echo make plots  - draw figures and tables for the coursework text
