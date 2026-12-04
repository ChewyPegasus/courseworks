BUILD_DIR = build
CMAKE = cmake
GENERATOR = Ninja
CONFIG = Release
CXX_COMPILER = clang++
PYTHON = d:/uni/ai/.venv/Scripts/python.exe
TEX_DIR = ../diploma/tex
# every benchmark stage runs on mains power only, with the system kept awake;
# an interrupted stage leaves <file>.part and never replaces a complete result
ONAC = $(PYTHON) -I bench/run_on_ac.py
RES = bench/results

ifeq ($(OS),Windows_NT)
	EXE = .exe
else
	EXE =
endif

.PHONY: all configure build demo test bench bench-gb bench-gb-1 bench-gb-ref-1 bench-gb-2 bench-gb-ref-2 plots clean rebuild help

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
	$(ONAC) $(RES)/bench_poly.csv $(BUILD_DIR)/bench_poly$(EXE)
	$(ONAC) $(RES)/reference.csv $(PYTHON) -I bench/reference_bench.py
	$(ONAC) $(RES)/bench_poly_run2.csv $(BUILD_DIR)/bench_poly$(EXE)
	$(ONAC) $(RES)/reference_run2.csv $(PYTHON) -I bench/reference_bench.py

# the four stages of bench-gb can be repeated separately (e.g. after an interruption)
bench-gb: bench-gb-1 bench-gb-ref-1 bench-gb-2 bench-gb-ref-2

bench-gb-1: build
	$(ONAC) $(RES)/bench_groebner.csv $(BUILD_DIR)/bench_groebner$(EXE)

bench-gb-ref-1:
	$(ONAC) $(RES)/reference_groebner.csv $(PYTHON) -I bench/reference_groebner.py

bench-gb-2: build
	$(ONAC) $(RES)/bench_groebner_run2.csv $(BUILD_DIR)/bench_groebner$(EXE)

bench-gb-ref-2:
	$(ONAC) $(RES)/reference_groebner_run2.csv $(PYTHON) -I bench/reference_groebner.py

plots:
	$(PYTHON) -I bench/plot.py bench/results $(TEX_DIR)
	$(PYTHON) -I bench/plot_groebner.py bench/results $(TEX_DIR)

clean:
	$(CMAKE) -E rm -rf $(BUILD_DIR)

rebuild: clean build

help:
	$(info make build    - configure and build (clang++, C++23, Release))
	$(info make test     - run unit tests (doctest))
	$(info make demo     - run the demonstration program)
	$(info make bench    - polynomial arithmetic benchmarks, CSV in bench/results)
	$(info make bench-gb - Groebner basis benchmarks and SymPy/FLINT references)
	$(info make plots    - figures and tables for the diploma text)
	$(info make clean    - remove the build directory)
	$(info make rebuild  - clean and build again)
	@:
