BUILD_DIR = build
CMAKE = cmake
GENERATOR = Ninja
CONFIG = Debug

ifeq ($(OS),Windows_NT)
	RUN_MAIN = $(BUILD_DIR)/main.exe
	RUN_DEMO = $(BUILD_DIR)/demo.exe
	RUN_TESTS = ctest --test-dir $(BUILD_DIR) --output-on-failure
else
	RUN_MAIN = ./$(BUILD_DIR)/main
	RUN_DEMO = ./$(BUILD_DIR)/demo
	RUN_TESTS = ctest --test-dir $(BUILD_DIR) --output-on-failure
endif

.PHONY: all configure build run demo test clean rebuild help

all: build

configure:
	$(CMAKE) -S . -B $(BUILD_DIR) -G "$(GENERATOR)" -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DCMAKE_BUILD_TYPE=$(CONFIG)

build: configure
	$(CMAKE) --build $(BUILD_DIR)

run: build
	$(RUN_MAIN)

demo: build
	$(RUN_DEMO)

test: build
	$(RUN_TESTS)

clean:
	$(CMAKE) -E rm -rf $(BUILD_DIR)

rebuild: clean build

help:
	@echo Available targets:
	@echo   make configure - configure project with CMake
	@echo   make build     - build all targets
	@echo   make run       - build and run main executable
	@echo   make demo      - build and run demo executable
	@echo   make test      - run all tests with CTest
	@echo   make clean     - remove build directory
	@echo   make rebuild   - clean and build again