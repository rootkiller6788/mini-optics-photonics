CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -I include
LDFLAGS = -lm
LEAN = lake

SRC = $(wildcard src/*.c)
OBJ = $(SRC:.c=.o)
TEST_SRC = tests/test_fiber.c
TEST_BIN = tests/test_fiber
EXAMPLE_SRC = $(wildcard examples/*.c)
EXAMPLE_BIN = $(EXAMPLE_SRC:.c=)

.PHONY: all clean test examples lean-test julia-test

all: test

test: $(TEST_BIN)
	$(TEST_BIN)

$(TEST_BIN): $(TEST_SRC) $(SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(SRC) $(LDFLAGS) -o $(TEST_BIN)

examples: $(EXAMPLE_BIN)

examples/%: examples/%.c $(SRC)
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

lean-test:
	@echo "=== Lean 4 Formalization ==="
	@if [ -f src/FiberOptics.lean ]; then lake build FiberOptics; else echo "Lean 4 not available - skipping"; fi

julia-test:
	julia tests/runtests.jl

run-examples: examples
	@for ex in $(EXAMPLE_BIN); do echo "Running $$ex..."; $$ex; echo "---"; done

bench:
	$(CC) $(CFLAGS) benches/bench_fiber.c $(SRC) $(LDFLAGS) -o benches/bench_fiber
	benches/bench_fiber

clean:
	rm -f src/*.o
	rm -f $(TEST_BIN)
	rm -f $(EXAMPLE_BIN)
	rm -f build/*.a
	rm -f benches/bench_fiber

init:
	mkdir -p build

audit-lines:
	@echo "include/ + src/ C source lines:"
	@find . -path "./include/*.h" -o -path "./src/*.c" | xargs cat | wc -l

audit-filler:
	@echo "=== Filler Pattern Scan ==="
	@grep -rn "_fn[0-9]" --include="*.c" --include="*.h" . || echo "  _fn[0-9]: CLEAN"
	@grep -rn "_aux[0-9]" --include="*.c" --include="*.h" . || echo "  _aux[0-9]: CLEAN"
	@grep -rn "_ext[0-9][^a-z]" --include="*.c" --include="*.h" . || echo "  _ext[0-9]: CLEAN"
	@grep -rn "algorithm variant" --include="*.c" . || echo "  algorithm variant: CLEAN"
	@grep -rn "auxiliary function" --include="*.c" . || echo "  auxiliary function: CLEAN"
	@grep -rn "extension point" --include="*.c" . || echo "  extension point: CLEAN"
	@grep -rn "TODO\|FIXME\|stub\|placeholder" --include="*.c" --include="*.h" . || echo "  TODO/FIXME/stub: CLEAN"