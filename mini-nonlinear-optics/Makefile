# Makefile for mini-nonlinear-optics
CC = gcc
CFLAGS = -Wall -O2 -std=c11 -Iinclude -Wno-unused-parameter
LDFLAGS = -lm

SRC = src/nlo_defs.c src/nlo_chi2.c src/nlo_chi3.c src/nlo_nlse.c       src/nlo_phase.c src/nlo_materials.c src/nlo_utils.c
OBJ = $(SRC:.c=.o)
TEST_BIN = test_nlo

.PHONY: all clean test examples count

all: test examples

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJ) tests/test_all.c
	$(CC) $(CFLAGS) tests/test_all.c $(OBJ) -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

examples/example_shg: $(OBJ) examples/example_shg.c
	$(CC) $(CFLAGS) examples/example_shg.c $(OBJ) -o $@ $(LDFLAGS)

examples/example_soliton: $(OBJ) examples/example_soliton.c
	$(CC) $(CFLAGS) examples/example_soliton.c $(OBJ) -o $@ $(LDFLAGS)

examples/example_fwm: $(OBJ) examples/example_fwm.c
	$(CC) $(CFLAGS) examples/example_fwm.c $(OBJ) -o $@ $(LDFLAGS)

examples: examples/example_shg examples/example_soliton examples/example_fwm

count:
	@echo "=== include/ lines ==="
	@cat include/*.h | wc -l
	@echo "=== src/*.c lines ==="
	@cat src/*.c | wc -l
	@echo "=== Total include+src ==="
	@cat include/*.h src/*.c | wc -l

clean:
	rm -f src/*.o $(TEST_BIN) examples/example_shg examples/example_soliton examples/example_fwm
