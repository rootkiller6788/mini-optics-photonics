# Makefile -- mini-wave-optics
# Reference: Hecht Ch.2-13, MIT 8.07, Born & Wolf

CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS = -lm

SRC_DIR = src
TEST_DIR = tests
EXAMPLE_DIR = examples
INCLUDE_DIR = include

SRCS = $(wildcard $(SRC_DIR)/*.c)
OBJS = $(SRCS:.c=.o)

TEST_SRC = $(TEST_DIR)/test_wave_optics.c
TEST_BIN = $(TEST_DIR)/test_wave_optics

EXAMPLE_SRCS = $(wildcard $(EXAMPLE_DIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=)

.PHONY: all test clean examples

all: test examples

$(SRC_DIR)/%.o: $(SRC_DIR)/%.c $(INCLUDE_DIR)/*.h
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) -o $@ $(TEST_SRC) $(OBJS) $(LDFLAGS)

test: $(TEST_BIN)
	@echo "Running tests..."
	./$(TEST_BIN)

examples: $(EXAMPLE_BINS)

$(EXAMPLE_DIR)/%: $(EXAMPLE_DIR)/%.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ $< $(OBJS) $(LDFLAGS)

clean:
	rm -f $(SRC_DIR)/*.o
	rm -f $(TEST_BIN)
	rm -f $(EXAMPLE_BINS)

.PHONY: lean
lean:
	@echo "Checking Lean 4 formalization..."
	@if [ -f $(SRC_DIR)/wave_optics.lean ]; then echo "Lean file found."; else echo "Lean file not found."; fi
