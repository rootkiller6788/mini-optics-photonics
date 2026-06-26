# Makefile for mini-laser-physics
# References: Siegman, Svelto, Kogelnik and Li
CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -pedantic
INC_DIR  = include
SRC_DIR  = src
TST_DIR  = tests
EXA_DIR  = examples
BLD_DIR  = build
INCLUDES = -I$(INC_DIR)
SRCS = $(SRC_DIR)/rate_equations.c $(SRC_DIR)/gaussian_beam.c $(SRC_DIR)/optical_cavity.c $(SRC_DIR)/laser_dynamics.c $(SRC_DIR)/beam_propagation.c
OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)
TEST_SRCS = $(TST_DIR)/test_laser.c
TEST_BIN  = $(BLD_DIR)/test_laser

.PHONY: all
all: lib test examples

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BLD_DIR)/liblaserphysics.a: $(OBJS)
	ar rcs $@ $^

.PHONY: lib
lib: $(BLD_DIR)/liblaserphysics.a

$(TEST_BIN): $(TEST_SRCS) $(BLD_DIR)/liblaserphysics.a | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -llaserphysics -lm -o $@

.PHONY: test
test: $(TEST_BIN)
	./$(TEST_BIN)

.PHONY: examples
examples: $(TEST_BIN)

.PHONY: clean
clean:
	rm -rf $(BLD_DIR)

.PHONY: count
count:
	@echo "Header files:"; wc -l $(INC_DIR)/*.h
	@echo "Source files:"; wc -l $(SRC_DIR)/*.c
	@cat $(INC_DIR)/*.h $(SRC_DIR)/*.c | wc -l

.PHONY: help
help:
	@echo "mini-laser-physics targets: all, lib, test, clean, count, help"
