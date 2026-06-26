# Makefile for mini-quantum-optics
# Builds the quantum optics C library

CC = gcc
CFLAGS = -std=c11 -Wall -O2 -march=native
LDFLAGS = -lm
INCDIR = include
SRCDIR = src
TESTDIR = tests
EXAMPLEDIR = examples

# All source files
SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:.c=.o)
HEADERS = $(wildcard $(INCDIR)/*.h)

# Library target
LIB = libquantumoptics.a

.PHONY: all clean test examples check

all: $(LIB)

$(LIB): $(OBJS)
	ar rcs $@ $^

%.o: %.c $(HEADERS)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Test target
test: $(LIB)
	@echo "Compiling tests..."
	@if [ -f $(TESTDIR)/test_main.c ]; then \
		$(CC) $(CFLAGS) -I$(INCDIR) $(TESTDIR)/test_main.c -L. -lquantumoptics $(LDFLAGS) -o test_runner \
		&& ./test_runner; \
	else \
		echo "No test_main.c found. Create one in tests/"; \
	fi

# Compilation check only (no execution needed)
check: $(OBJS)
	@echo "All source files compiled successfully."
	@echo "Total object files: $$(ls $(SRCDIR)/*.o 2>/dev/null | wc -l)"

# Build examples
examples: $(LIB)
	@for ex in $(EXAMPLEDIR)/*.c; do \
		if [ -f "$$ex" ]; then \
			echo "Building $$ex..."; \
			$(CC) $(CFLAGS) -I$(INCDIR) "$$ex" -L. -lquantumoptics $(LDFLAGS) -o "$${ex%.c}.exe"; \
		fi; \
	done

# Clean build artifacts
clean:
	rm -f $(SRCDIR)/*.o
	rm -f $(LIB)
	rm -f test_runner
	rm -f $(EXAMPLEDIR)/*.exe
	rm -f $(TESTDIR)/*.exe

# Show line counts
lines:
	@echo "include/ lines: $$(cat $(INCDIR)/*.h | wc -l)"
	@echo "src/ lines: $$(cat $(SRCDIR)/*.c | wc -l)"
	@echo "Total: $$(cat $(INCDIR)/*.h $(SRCDIR)/*.c | wc -l)"

# Help
help:
	@echo "mini-quantum-optics Makefile"
	@echo "  make          - Build static library"
	@echo "  make check    - Compile check all .c files"
	@echo "  make test     - Build and run tests"
	@echo "  make examples - Build example programs"
	@echo "  make clean    - Remove build artifacts"
	@echo "  make lines    - Count lines in include/ and src/"
