# mini-geometrical-optics Makefile

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c99 -Iinclude -Wno-unused-parameter -Wno-unused-variable -Wno-unused-but-set-variable
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))
LIB      = $(BUILDDIR)/libgeometricaloptics.a
TEST_SRC = $(wildcard $(TESTDIR)/*.c)
TEST_BIN = $(patsubst $(TESTDIR)/%.c,$(BUILDDIR)/test_%,$(TEST_SRC))
EXAMPLE_SRC = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BIN = $(patsubst $(EXAMPLEDIR)/%.c,$(BUILDDIR)/example_%,$(EXAMPLE_SRC))

.PHONY: all clean test examples

all: $(LIB)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

test: $(LIB) $(TEST_BIN)
	@for t in $(TEST_BIN); do echo "Running $$t..."; ./$$t && echo "  PASS" || echo "  FAIL"; done

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lgeometricaloptics $(LDFLAGS) -o $@

examples: $(LIB) $(EXAMPLE_BIN)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lgeometricaloptics $(LDFLAGS) -o $@

clean:
	rm -rf $(BUILDDIR)
