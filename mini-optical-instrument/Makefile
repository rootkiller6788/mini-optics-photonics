# Makefile for mini-optical-instrument
# Optical instrument physics library + tests + examples
# Reference: Hecht, Born & Wolf, Goldstein, Macleod

CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -g
CFLAGS += -Iinclude
LDFLAGS = -lm

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

# All C source files
SRCS = $(wildcard $(SRCDIR)/*.c)
TESTSRCS = $(wildcard $(TESTDIR)/*.c)
EXAMPLESRCS = $(wildcard $(EXAMPLEDIR)/*.c)

# Object files
OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))
TESTOBJS = $(patsubst $(TESTDIR)/%.c,$(BUILDDIR)/test_%.o,$(TESTSRCS))
EXAMPLEBINS = $(patsubst $(EXAMPLEDIR)/%.c,$(BUILDDIR)/example_%,$(EXAMPLESRCS))

# Library
LIB = $(BUILDDIR)/liboptical_instrument.a

.PHONY: all clean test examples lib

all: lib test examples

lib: $(LIB)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	ar rcs $@ $^

$(BUILDDIR)/test_%.o: $(TESTDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/test_runner: $(TESTOBJS) $(LIB)
	$(CC) $^ $(LDFLAGS) -o $@

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -loptical_instrument $(LDFLAGS) -o $@

test: $(BUILDDIR)/test_runner
	./$(BUILDDIR)/test_runner

examples: $(EXAMPLEBINS)
	@for ex in $(EXAMPLEBINS); do echo "Running $$ex..."; $$ex; done

clean:
	rm -rf $(BUILDDIR)
