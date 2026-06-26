# Makefile for mini-nanophotonics
# ISO C99, double precision nanophotonics library

CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/nanophotonics.c src/plasmonics.c src/mie_scattering.c \
       src/photonic_crystal.c src/cavity_qed.c src/metamaterials.c \
       src/fresnel_transfer.c src/fdtd.c src/near_field.c
OBJS = $(SRCS:.c=.o)

.PHONY: all test examples clean

all: test examples

src/%.o: src/%.c include/nanophotonics.h
	$(CC) $(CFLAGS) -c -o $@ $<

test_nanophotonics: $(OBJS) tests/test_nanophotonics.c
	$(CC) $(CFLAGS) -o $@ tests/test_nanophotonics.c $(OBJS) $(LDFLAGS)

test: test_nanophotonics
	./test_nanophotonics

ex1_mie_spectrum: $(OBJS) examples/ex1_mie_spectrum.c
	$(CC) $(CFLAGS) -o $@ examples/ex1_mie_spectrum.c $(OBJS) $(LDFLAGS)

ex2_spp_dispersion: $(OBJS) examples/ex2_spp_dispersion.c
	$(CC) $(CFLAGS) -o $@ examples/ex2_spp_dispersion.c $(OBJS) $(LDFLAGS)

ex3_phc_bandgap: $(OBJS) examples/ex3_phc_bandgap.c
	$(CC) $(CFLAGS) -o $@ examples/ex3_phc_bandgap.c $(OBJS) $(LDFLAGS)

ex4_purcell_factor: $(OBJS) examples/ex4_purcell_factor.c
	$(CC) $(CFLAGS) -o $@ examples/ex4_purcell_factor.c $(OBJS) $(LDFLAGS)

ex5_metamaterial: $(OBJS) examples/ex5_metamaterial.c
	$(CC) $(CFLAGS) -o $@ examples/ex5_metamaterial.c $(OBJS) $(LDFLAGS)

examples: ex1_mie_spectrum ex2_spp_dispersion ex3_phc_bandgap ex4_purcell_factor ex5_metamaterial

clean:
	rm -f $(OBJS) test_nanophotonics ex1_mie_spectrum ex2_spp_dispersion ex3_phc_bandgap ex4_purcell_factor ex5_metamaterial
