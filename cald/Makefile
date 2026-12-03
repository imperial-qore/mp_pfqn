CC = gcc
LD = gcc
CFLAGS = -g -O4 -I../deps/local/include -I. -I../include/ -I../gmpla/ -I../util/ -Wall
LDFLAGS = -L../deps/local/lib -lgmp -lmpfr -lm

SRCS = main.c cald_multi.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

UTILOBJS = ../util/population.o ../util/readmodel.o ../util/printmodel.o ../util/freemodel.o ../util/modelclass.o
GMPLAOBJS = ../gmpla/int_vec.o ../gmpla/int_mat.o

RM = /bin/rm -f

# No program of its own: bin/ca --ld (also any model with a MU section given to
# ca).  Its objects, util and gmpla included, go into one relocatable object
# with only cald_main (the main of main.c, renamed) left global; ca/Makefile
# links it.
all: cald_cli.o

main.o: CFLAGS += -Dmain=cald_main

cald_cli.o: $(OBJS) util
	ld -r -o cald_cli_all.o $(OBJS) $(UTILOBJS) $(GMPLAOBJS)
	objcopy --keep-global-symbol=cald_main cald_cli_all.o $@
	$(RM) cald_cli_all.o

util: $(UTILOBJS)

# Include automatic dependency generation
include ../Makefile.deps

clean:
	$(RM) $(OBJS) $(DEPS) cald_cli.o
