CC = gcc
LD = gcc
CFLAGS = -g -O2 -fopenmp -I../deps/local/include -I. -I../gmpla/ -I../util/ -Wall
LDFLAGS = -fopenmp -L../deps/local/lib -lgmp -lm -L. -L../lib/

SRCS = main.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

UTILOBJS = ../gmpla/int_vec.o ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/readmodel.o ../util/printmodel.o
GMPLAOBJS = ../gmpla/mpq_ludcmp.o ../gmpla/mpq_lubksb.o ../gmpla/mpq_matzeros.o ../gmpla/mpq_vec.o

RM = /bin/rm -f
# --mod: the same solver run modulo word-size primes (modimg/README.md)
MODNAME = gcomom --prob
LABEL = ProgCoMoM (modular)
IMAGE = progcomom_image
MODMAIN = progcomom_modmain
DRV = mdrv
BMAX = 0
NEED_R2 = 0
IMGSRCS = main.c ../gmpla/mpq_ludcmp.c ../gmpla/mpq_lubksb.c ../gmpla/mpq_matzeros.c ../gmpla/mpq_vec.c
IMGINC = 
include ../modimg/mod.mk

# No program of its own: bin/gcomom --prob (util/prob.h).  Everything bin/progcomom
# used to link (its objects, the --mod image and driver, util and gmpla) goes
# into one relocatable object with only progcomom_main (main.c's main, renamed)
# left global, so it cannot clash with gcomom's own objects; gcomom/Makefile links
# it.  External libraries (GMP, MPFR, OpenMP) stay undefined, for gcomom's link.
all: progcomom_cli.o

main.o: CFLAGS += -Dmain=progcomom_main

progcomom_cli.o: ${OBJS} ${UTILOBJS} ${MODOBJS}
	ld -r -o progcomom_cli_all.o ${OBJS} ${GMPLAOBJS} ${UTILOBJS} ${MODOBJS}
	objcopy --keep-global-symbol=progcomom_main progcomom_cli_all.o $@
	${RM} progcomom_cli_all.o
include ../Makefile.deps
clean: modclean
	${RM} ${OBJS} ${DEPS} progcomom_cli.o
