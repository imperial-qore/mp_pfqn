CC = gcc
LD = gcc
CFLAGS = -g -O2 -fopenmp -I../deps/local/include -I. -I../gmom/ -I../gmpla/ -I../util/ -Wall
LDFLAGS = -fopenmp -L../deps/local/lib -lgmp -lm -L. -L../lib/

SRCS = main.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

# gmom's level-system builder, used unchanged
GMOMOBJS = ../gmom/setupb.o
UTILOBJS = ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/multichoose.o ../util/randi.o ../util/sum.o ../util/nnz.o ../util/nnzposcmp.o ../util/sortbynnzpos.o ../util/readmodel.o ../util/printmodel.o
GMPLAOBJS = ../gmpla/int_mat.o ../gmpla/int_matmatchrow.o ../gmpla/int_vec.o ../gmpla/mpq_ludcmp.o ../gmpla/mpq_lubksb.o ../gmpla/mpq_matzeros.o ../gmpla/mpq_vec.o ../gmpla/mpq_matvecmul.o ../gmpla/mpq_mattransmul.o ../gmpla/mpq_matprint.o ../gmpla/mpq_vecdup.o

RM = /bin/rm -f
# --mod: the same solver run modulo word-size primes (modimg/README.md)
MODNAME = gmom --prob
LABEL = ProgMoM (modular)
IMAGE = progmom_image
MODMAIN = progmom_modmain
DRV = mdrv
BMAX = 1
NEED_R2 = 0
IMGSRCS = main.c ../gmom/setupb.c ../gmpla/mpq_ludcmp.c ../gmpla/mpq_lubksb.c ../gmpla/mpq_matzeros.c ../gmpla/mpq_vec.c ../gmpla/mpq_matvecmul.c ../gmpla/mpq_mattransmul.c ../gmpla/mpq_matprint.c ../gmpla/mpq_vecdup.c
IMGINC = -I../gmom
include ../modimg/mod.mk

# No program of its own: bin/gmom --prob (util/prob.h).  Everything bin/progmom
# used to link (its objects, the --mod image and driver, util and gmpla) goes
# into one relocatable object with only progmom_main (main.c's main, renamed)
# left global, so it cannot clash with gmom's own objects; gmom/Makefile links
# it.  External libraries (GMP, MPFR, OpenMP) stay undefined, for gmom's link.
all: progmom_cli.o

main.o: CFLAGS += -Dmain=progmom_main

progmom_cli.o: ${OBJS} ${GMOMOBJS} ${UTILOBJS} ${MODOBJS}
	ld -r -o progmom_cli_all.o ${OBJS} ${GMOMOBJS} ${GMPLAOBJS} ${UTILOBJS} ${MODOBJS}
	objcopy --keep-global-symbol=progmom_main progmom_cli_all.o $@
	${RM} progmom_cli_all.o
include ../Makefile.deps
clean: modclean
	${RM} ${OBJS} ${DEPS} progmom_cli.o
