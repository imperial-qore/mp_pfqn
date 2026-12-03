CC = gcc
LD = gcc
CFLAGS = -g -O2 -fopenmp -I../deps/local/include -I. -I../gmpla/ -I../util/ -I../zpla/ -I../modimg/ -Wall
LDFLAGS = -fopenmp -L../deps/local/lib -lgmp -lm -L. -L../lib/

SRCS = base.c measures.c setupb.c main.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

UTILOBJS = ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/multichoose.o ../util/randi.o ../util/sum.o ../util/nnz.o ../util/nnzposcmp.o ../util/sortbynnzpos.o ../util/readmodel.o ../util/printmodel.o ../util/setup1.o ../util/pfqn_sing.o ../util/safe_tiers.o
GMPLAOBJS = ../gmpla/int_mat.o ../gmpla/int_matmatchrow.o ../gmpla/int_vec.o ../gmpla/mpq_ludcmp.o ../gmpla/mpq_lubksb.o ../gmpla/mpq_matzeros.o ../gmpla/mpq_vec.o ../gmpla/mpq_matvecmul.o ../gmpla/mpq_mattransmul.o ../gmpla/mpq_matprint.o ../gmpla/mpq_vecdup.o

RM = /bin/rm -f
# --mod: the same solver run modulo word-size primes (modimg/README.md)
MODNAME = gmom
LABEL = gMoM (modular)
IMAGE = gmom_image
MODMAIN = gmom_modmain
DRV = gdrv
BMAX = 1
NEED_R2 = 1
IMGSRCS = main.c base.c measures.c setupb.c ../util/setup1.c ../util/pfqn_sing.c ../gmpla/mpq_ludcmp.c ../gmpla/mpq_lubksb.c ../gmpla/mpq_matzeros.c ../gmpla/mpq_vec.c ../gmpla/mpq_matvecmul.c ../gmpla/mpq_mattransmul.c ../gmpla/mpq_matprint.c ../gmpla/mpq_vecdup.c
IMGINC = 
include ../modimg/mod.mk

all: gmom
gmom: ${OBJS} ${UTILOBJS} ${MODOBJS} ../progmom/progmom_cli.o
	${LD} ${OBJS} ${GMPLAOBJS} ${UTILOBJS} ${MODOBJS} ../progmom/progmom_cli.o -o ../bin/gmom ${LDFLAGS} -fopenmp
include ../Makefile.deps
clean: modclean
	${RM} ${OBJS} ${DEPS}

# --prob: progmom/ linked in as one relocatable object (util/prob.h)
.PHONY: ../progmom/progmom_cli.o
../progmom/progmom_cli.o:
	$(MAKE) -C ../progmom progmom_cli.o
