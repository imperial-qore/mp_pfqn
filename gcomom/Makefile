CC = gcc
LD = gcc
CFLAGS = -g -O2 -fopenmp -I../deps/local/include -I. -I../gmpla/ -I../util/ -I../zpla/ -I../modimg/ -Wall
LDFLAGS = -fopenmp -L../deps/local/lib -lgmp -lm -L. -L../lib/

SRCS = main.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

UTILOBJS = ../gmpla/int_vec.o ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/readmodel.o ../util/printmodel.o
GMPLAOBJS = ../gmpla/mpq_ludcmp.o ../gmpla/mpq_lubksb.o ../gmpla/mpq_matzeros.o ../gmpla/mpq_vec.o

RM = /bin/rm -f
# --mod: the same solver run modulo word-size primes (modimg/README.md)
MODNAME = gcomom
LABEL = gCoMoM (modular)
IMAGE = gcomom_image
MODMAIN = gcomom_modmain
DRV = gdrv
BMAX = 0
NEED_R2 = 0
IMGSRCS = main.c ../gmpla/mpq_ludcmp.c ../gmpla/mpq_lubksb.c ../gmpla/mpq_matzeros.c ../gmpla/mpq_vec.c
IMGINC = 
include ../modimg/mod.mk

all: gcomom
gcomom: ${OBJS} ${UTILOBJS} ${MODOBJS} ../progcomom/progcomom_cli.o
	${LD} ${OBJS} ${GMPLAOBJS} ${UTILOBJS} ${MODOBJS} ../progcomom/progcomom_cli.o -o ../bin/gcomom ${LDFLAGS} -fopenmp
include ../Makefile.deps
clean: modclean
	${RM} ${OBJS} ${DEPS}

# --prob: progcomom/ linked in as one relocatable object (util/prob.h)
.PHONY: ../progcomom/progcomom_cli.o
../progcomom/progcomom_cli.o:
	$(MAKE) -C ../progcomom progcomom_cli.o
