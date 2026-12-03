CC = gcc
LD = gcc
CFLAGS = -g -O4 -I../deps/local/include -I. -I../include/ -I../gmpla/ -I../util/ -Wall
LDFLAGS = -L../deps/local/lib -lgmp -lmpfr -lm -L. -L../lib/

SRCS = main.c genpmatrix.c phash.c pexact.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

UTILOBJS = ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/multichoose.o ../util/randi.o ../util/sum.o ../util/nnz.o ../util/nnzposcmp.o ../util/sortbynnzpos.o ../util/readmodel.o ../util/printmodel.o
GMPLAOBJS = ../gmpla/int_mat.o ../gmpla/int_matmatchrow.o ../gmpla/int_matprint.o ../gmpla/int_vec.o ../gmpla/int_vecprint.o ../gmpla/mpq_lubksb.o ../gmpla/mpq_ludcmp.o ../gmpla/mpq_matprint.o ../gmpla/mpq_matzeros.o ../gmpla/mpq_msp.o ../gmpla/mpq_mspget.o ../gmpla/mpq_mspprint.o ../gmpla/mpq_mspset_si.o ../gmpla/mpq_mspset_z.o ../gmpla/mpq_mspvecmul.o ../gmpla/mpq_vec.o ../gmpla/mpq_vecdup.o ../gmpla/mpq_vecprint.o ../gmpla/int_vecadd.o ../gmpla/int_vecdiff.o ../gmpla/int_vecsubsum.o ../gmpla/mpq_matset_si.o ../gmpla/mpq_matvecmul.o ../gmpla/mpq_mattransmul.o

RM = /bin/rm -f

# --mod: the same solver run modulo word-size primes (modimg/README.md)
MODNAME = comom --prob
LABEL = ProCoMoM (modular)
IMAGE = procomom_image
MODMAIN = procomom_modmain
DRV = mdrv
BMAX = 0
NEED_R2 = 0
IMGSRCS = main.c genpmatrix.c phash.c pexact.c ../gmpla/mpq_lubksb.c ../gmpla/mpq_ludcmp.c ../gmpla/mpq_matprint.c ../gmpla/mpq_matzeros.c ../gmpla/mpq_msp.c ../gmpla/mpq_mspget.c ../gmpla/mpq_mspprint.c ../gmpla/mpq_mspset_si.c ../gmpla/mpq_mspset_z.c ../gmpla/mpq_mspvecmul.c ../gmpla/mpq_vec.c ../gmpla/mpq_vecdup.c ../gmpla/mpq_vecprint.c ../gmpla/mpq_matset_si.c ../gmpla/mpq_matvecmul.c ../gmpla/mpq_mattransmul.c
IMGINC = 
include ../modimg/mod.mk

# No program of its own: bin/comom --prob (util/prob.h).  Everything bin/procomom
# used to link (its objects, the --mod image and driver, util and gmpla) goes
# into one relocatable object with only procomom_main (main.c's main, renamed)
# left global, so it cannot clash with comom's own objects; comom/Makefile links
# it.  External libraries (GMP, MPFR, OpenMP) stay undefined, for comom's link.
all: procomom_cli.o

main.o: CFLAGS += -Dmain=procomom_main

procomom_cli.o: ${OBJS} util ${MODOBJS}
	ld -r -o procomom_cli_all.o ${OBJS} ${GMPLAOBJS} ${UTILOBJS} ${MODOBJS}
	objcopy --keep-global-symbol=procomom_main procomom_cli_all.o $@
	${RM} procomom_cli_all.o

util:  ${UTILOBJS}

# Include automatic dependency generation
include ../Makefile.deps

cleanbase:
	${RM} ${OBJS}

clean: modclean
	${RM} ${OBJS} ${DEPS} procomom_cli.o
