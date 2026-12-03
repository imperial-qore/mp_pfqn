CC = gcc
LD = g++
CFLAGS = -g -O4 -I../deps/local/include -I. -I../include/ -I../gmpla/ -I../util/ -Wall
LDFLAGS = -L../deps/local/lib -lgmp -lm -L. -L../lib/
#LDFLAGS = -lgmp -lm -lmpfr -lgmpla -L.  -L../lib/
#LDFLAGS = -static -L./gmp-4.1.4/.libs/ -lgmp -lm  -L../lib/

# LinBox link flags
LINBOX_LDFLAGS = -L../deps/local/lib -llinbox -lgivaro -lntl -lgmpxx -lgmp -lmpfr -l:libopenblas.so.0 -llapack -fopenmp -lstdc++

SRCS = blocksolve.c main.c mdecrease.c perfindices.c setupls.c mpq_ludcmp_progress.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

UTILOBJS = ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/multichoose.o ../util/randi.o ../util/sum.o ../util/nnz.o ../util/nnzposcmp.o ../util/sortbynnzpos.o ../util/readmodel.o ../util/printmodel.o ../util/safe_tiers.o
GMPLAOBJS = ../gmpla/int_mat.o ../gmpla/int_matmatchrow.o ../gmpla/int_matprint.o ../gmpla/int_vec.o ../gmpla/int_vecprint.o ../gmpla/mpq_lubksb.o ../gmpla/mpq_ludcmp.o ../gmpla/mpq_matprint.o ../gmpla/mpq_matzeros.o ../gmpla/mpq_msp.o ../gmpla/mpq_mspget.o ../gmpla/mpq_mspprint.o ../gmpla/mpq_mspset_si.o ../gmpla/mpq_mspset_z.o ../gmpla/mpq_mspvecmul.o ../gmpla/mpq_vec.o ../gmpla/mpq_vecdup.o ../gmpla/mpq_vecprint.o ../gmpla/linbox_solve.o

RM = /bin/rm -f

all: mom

mom: ${OBJS} util mmengine.o ../promom/promom_cli.o ../binmom/binmom_cli.o
	${LD} ${OBJS} mmengine.o ${GMPLAOBJS} ${UTILOBJS} ../promom/promom_cli.o ../binmom/binmom_cli.o -o ../bin/mom ${LDFLAGS} ${LINBOX_LDFLAGS} -lmpfr

# The multi-modular engine of mommod, used for tier 4 of the singular-model
# fallback.  mommod's sources reuse names that mom defines too (setupls,
# blocksolve, mdecrease, qnm, ...), so they are linked into one relocatable
# object whose symbols are all made local except the mmengine.h API.
MMOBJS = ../mommod/cli.o ../mommod/engine.o ../mommod/globals.o ../mommod/blocksolve.o ../mommod/mdecrease.o ../mommod/exportres.o ../mommod/setupls.o
MMAPI = mommod_main mommod_config mommod_stats mommod_solve_tiered mommod_interp mommod_solve_direct mommod_apriori

.PHONY: mmobjs
mmobjs:
	$(MAKE) -C ../mommod $(notdir $(MMOBJS))
	$(MAKE) -C ../zpla

mmengine.o: mmobjs
	ld -r -o mmengine_raw.o $(MMOBJS) ../zpla/zpla.o
	objcopy $(addprefix --keep-global-symbol=,$(MMAPI)) mmengine_raw.o mmengine.o
	${RM} mmengine_raw.o

util:  ${UTILOBJS}

# Include automatic dependency generation
include ../Makefile.deps

cleanbase:
	${RM} ${OBJS}

clean:
	${RM} ${OBJS} ${DEPS} mmengine.o

# --prob: promom/ linked in as one relocatable object (util/prob.h)
.PHONY: ../promom/promom_cli.o
../promom/promom_cli.o:
	$(MAKE) -C ../promom promom_cli.o

# --bin: binmom/ (util/bin.h)
.PHONY: ../binmom/binmom_cli.o
../binmom/binmom_cli.o:
	$(MAKE) -C ../binmom binmom_cli.o
