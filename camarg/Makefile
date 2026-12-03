CC = gcc
LD = gcc
CFLAGS = -g -O2 -I../deps/local/include -I. -I../gmpla/ -I../util/ -Wall
LDFLAGS = -L../deps/local/lib -lgmp -lm -L. -L../lib/
SRCS = camarg.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)
UTILOBJS = ../util/factorial.o ../util/nck.o ../util/nckinit.o ../util/multichoose.o ../util/randi.o ../util/sum.o ../util/nnz.o ../util/nnzposcmp.o ../util/sortbynnzpos.o ../util/readmodel.o ../util/printmodel.o ../util/population.o
GMPLAOBJS = ../gmpla/int_mat.o ../gmpla/int_vec.o
RM = /bin/rm -f
# No program of its own: bin/ca --prob (util/prob.h).  Its objects, util and
# gmpla included, go into one relocatable object with only camarg_main (the
# main of camarg.c, renamed) left global; ca/Makefile links it.
all: camarg_cli.o

camarg.o: CFLAGS += -Dmain=camarg_main

camarg_cli.o: ${OBJS} ${UTILOBJS}
	ld -r -o camarg_cli_all.o ${OBJS} ${GMPLAOBJS} ${UTILOBJS}
	objcopy --keep-global-symbol=camarg_main camarg_cli_all.o $@
	${RM} camarg_cli_all.o
include ../Makefile.deps
clean:
	${RM} ${OBJS} ${DEPS} camarg_cli.o
