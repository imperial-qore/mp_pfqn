CC = gcc
LD = gcc
CFLAGS = -g -O4 -fopenmp -I../deps/local/include -I. -I../comom/ -I../include/ -I../gmpla/ -I../util/ -Wall
LDFLAGS = -fopenmp -L../deps/local/lib -lgmp -lmpfr -lm -L. -L../lib/

SRCS = main.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)

# No program of its own: comom --bin (util/bin.h).  main.c holds the
# COMOM_ADVANCE hook and an options wrapper (main renamed bincomom_main) that
# sets it and calls comom_main; comom/Makefile links bincomom.o into bin/comom.
all: bincomom.o

bincomom.o: main.c ../comom/comom.h ../util/binsplit.h
	${CC} ${CFLAGS} -Dmain=bincomom_main -c main.c -o bincomom.o

util:  ${UTILOBJS}

include ../Makefile.deps

cleanbase:
	${RM} ${OBJS} bincomom.o

clean:
	${RM} ${OBJS} bincomom.o ${DEPS}
