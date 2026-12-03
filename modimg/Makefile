CC = gcc
CFLAGS = -g -O3 -I../deps/local/include -I. -I../include/ -I../zpla/ -I../gmpla/ -I../util/ -Wall

SRCS = moddrv.c zq_shim.c
OBJS = $(SRCS:.c=.o)
DEPS = $(SRCS:.c=.d)
RM = /bin/rm -f

all: ${OBJS}

include ../Makefile.deps

clean:
	${RM} ${OBJS} ${DEPS}
