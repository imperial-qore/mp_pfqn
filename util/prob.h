#ifndef PROB_H
#define PROB_H
/* --prob of a solver: marginal queue-length probabilities on the same basis,
 * by the solver's pro* counterpart linked into the same binary
 *
 *   mom --prob    promom/     (ProMoM)
 *   comom --prob  procomom/   (ProCoMoM)
 *   gmom --prob   progmom/    (ProgMoM)
 *   gcomom --prob progcomom/  (ProgCoMoM)
 *   ca --prob     camarg/     (convolution marginals, never singular)
 *
 * Each pro* directory links its objects, --mod image included, into one
 * relocatable <pro>_cli.o whose only global symbol is its main, renamed
 * <pro>_main.  prob_dispatch() is called first in the solver's main(): when
 * "--prob" is on the command line it hands the other arguments to that main,
 * with argv[0] set to "<argv[0]> --prob" so usage and messages name the
 * option.  Returns PROB_NONE otherwise. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PROB_NONE (-1000)

static inline int prob_dispatch(int argc, char** argv, int (*promain)(int, char**))
{
	int i, n = 0, found = 0;
	for (i = 1; i < argc; i++) if (!strcmp(argv[i], "--prob")) found = 1;
	if (!found) return PROB_NONE;
	char** av = malloc((argc + 1) * sizeof(char*));
	size_t l = strlen(argv[0]) + 8;
	char* a0 = malloc(l);
	snprintf(a0, l, "%s --prob", argv[0]);
	av[n++] = a0;
	for (i = 1; i < argc; i++) if (strcmp(argv[i], "--prob")) av[n++] = argv[i];
	av[n] = NULL;
	int rc = promain(n, av);
	free(av); free(a0);
	return rc;
}

#endif
