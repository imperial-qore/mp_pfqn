#ifndef BIN_H
#define BIN_H
/* --bin of a solver: the same recursion with each class's population steps
 * multiplied together by binary splitting (util/binsplit.h); output identical
 *
 *   mom --bin    binmom/    (its own program on mom's sources, linked in as
 *                            one relocatable object, binmom_cli.o)
 *   comom --bin  bincomom/  (comom plus the COMOM_ADVANCE hook, bincomom.o)
 *
 * bin_dispatch() is called first in the solver's main(): when "--bin" is on
 * the command line it hands the other arguments to binmain, with argv[0] set
 * to "<argv[0]> --bin".  --bin does not combine with --prob, --safe or --mod.
 * Returns BIN_NONE when "--bin" is absent. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BIN_NONE (-1000)

static inline int bin_dispatch(int argc, char** argv, int (*binmain)(int, char**))
{
	int i, n = 0, found = 0;
	for (i = 1; i < argc; i++) if (!strcmp(argv[i], "--bin")) found = 1;
	if (!found) return BIN_NONE;
	for (i = 1; i < argc; i++)
		if (!strcmp(argv[i], "--prob") || !strcmp(argv[i], "--safe") || !strcmp(argv[i], "--mod")) {
			fprintf(stderr, "%s: --bin cannot be combined with %s\n", argv[0], argv[i]);
			return 1;
		}
	char** av = malloc((argc + 1) * sizeof(char*));
	size_t l = strlen(argv[0]) + 8;
	char* a0 = malloc(l);
	snprintf(a0, l, "%s --bin", argv[0]);
	av[n++] = a0;
	for (i = 1; i < argc; i++) if (strcmp(argv[i], "--bin")) av[n++] = argv[i];
	av[n] = NULL;
	int rc = binmain(n, av);
	free(av); free(a0);
	return rc;
}

#endif
