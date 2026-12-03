#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <gmp.h>
#include <math.h>
#include <time.h>
#include <gmpla.h>
#include "mom.h"
#include "popcycle.h"

/* Define global variables from profiling.h */
int AORSCTR;
int MULCTR;
int DIVCTR;
double AORSTIME;
double MULTIME;
double DIVTIME;
double t0,t1;
struct rusage ruse;

/* Define global variables from mom.h */
qnmodel* qnm;
bool INTERACTIVE,RANDGEN,CANON,ZSCALE,DEBUG,VERBOSE;

void convolution_multi_exact(mpq_t *g, mpq_t *X, mpq_t **Q);

void printcompact(int*n,int R)
{
	int s;
	fprintf(stdout,"n=(");
	for (s=0;s<R-1;s++)
	    fprintf(stdout,"%d,",n[s]);
	fprintf(stdout,"%d) \n",n[R-1]);
	fflush(stdout);
}


/* --prob: exact marginal distributions by convolution, camarg/ (util/prob.h) */
#include "prob.h"
int camarg_main(int argc, char** argv);

/* --ld: load-dependent stations (MU section) by Buzen's convolution with
 * load-dependent rates, cald/ linked in as one relocatable object whose only
 * global symbol is its main, renamed cald_main.  A model with a MU section
 * goes there without the flag (ca proper would refuse it); --ld also forces
 * it on a load-independent model, the suite's independent cross-check of ca.
 * The other arguments are handed over with argv[0] = "<argv[0]> --ld". */
int cald_main(int argc, char** argv);
#define LD_NONE (-1000)
static int has_mu(const char* file)
{
	char tok[64]; int mu = 0;
	FILE* f = fopen(file, "r");
	if (!f) return 0;
	while (fscanf(f, "%63s", tok) == 1) if (!strcmp(tok, "MU")) { mu = 1; break; }
	fclose(f);
	return mu;
}
static int ld_dispatch(int argc, char** argv)
{
	int i, n = 0, ld = 0, prob = 0;
	const char* file = NULL;
	for (i = 1; i < argc; i++) {
		if (!strcmp(argv[i], "--ld")) ld = 1;
		else if (!strcmp(argv[i], "--prob")) prob = 1;
		else if (argv[i][0] != '-') file = argv[i];
	}
	if (!ld && !prob && file && has_mu(file)) ld = 1;
	if (!ld) return LD_NONE;
	if (prob) { fprintf(stderr, "%s: --ld cannot be combined with --prob (no marginal solver takes load-dependent stations)\n", argv[0]); return 1; }
	char** av = malloc((argc + 1) * sizeof(char*));
	size_t l = strlen(argv[0]) + 6;
	char* a0 = malloc(l);
	snprintf(a0, l, "%s --ld", argv[0]);
	av[n++] = a0;
	for (i = 1; i < argc; i++) if (strcmp(argv[i], "--ld")) av[n++] = argv[i];
	av[n] = NULL;
	int rc = cald_main(n, av);
	free(av); free(a0);
	return rc;
}

int main(int argc, char**argv)
{
	{ int rc = ld_dispatch(argc, argv); if (rc != LD_NONE) return rc; }
	{ int rc = prob_dispatch(argc, argv, camarg_main); if (rc != PROB_NONE) return rc; }
	t0=CPUTIME;

	/* parse command line arguments */
	bool log_output = false;
	bool normconst_output = false;
	bool normconst_g_output = false;
	bool throughput_output = false;
	bool queue_output = false;
	bool exact_output = false;
	char* model_file = NULL;
	
	if(argc < 2)
	{
		printf("USAGE: %s [-l|--log] [-e|--ex] [-g|--nc] [-t|--tput] [-q|--qlen] [-d|--exact] [-h|--help] model.qn\n", argv[0]);
		printf("  -l, --log      : Print only log of normalizing constant as double\n");
		printf("  -e, --ex       : Print exact normalizing constant numerator and denominator\n");
		printf("  -g, --nc         : Print normalizing constant as double\n");
		printf("  -t, --tput       : Print only throughputs, one per row\n");
		printf("  -q, --qlen       : Print only queue lengths, one per row\n");
		printf("  -d, --exact    : Print all performance metrics in full exact precision (integer or rational)\n");
		printf("  -h, --help       : Print this help message\n");
		printf("  --prob           : Marginal queue-length probabilities (camarg)\n");
		printf("  --ld             : Load-dependent stations (MU section), by convolution; automatic on a MU model\n");
		return -1;
	}
	
	for(int i = 1; i < argc; i++) {
		if(strcmp(argv[i], "-l") == 0 || strcmp(argv[i], "--log") == 0) {
			log_output = true;
		} else if(strcmp(argv[i], "-e") == 0 || strcmp(argv[i], "--ex") == 0) {
			normconst_output = true;
		} else if(strcmp(argv[i], "-g") == 0 || strcmp(argv[i], "--nc") == 0) {
			normconst_g_output = true;
		} else if(strcmp(argv[i], "-t") == 0 || strcmp(argv[i], "--tput") == 0) {
			throughput_output = true;
		} else if(strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--qlen") == 0) {
			queue_output = true;
		} else if(strcmp(argv[i], "-d") == 0 || strcmp(argv[i], "--exact") == 0) {
			exact_output = true;
		} else if(strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
			printf("USAGE: %s [-v|--verbose] [-l|--log] [-e|--ex] [-g|--nc] [-t|--tput] [-q|--qlen] [-d|--exact] [-h|--help] model.qn\n", argv[0]);
			printf("  -v, --verbose    : Print exact ratios for all performance measures\n");
			printf("  -l, --log      : Print only log of normalizing constant as double\n");
			printf("  -e, --ex       : Print exact normalizing constant numerator and denominator\n");
			printf("  -g, --nc         : Print normalizing constant as double\n");
			printf("  -t, --tput       : Print only throughputs, one per row\n");
			printf("  -q, --qlen       : Print only queue lengths, one per row\n");
			printf("  -d, --exact    : Print all performance metrics in full exact precision (integer or rational)\n");
			printf("  -h, --help       : Print this help message\n");
			return 0;
		} else {
			model_file = argv[i];
		}
	}
	
	if(model_file == NULL) {
		printf("USAGE: %s [-l|--log] [-n|--norm-const] model.qn\n", argv[0]);
		printf("  -l, --log        : Print only log of normalizing constant as double\n");
		printf("  -n, --norm-const : Print exact normalizing constant numerator and denominator\n");
		return -1;
	}
	
	qnm=(qnmodel*)readmodel(model_file);
	qn_require_closed(qnm, "ca", 0);
	if (!log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output && !exact_output) {
		printmodel(qnm);
	}
	
	if (qnm->R <= 0 || qnm->M <= 0) {
		fprintf(stderr, "Error: Invalid model dimensions R=%d, M=%d\n", qnm->R, qnm->M);
		return -1;
	}
	
	mpq_t* G=(mpq_t*) calloc((size_t)(qnm->M+1),sizeof(mpq_t));
	if (G == NULL) {
		fprintf(stderr, "Error: Failed to allocate memory for G array (%d elements)\n", qnm->M+1);
		return -1;
	}
	
	mpq_t* X=(mpq_t*) calloc((size_t)qnm->R,sizeof(mpq_t));
	if (X == NULL) {
		fprintf(stderr, "Error: Failed to allocate memory for X array (%d elements)\n", qnm->R);
		free(G);
		return -1;
	}
	
	mpq_t** Q=(mpq_t**) calloc((size_t)qnm->M,sizeof(mpq_t*));
	if (Q == NULL) {
		fprintf(stderr, "Error: Failed to allocate memory for Q array (%d elements)\n", qnm->M);
		free(G);
		free(X);
		return -1;
	}
	for (int i=0;i<=qnm->M;i++) mpq_init(G[i]);
	for (int i=0;i<qnm->R;i++) mpq_init(X[i]);
	for (int i=0;i<qnm->M;i++) {
		Q[i] = (mpq_t*) calloc((size_t)qnm->R,sizeof(mpq_t));
		if (Q[i] == NULL) {
			fprintf(stderr, "Error: Failed to allocate memory for Q[%d] array (%d elements)\n", i, qnm->R);
			// Clean up previously allocated memory
			for (int j=0;j<=qnm->M;j++) mpq_clear(G[j]);
			for (int j=0;j<qnm->R;j++) mpq_clear(X[j]);
			for (int j=0;j<i;j++) {
				for (int r=0;r<qnm->R;r++) mpq_clear(Q[j][r]);
				free(Q[j]);
			}
			free(G);
			free(X);
			free(Q);
			return -1;
		}
		for (int r=0;r<qnm->R;r++) mpq_init(Q[i][r]);
	}
	
	convolution_multi_exact(G,X,Q);
	t1=CPUTIME;
	
	// Check if convolution failed (G[0] would be uninitialized/zero)
	if (mpq_cmp_ui(G[0], 0, 1) == 0) {
		// Clean up and exit gracefully
		for (int i=0;i<=qnm->M;i++) mpq_clear(G[i]);
		for (int i=0;i<qnm->R;i++) mpq_clear(X[i]);
		for (int i=0;i<qnm->M;i++) {
			for (int r=0;r<qnm->R;r++) mpq_clear(Q[i][r]);
			free(Q[i]);
		}
		free(G);
		free(X);
		free(Q);
		return -1;
	}
	
	mpf_t fval;
	mpf_init(fval);
	mpf_set_q(fval, G[0]);
	double logG = mpq_log(G[0]); /* no overflow when G > DBL_MAX */
	/* X and Q are exact; doubles are printed the way the other solvers print them */
	mpf_t dval;
	mpf_init(dval);
#define QD(q) (mpf_set_q(dval, (q)), mpf_get_d(dval))
	
	if (log_output) {
		printf("%.15e\n", logG);
	} else if (normconst_output) {
		// Print exact numerator and denominator
		mpq_canonicalize(G[0]);
		mpz_t num, den;
		mpz_init(num);
		mpz_init(den);
		mpq_get_num(num, G[0]);
		mpq_get_den(den, G[0]);
		gmp_printf("%Zd\n", num);
		gmp_printf("%Zd\n", den);
		mpz_clear(num);
		mpz_clear(den);
	} else if (normconst_g_output) {
		// Print normalizing constant as double
		printf("%.15e\n", mpf_get_d(fval));
	} else if (throughput_output) {
		// Print only throughputs, one per row
		for (int r = 0; r < qnm->R; r++) {
			printf("%.15e\n", QD(X[r]));
		}
	} else if (queue_output) {
		// Print queue lengths, all classes for same queue on same row
		for (int i = 0; i < qnm->M; i++) {
			for (int r = 0; r < qnm->R; r++) {
				printf("%.15e", QD(Q[i][r]));
				if (r < qnm->R - 1) printf(" ");
			}
			printf("\n");
		}
	} else if (exact_output) {
		// Print all performance metrics in exact rational form
		printf("========== Performance Metrics (Exact) ==========\n");
		printf("Normalizing constant:\n");
		gmp_printf("G = %Qd\n", G[0]);
		printf("log(G) = %.15e\n", logG);
		
		printf("\nX (throughputs):\n");
		for (int r = 0; r < qnm->R; r++) {
			gmp_printf("X[%d] = %Qd\n", r+1, X[r]);
		}
		
		printf("\nQ (mean queue lengths):\n");
		mpq_t q_total;
		mpq_init(q_total);
		for (int i = 0; i < qnm->M; i++) {
			printf("Q[%d] =", i+1);
			mpq_set_ui(q_total, 0, 1);
			for (int r = 0; r < qnm->R; r++) {
				gmp_printf("\t%Qd", Q[i][r]);
				mpq_add(q_total, q_total, Q[i][r]);
			}
			gmp_printf("\t(total: %Qd)\n", q_total);
		}
		mpq_clear(q_total);
		
		printf("=========================================\n");
		printf("Elapsed time (CA): %.6f s\n", t1-t0);
	} else {
		printf("========== Performance Metrics ==========\n");
		printf("Normalizing constant:\n");
		printf("G = %.15e\n", mpf_get_d(fval));
		printf("log(G) = %.15e\n", logG);
		
		printf("\nX (throughputs):\n");
		for (int r = 0; r < qnm->R; r++) {
			printf("X[%d] = %.15e\n", r+1, QD(X[r]));
		}
		
		printf("\nQ (mean queue lengths):\n");
		mpq_t q_total;
		mpq_init(q_total);
		for (int i = 0; i < qnm->M; i++) {
			printf("Q[%d] =", i+1);
			mpq_set_ui(q_total, 0, 1);
			for (int r = 0; r < qnm->R; r++) {
				printf("\t%.15e", QD(Q[i][r]));
				mpq_add(q_total, q_total, Q[i][r]);
			}
			printf("\t(total: %.15e)\n", QD(q_total));
		}
		mpq_clear(q_total);
		
		printf("=========================================\n");
		printf("Elapsed time (CA): %.6f s\n", t1-t0);
	}
#undef QD
	mpf_clear(dval);
	mpf_clear(fval);
	
	for (int i=0;i<=qnm->M;i++) mpq_clear(G[i]);
	for (int i=0;i<qnm->R;i++) mpq_clear(X[i]);
	for (int i=0;i<qnm->M;i++) {
		for (int r=0;r<qnm->R;r++) mpq_clear(Q[i][r]);
		free(Q[i]);
	}
	free(G);
	free(X);
	free(Q);
	
	return 0;
}

