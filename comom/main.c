#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <stdint.h>
#include <gmp.h>
#include <math.h>
#include <time.h>
#include <gmpla.h>
#include "comom.h"
#include "singular.h"
#include "../comommod/ccengine.h"

// Define global variables declared in headers
int AORSCTR;
int MULCTR;
int DIVCTR;
double AORSTIME;
double MULTIME;
double DIVTIME;
double t0,t1;
struct rusage ruse;
qnmodel* qnm;

/* Exact fallback for singular models (util/singular.h).  When COMOM_CAPTURE
 * is set, comom_main solves COMOM_MODEL instead of reading a file, stores
 * the exported constants there (G, G(N-1_r), G^{+k}(N-1_r) in the
 * SG_NRES layout), prints nothing and returns 0, or 1 on a singular
 * system without perturbing. */
static mpq_t* COMOM_CAPTURE = NULL;
static int COMOM_THREADS = 1;   /* -j: primes solved concurrently in tier 4 */
static qnmodel* COMOM_MODEL = NULL;
int comom_main(int argc, char**argv);   /* also called by comom --bin (bincomom/) */
static int comom_fallback(qnmodel* q, bool log_output, bool normconst_output, bool normconst_g_output,
                          bool throughput_output, bool queue_output, bool debug_output);
static void comom_print(qnmodel* q, mpq_t* ex, const char* head, bool log_output, bool normconst_output,
                        bool normconst_g_output, bool throughput_output, bool queue_output, bool debug_output);
static int comom_reduced(qnmodel* q, bool log_output, bool normconst_output, bool normconst_g_output,
                         bool throughput_output, bool queue_output, bool debug_output, bool no_perturb);

void printcompact(int*n,int R, double elapsed_time)
{
	int s;
	static int first_call = 1;
	if (!first_call) {
		fprintf(stdout,"\r\033[K");
	} else {
		first_call = 0;
	}
	fprintf(stdout,"n=(");
	for (s=0;s<R-1;s++)
	    fprintf(stdout,"%d,",n[s]);
	fprintf(stdout,"%d) - %.6f s",n[R-1], elapsed_time);
	fflush(stdout);
}

/* One population step of class r, with the class system of linsys: g holds
 * the basis at n_r = nr-1 on entry and is not changed; G and b1 receive
 * G(nr) and Gk(nr) (b1b is workspace).  Returns 0, or -1 on a singular
 * solve.  Every operation is linear in g with pivots chosen from the
 * coefficients alone, so nr*[b1;G] = (nr*P + Q) g for matrices P, Q fixed
 * within the class: bincomom relies on this. */
/* Set by comom_main while a class with Z_r > 0 runs scaled by n_r!: the
 * step then computes nr! times the basis from (nr-1)! times it, G = B2*g
 * and b1 = nr*B1*g - A12*G, with no division (see comom_main). */
int COMOM_SCALED = 0;

/* v[0..n-1] *= f */
static void vec_scale(mpq_t* v, long n, const mpq_t f)
{
	long t;
	for (t=0;t<n;t++) mpq_mul(v[t], v[t], f);
}

/* B1*g into b, times nr when the class runs scaled */
static void b1_times_g(mpq_vec_t b, LS* linsys, mpq_vec_t g, int nr, long int cardGk)
{
	mpq_mspvecmul(b, linsys->B1, g);
	if (COMOM_SCALED) {
		mpq_t f; mpq_init(f); mpq_set_si(f, nr, 1);
		vec_scale(b, cardGk, f);
		mpq_clear(f);
	}
}

/* Factorize, once per class, the reachable sub-system used when some combos
 * are impossible (see LS.sub_*).  Same pivoting as the per-step elimination
 * it replaces (first nonzero in the column), so the solution is identical. */
static void sub_factorize(LS* linsys, combsrep* Dn, int r, long int cardGk, bool debug_output)
{
	int M = qnm->M, d, s;
	int* combo_possible = (int*)calloc(Dn->card, sizeof(int));
	int n_possible = 0, has_impossible = 0;
	for (d = 0; d < Dn->card; d++) {
		int is_imp = 0;
		for (s = 0; s <= r-2; s++)
			if (Dn->combs[d][s] > qnm->N[s]) { is_imp = 1; break; }
		combo_possible[d] = !is_imp;
		if (is_imp) has_impossible = 1; else n_possible++;
	}
	linsys->sub_combo_possible = combo_possible;
	if (!has_impossible) { linsys->sub_state = 2; return; }

	int n_poss_Gk = n_possible * M;
	int* col_map = (int*)calloc(n_poss_Gk > 0 ? n_poss_Gk : 1, sizeof(int));
	int ci = 0;
	for (d = 0; d < Dn->card; d++) {
		if (!combo_possible[d]) continue;
		for (int k = 1; k <= M; k++)
			col_map[ci++] = hash(Dn, Dn->combs[d], k) - 1;
	}

	/* rows: the M PC/CE rows of each possible combo below the top level,
	 * plus its class rows that stay within the population */
	int* rows = (int*)calloc(cardGk, sizeof(int));
	int n_sub_rows = 0, row = 0;
	for (d = 1; d <= Dn->card; d++) {
		if (int_vecsubsum(Dn->combs[d-1], 0, r-1) >= M)
			continue;
		int dp = combo_possible[d-1];
		for (int k = 0; k < M; k++) {
			if (dp) rows[n_sub_rows++] = row;
			row++;
		}
		for (s = 0; s < r-1; s++) {
			if (dp && Dn->combs[d-1][s] + 1 <= qnm->N[s])
				rows[n_sub_rows++] = row;
			row++;
		}
	}

	mpq_mat_t A = (mpq_mat_t)mpq_matzeros(n_sub_rows, n_poss_Gk);
	for (int sr = 0; sr < n_sub_rows; sr++)
		for (int j = 0; j < n_poss_Gk; j++)
			mpq_set(A[sr][j], linsys->A11[rows[sr]][col_map[j]]);

	int* perm = (int*)calloc(n_poss_Gk > 0 ? n_poss_Gk : 1, sizeof(int));
	int singular = 0;
	mpq_t tmp; mpq_init(tmp);
	for (int col = 0; col < n_poss_Gk; col++) {
		int piv = -1;
		for (int rr = col; rr < n_sub_rows; rr++)
			if (mpq_sgn(A[rr][col]) != 0) { piv = rr; break; }
		if (piv < 0) {
			/* Rank-deficient reachable sub-system: back-substituting
			 * through the uneliminated columns would return an arbitrary
			 * particular solution.  Report it as singular, as comommod does. */
			if (debug_output) fprintf(stderr, "DEBUG r=%d: impossible-combo sub-system has no pivot in column %d\n", r, col);
			singular = 1;
			break;
		}
		perm[col] = piv;
		if (piv != col)
			for (int j = 0; j < n_poss_Gk; j++)
				mpq_swap(A[col][j], A[piv][j]);
		for (int rr = col + 1; rr < n_sub_rows; rr++) {
			if (mpq_sgn(A[rr][col]) == 0) continue;
			mpq_div(A[rr][col], A[rr][col], A[col][col]);   /* multiplier */
			for (int j = col + 1; j < n_poss_Gk; j++) {
				mpq_mul(tmp, A[rr][col], A[col][j]);
				mpq_sub(A[rr][j], A[rr][j], tmp);
			}
		}
	}
	mpq_clear(tmp);

	linsys->n_sub_rows = n_sub_rows;
	linsys->n_poss_Gk = n_poss_Gk;
	linsys->sub_col_map = col_map;
	linsys->sub_rows = rows;
	linsys->sub_perm = perm;
	linsys->sub_LU = A;
	linsys->sub_state = singular ? -1 : 1;
}

int comom_step(LS* linsys, combsrep* Dn, int r, int nr, mpq_vec_t g, mpq_vec_t G,
               mpq_vec_t b1, mpq_vec_t b1b, long int cardG, long int cardGk, bool debug_output)
{
	int i, s, d;
	if (cardG <= 0 || cardGk <= 0 || cardGk > INT32_MAX) return -1;
	/* compute G=B2*g/n */
	mpq_mspvecmul(G, linsys->B2, g);
	if (!COMOM_SCALED) {
		mpq_t ninv; mpq_init(ninv); mpq_set_si(ninv,1,nr);
		for(i=0;i<cardG;i++) mpq_mul(G[i],ninv,G[i]);
		mpq_clear(ninv);
	}

	/* Zero G at impossible positions before computing b1.
	 * This prevents contamination of the RHS for the Gk solve. */
	if (r >= 2) {
		for (d = 0; d < Dn->card; d++) {
			int is_imp = 0;
			for (s = 0; s <= r-2; s++) {
				if (Dn->combs[d][s] > qnm->N[s]) {
					is_imp = 1; break;
				}
			}
			if (is_imp) mpq_set_ui(G[d], 0, 1);
		}
	}

	/* compute b1=B1*g - A12*G */
	b1_times_g(b1, linsys, g, nr, cardGk);
	mpq_mspvecmul(b1b,linsys->A12,G);
	for(i=1;i<=cardGk;i++) mpq_sub(b1[i-1],b1[i-1],b1b[i-1]);

	/* With impossible combos the reachable sub-system below overwrites every
	 * Gk; the full solve is needed only for the non-filtered columns it reads. */
	if (r >= 2 && linsys->sub_state == 0)
		sub_factorize(linsys, Dn, r, cardGk, debug_output);
	int sub_only = (r >= 2 && linsys->sub_state != 2 && linsys->n_nf_combos == 0);
	mpq_vec_t b1_rhs = NULL;
	if (sub_only) {
		/* keep the RHS: b1 is not solved in place */
		b1_rhs = (mpq_vec_t) mpq_vec(cardGk, 0, 1);
		for (i = 0; i < cardGk; i++) mpq_set(b1_rhs[i], b1[i]);
	}

	/* compute Gk via augmented LU (non-filtered path), BTF, or direct LU */
	if (sub_only) {
		/* nothing: solved on the reachable sub-system below */
	} else if (linsys->n_nf_combos > 0) {
		/* Overdetermined solve: original A11 rows + NF CE identity rows.
		 * Build tall matrix and solve via GE. */
		int M_val = qnm->M;
		int n_nf = linsys->n_nf_combos;
		int N_cols = (int)cardGk;
		int N_tall = N_cols + n_nf * M_val;

		/* Build tall matrix and RHS */
		mpq_mat_t A_tall = (mpq_mat_t)mpq_matzeros(N_tall, N_cols);
		mpq_vec_t b_tall = (mpq_vec_t)mpq_vec(N_tall, 0, 1);

		/* First cardGk rows: original A11 */
		for (int row = 0; row < N_cols; row++) {
			for (int j = 0; j < N_cols; j++)
				mpq_set(A_tall[row][j], linsys->A11[row][j]);
			mpq_set(b_tall[row], b1[row]);
		}

		/* Last n_nf*M rows: CE identity for NF combos */
		for (int ni = 0; ni < n_nf; ni++) {
			int d_idx = linsys->nf_combo_indices[ni];
			int is_imp = 0;
			if (r >= 2)
				for (int ss = 0; ss <= r-2; ss++)
					if (Dn->combs[d_idx][ss] > qnm->N[ss])
						{ is_imp = 1; break; }
			for (int kk = 0; kk < M_val; kk++) {
				int tall_row = N_cols + ni * M_val + kk;
				int col = linsys->nf_col_indices[ni * M_val + kk];
				mpq_set_ui(A_tall[tall_row][col], 1, 1);
				if (is_imp) {
					mpq_set_ui(b_tall[tall_row], 0, 1);
				} else {
					int h = hash(Dn, Dn->combs[d_idx], kk+1) - 1;
					mpq_t Lkr; mpq_init(Lkr);
					mpq_set_z(Lkr, qnm->L[kk][r-1]);
					mpq_mul(b_tall[tall_row], Lkr, g[h]);
					mpq_add(b_tall[tall_row], b_tall[tall_row], G[d_idx]);
					mpq_clear(Lkr);
				}
			}
		}

		/* GE with partial pivoting on tall matrix */
		mpq_t gf, gt;
		mpq_init(gf); mpq_init(gt);
		int rank = 0;
		int* piv_col = (int*)calloc(N_cols, sizeof(int));
		for (int j = 0; j < N_cols; j++) piv_col[j] = -1;

		for (int col = 0; col < N_cols && rank < N_cols; col++) {
			int piv = -1;
			for (int row = rank; row < N_tall; row++)
				if (mpq_sgn(A_tall[row][col]) != 0) { piv = row; break; }
			if (piv < 0) continue;
			piv_col[rank] = col;
			if (piv != rank) {
				for (int j = col; j < N_cols; j++)
					mpq_swap(A_tall[rank][j], A_tall[piv][j]);
				mpq_swap(b_tall[rank], b_tall[piv]);
			}
			for (int row = rank + 1; row < N_tall; row++) {
				if (mpq_sgn(A_tall[row][col]) == 0) continue;
				mpq_div(gf, A_tall[row][col], A_tall[rank][col]);
				for (int j = col + 1; j < N_cols; j++) {
					mpq_mul(gt, gf, A_tall[rank][j]);
					mpq_sub(A_tall[row][j], A_tall[row][j], gt);
				}
				mpq_mul(gt, gf, b_tall[rank]);
				mpq_sub(b_tall[row], b_tall[row], gt);
				mpq_set_ui(A_tall[row][col], 0, 1);
			}
			rank++;
		}
		mpq_clear(gf); mpq_clear(gt);

		if (debug_output) {
			fprintf(stderr, "DEBUG: Overdetermined GE rank=%d/%d\n", rank, N_cols);
			/* Check consistency: rows rank..N_tall-1 should be zero */
			int n_incon = 0;
			for (int row = rank; row < N_tall; row++)
				if (mpq_sgn(b_tall[row]) != 0) n_incon++;
			fprintf(stderr, "DEBUG: Inconsistent rows: %d\n", n_incon);
		}

		/* Back-substitution (use first 'rank' rows) */
		for (int ii = rank - 1; ii >= 0; ii--) {
			int pc = piv_col[ii];
			mpq_set(b1[pc], b_tall[ii]);
			for (int j = pc + 1; j < N_cols; j++) {
				if (mpq_sgn(A_tall[ii][j]) == 0) continue;
				mpq_t tmp; mpq_init(tmp);
				mpq_mul(tmp, A_tall[ii][j], b1[j]);
				mpq_sub(b1[pc], b1[pc], tmp);
				mpq_clear(tmp);
			}
			mpq_div(b1[pc], b1[pc], A_tall[ii][pc]);
		}
		/* Zero any free columns */
		{
			int* is_piv = (int*)calloc(N_cols, sizeof(int));
			for (int ii = 0; ii < rank; ii++)
				if (piv_col[ii] >= 0) is_piv[piv_col[ii]] = 1;
			for (int j = 0; j < N_cols; j++)
				if (!is_piv[j]) mpq_set_ui(b1[j], 0, 1);
			free(is_piv);
		}

		/* Cleanup */
		for (int row = 0; row < N_tall; row++) {
			for (int j = 0; j < N_cols; j++)
				mpq_clear(A_tall[row][j]);
			free(A_tall[row]);
		}
		free(A_tall);
		for (int row = 0; row < N_tall; row++) mpq_clear(b_tall[row]);
		free(b_tall);
		free(piv_col);
	} else if (linsys->btf) {
		if (btf_solve(linsys->btf, b1, cardGk) < 0)
			return -1;
	} else {
		/* Direct LU back-substitution on full A11 */
		if (mpq_lubksb(linsys->A11_lu, b1, (int)cardGk, linsys->A11_lu_indices) < 0)
			return -1;
	}

	/* Fix impossible-combo contamination: solve the reachable sub-system
	 * (factorized once per class by sub_factorize) for the possible Gk. */
	if (r >= 2 && linsys->sub_state != 2) {
		if (linsys->sub_state < 0) {
			if (b1_rhs) { for (i = 0; i < cardGk; i++) mpq_clear(b1_rhs[i]); free(b1_rhs); }
			return -1;
		}
		int M = qnm->M;
		int n_sub_rows = linsys->n_sub_rows, n_poss_Gk = linsys->n_poss_Gk;
		int* combo_possible = linsys->sub_combo_possible;
		int* col_map = linsys->sub_col_map;
		mpq_mat_t LU = linsys->sub_LU;

		/* RHS = B1*g - A12*G with G zeroed at impossible positions (done
		 * above): b1_rhs when the full solve was skipped, else recomputed */
		if (!b1_rhs) {
			b1_rhs = (mpq_vec_t) mpq_vec(cardGk, 0, 1);
			mpq_vec_t a12g = (mpq_vec_t) mpq_vec(cardGk, 0, 1);
			b1_times_g(b1_rhs, linsys, g, nr, cardGk);
			mpq_mspvecmul(a12g, linsys->A12, G);
			for (i = 0; i < cardGk; i++) {
				mpq_sub(b1_rhs[i], b1_rhs[i], a12g[i]);
				mpq_clear(a12g[i]);
			}
			free(a12g);
		}

		mpq_t tmp; mpq_init(tmp);
		mpq_vec_t b_sub = (mpq_vec_t) mpq_vec(n_sub_rows, 0, 1);
		for (int sr = 0; sr < n_sub_rows; sr++) {
			int orig_row = linsys->sub_rows[sr];
			mpq_set(b_sub[sr], b1_rhs[orig_row]);
			/* Subtract NF column contributions (augmented path) */
			if (linsys->n_nf_combos > 0) {
				for (int nj = 0; nj < linsys->n_nf_combos * M; nj++) {
					int nf_col = linsys->nf_col_indices[nj];
					if (mpq_sgn(linsys->A11[orig_row][nf_col]) != 0) {
						mpq_mul(tmp, linsys->A11[orig_row][nf_col], b1[nf_col]);
						mpq_sub(b_sub[sr], b_sub[sr], tmp);
					}
				}
			}
		}

		/* forward: row swaps, then the unit lower multipliers */
		for (int col = 0; col < n_poss_Gk; col++)
			if (linsys->sub_perm[col] != col)
				mpq_swap(b_sub[col], b_sub[linsys->sub_perm[col]]);
		for (int col = 0; col < n_poss_Gk; col++) {
			if (mpq_sgn(b_sub[col]) == 0) continue;
			for (int row = col + 1; row < n_sub_rows; row++) {
				if (mpq_sgn(LU[row][col]) == 0) continue;
				mpq_mul(tmp, LU[row][col], b_sub[col]);
				mpq_sub(b_sub[row], b_sub[row], tmp);
			}
		}
		/* back-substitution on U, written into b1 */
		for (int col = n_poss_Gk - 1; col >= 0; col--) {
			for (int j = col + 1; j < n_poss_Gk; j++) {
				if (mpq_sgn(LU[col][j]) == 0) continue;
				mpq_mul(tmp, LU[col][j], b_sub[j]);
				mpq_sub(b_sub[col], b_sub[col], tmp);
			}
			mpq_div(b_sub[col], b_sub[col], LU[col][col]);
		}
		mpq_clear(tmp);

		for (int j = 0; j < n_poss_Gk; j++)
			mpq_set(b1[col_map[j]], b_sub[j]);
		for (d = 0; d < Dn->card; d++)
			if (!combo_possible[d])
				for (int k = 1; k <= M; k++)
					mpq_set_ui(b1[hash(Dn, Dn->combs[d], k) - 1], 0, 1);

		for (i = 0; i < n_sub_rows; i++) mpq_clear(b_sub[i]);
		free(b_sub);
	}
	if (b1_rhs) { for (i = 0; i < cardGk; i++) mpq_clear(b1_rhs[i]); free(b1_rhs); }
	return 0;
}

/* bincomom: called once per class right after the class system is set up,
 * with g the basis at n_r = 0.  It may advance g to n_r = target (return
 * 1), decline (0), or report a singular solve (-1).  NULL in bin/comom. */
int (*COMOM_ADVANCE)(LS* linsys, combsrep* Dn, int r, long target, mpq_vec_t g,
                     long int cardG, long int cardGk) = NULL;

int comom_main(int argc, char**argv)
{
	if (!COMOM_CAPTURE) t0=CPUTIME;
	int i,r,nr,s,d;
	int *n;
	combsrep* Dn=NULL;
	combsrep* Dn_old=NULL;
	double step_start, step_elapsed;
	double class_start, class_elapsed;

	/* parse command line arguments */
	bool log_output = false;
	bool normconst_output = false;
	bool normconst_g_output = false;
	bool throughput_output = false;
	bool queue_output = false;
	bool debug_output = false;
	int perturbation_digit = 0;
	int perturbation_seed = 23000;
	char* model_file = NULL;
	bool auto_perturbation = false;
	bool no_perturb = false;
	bool no_reduce = false;   /* --no-reduce: skip the exact reduction below */
	
	if(argc < 2)
	{
		printf("USAGE: %s [-l|--log] [-e|--ex] [-g|--nc] [-t|--tput] [-q|--qlen] [-h|--help] [-d|--debug] [-p digit] [-s seed] [-X] [-j n] model.qn\n", argv[0]);
		printf("  -l, --log        : Print only log of normalizing constant as double\n");
		printf("  -e, --ex         : Print exact normalizing constant numerator and denominator\n");
		printf("  -g, --nc         : Print normalizing constant as double\n");
		printf("  -t, --tput       : Print only throughputs, one per row\n");
		printf("  -q, --qlen       : Print only queue lengths, one per row\n");
		printf("  -d, --debug      : Print performance metrics as exact rational numbers\n");
		printf("  -h, --help       : Print this help message\n");
		printf("  -p digit         : Apply perturbation at the specified digit (e.g., -p 5)\n");
		printf("  -s seed          : Set perturbation seed (default: 23000)\n");
		printf("  --safe           : Always exact: comom -X, then other class orders, then ca\n");
		printf("  --bin            : Same output, each class's steps multiplied by binary splitting (comom --bin -h)\n");
		printf("  --mod            : Exact, modulo word-size primes plus CRT (comom --mod -h: its options)\n");
		printf("  --lld            : Limited load-dependent stations (MU section), as a sum of fixed-rate models\n");
		printf("  -X, --no-perturb : Fail on a singular system instead of the exact fallback\n");
		printf("  -j n             : Threads for the per-prime interpolation tier of the fallback\n");
		printf("  --no-reduce      : Do not fold identical stations or merge proportional classes first\n");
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
		} else if(strcmp(argv[i], "-d") == 0 || strcmp(argv[i], "--debug") == 0) {
			debug_output = true; // -d now prints basis normalizing constants
		} else if(strcmp(argv[i], "-X") == 0 || strcmp(argv[i], "--no-perturb") == 0) {
			no_perturb = true;
		} else if(strcmp(argv[i], "--no-reduce") == 0) {
			no_reduce = true;
		} else if(strcmp(argv[i], "-j") == 0) {
			if (i + 1 < argc) COMOM_THREADS = atoi(argv[++i]);
		} else if(strcmp(argv[i], "-p") == 0) {
			if(i + 1 < argc) {
				perturbation_digit = atoi(argv[++i]);
				if(perturbation_digit < 1) {
					printf("Error: Perturbation digit must be at least 1\n");
					return -1;
				}
			} else {
				printf("Error: -p option requires a digit argument\n");
				return -1;
			}
		} else if(strcmp(argv[i], "-s") == 0 || strcmp(argv[i], "--seed") == 0) {
			if(i + 1 < argc) {
				perturbation_seed = atoi(argv[++i]);
			} else {
				printf("Error: -s option requires a seed argument\n");
				return -1;
			}
		} else if(strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
			printf("USAGE: %s [-v|--verbose] [-l|--log] [-e|--ex] [-g|--nc] [-t|--tput] [-q|--qlen] [-h|--help] [-d|--debug] [-p digit] [-s seed] [-X] [-j n] model.qn\n", argv[0]);
			printf("  -v, --verbose    : Print exact ratios for all performance measures\n");
			printf("  -l, --log        : Print only log of normalizing constant as double\n");
			printf("  -e, --ex         : Print exact normalizing constant numerator and denominator\n");
			printf("  -t, --tput       : Print only throughputs, one per row\n");
			printf("  -q, --qlen       : Print only queue lengths, one per row\n");
			printf("  -d, --debug      : Print performance metrics as exact rational numbers\n");
			printf("  -h, --help       : Print this help message\n");
			printf("  -p digit         : Apply perturbation at the specified digit (e.g., -p 5)\n");
			printf("  -s seed          : Set perturbation seed (default: 23000)\n");
			printf("  --safe           : Always exact: comom -X, then other class orders, then ca\n");
			printf("  --bin            : Same output, each class's steps multiplied by binary splitting (comom --bin -h)\n");
			printf("  --mod            : Exact, modulo word-size primes plus CRT (comom --mod -h: its options)\n");
			printf("  --lld            : Limited load-dependent stations (MU section), as a sum of fixed-rate models\n");
			printf("  -X, --no-perturb : Fail on a singular system instead of the exact fallback\n");
			printf("  -j n             : Threads for the per-prime interpolation tier of the fallback\n");
			printf("  --no-reduce      : Do not fold identical stations or merge proportional classes first\n");
			return 0;
		} else if(argv[i][0] == '-') {
			// Skip unknown options silently
		} else {
			model_file = argv[i];
		}
	}
	
	if(model_file == NULL) {
		printf("USAGE: %s [-l|--log] [-e|--ex] [-g|--nc] [-t|--tput] [-q|--qlen] [-h|--help] [-d|--debug] [-p digit] [-s seed] [-X] [-j n] model.qn\n", argv[0]);
		printf("  -l, --log        : Print only log of normalizing constant as double\n");
		printf("  -e, --ex         : Print exact normalizing constant numerator and denominator\n");
		printf("  -g, --nc         : Print normalizing constant as double\n");
		printf("  -t, --tput       : Print only throughputs, one per row\n");
		printf("  -q, --qlen       : Print only queue lengths, one per row\n");
		printf("  -d, --debug      : Print performance metrics as exact rational numbers\n");
		printf("  -h, --help       : Print this help message\n");
		printf("  -p digit         : Apply perturbation at the specified digit (e.g., -p 5)\n");
		printf("  -s seed          : Set perturbation seed (default: 23000)\n");
		printf("  --safe           : Always exact: comom -X, then other class orders, then ca\n");
		printf("  --bin            : Same output, each class's steps multiplied by binary splitting (comom --bin -h)\n");
		printf("  --mod            : Exact, modulo word-size primes plus CRT (comom --mod -h: its options)\n");
		printf("  --lld            : Limited load-dependent stations (MU section), as a sum of fixed-rate models\n");
		printf("  -X, --no-perturb : Fail on a singular system instead of the exact fallback\n");
		printf("  -j n             : Threads for the per-prime interpolation tier of the fallback\n");
		printf("  --no-reduce      : Do not fold identical stations or merge proportional classes first\n");
		return -1;
	}
	
	if (COMOM_MODEL)
		qnm = COMOM_MODEL;
	else {
		qn_allow_rational_mi = 1;   /* fractional multiplicities (util.h, qn_mult) */
		qnm=(qnmodel*)readmodel(model_file);
		qn_require_closed(qnm, "comom", 0);
	}

	/* Exact reduction first (util/singular.h): fewer stations and classes
	 * in the CoMoM basis, constants of the input model recovered exactly.
	 * Not under -p, which perturbs, nor for the derived models of the
	 * fallback (already reduced). */
	if (!COMOM_CAPTURE && !no_reduce && perturbation_digit == 0) {
		int rc = comom_reduced(qnm, log_output, normconst_output, normconst_g_output,
		                       throughput_output, queue_output, debug_output, no_perturb);
		if (rc != -1) return rc;
	}
	
	// Apply perturbation if requested
	mpz_t scale_factor;
	mpz_init(scale_factor);
	mpz_set_ui(scale_factor, 1);
	
	// Store original values before perturbation for display
	mpz_t** original_L = NULL;
	mpz_t* original_Z = NULL;
	
	if(perturbation_digit > 0) {
		// Store original values before perturbation
		// Check for potential overflow in allocation
		if (qnm->M < 0 || qnm->R < 0 || 
		    qnm->M > SIZE_MAX / sizeof(mpz_t*) || 
		    qnm->R > SIZE_MAX / sizeof(mpz_t)) {
			fprintf(stderr, "Error: Model dimensions too large for allocation\n");
			exit(EXIT_FAILURE);
		}
		size_t r_size = (size_t)qnm->R;
		size_t m_size = (size_t)qnm->M;
		original_L = (mpz_t**)calloc(m_size, sizeof(mpz_t*));
		original_Z = (mpz_t*)calloc(r_size, sizeof(mpz_t));
		for(int i = 0; i < qnm->M; i++) {
			original_L[i] = (mpz_t*)calloc(r_size, sizeof(mpz_t));
			for(int j = 0; j < qnm->R; j++) {
				mpz_init(original_L[i][j]);
				mpz_set(original_L[i][j], qnm->L[i][j]);
			}
		}
		for(int j = 0; j < qnm->R; j++) {
			mpz_init(original_Z[j]);
			mpz_set(original_Z[j], qnm->Z[j]);
		}
		
		// Calculate scale factor: 10^d where d is the perturbation digit
		mpz_set_ui(scale_factor, 10);
		mpz_pow_ui(scale_factor, scale_factor, perturbation_digit);
		
		// For each class, generate a random permutation of 1 to M+1
		int* perm = (int*)calloc(qnm->M + 1, sizeof(int));
		
		for(int j = 0; j < qnm->R; j++) {
			// Generate permutation for class j using seed based on class index
			// Initialize with 1 to M+1
			for(int i = 0; i < qnm->M + 1; i++) {
				perm[i] = i + 1;
			}
			
			// Use a simple linear congruential generator for reproducible randomness
			unsigned int rand_state = perturbation_seed + j * 1000;
			
			// Fisher-Yates shuffle
			for(int i = qnm->M; i > 0; i--) {
				// Generate random number using LCG
				rand_state = rand_state * 1103515245 + 12345;
				int k = (rand_state / 65536) % (i + 1);
				
				// Swap elements i and k
				int temp = perm[i];
				perm[i] = perm[k];
				perm[k] = temp;
			}
			
			// Apply perturbation to L[i][j] for all stations i
			for(int i = 0; i < qnm->M; i++) {
				mpz_mul(qnm->L[i][j], qnm->L[i][j], scale_factor);
				mpz_add_ui(qnm->L[i][j], qnm->L[i][j], perm[i]);
			}
			
			// Apply perturbation to Z[j] using the last element of permutation
			mpz_mul(qnm->Z[j], qnm->Z[j], scale_factor);
			mpz_add_ui(qnm->Z[j], qnm->Z[j], perm[qnm->M]);
		}
		
		free(perm);
		
		if (!log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output) {
			if (auto_perturbation) {
				printf("\nNote: Automatic perturbation applied at digit %d due to singular matrix.\n", perturbation_digit);
			} else {
				printf("\nWarning: Perturbation applied at digit %d. An approximate solution will be computed.\n\n", perturbation_digit);
			}
		}
	}
	
	if (!log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output) {
		if(perturbation_digit > 0) {
			printmodel_with_perturbation(qnm, perturbation_digit, scale_factor, perturbation_seed, original_L, original_Z);
		} else {
			printmodel(qnm);
		}
	}

	/** initializations **/
	nckinit(qnm->M+qnm->R+1,qnm->M); /* declare maximum nck term */

	mpq_vec_t g=NULL;
	mpq_vec_t* g_m=calloc(sizeof(mpq_vec_t),qnm->M+1);
	if (g_m == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for g_m array\n");
		return 1;
	}
	
	// Initialize all g_m arrays to prevent accessing uninitialized memory
	// Use the maximum possible size based on the largest class dimensions
	long int max_cardG = nck(qnm->M+qnm->R-1,qnm->M);
	long int max_cardGk = max_cardG * qnm->M;
	long int max_size = max_cardG + max_cardGk;
	
	for (int i = 0; i <= qnm->M; i++) {
		g_m[i] = mpq_vec(max_size, 0, 1);
		if (g_m[i] == NULL) {
			fprintf(stderr, "Error: Memory allocation failed for g_m[%d]\n", i);
			// Clean up previously allocated
			for (int j = 0; j < i; j++) {
				for (int k = 0; k < max_size; k++) {
					mpq_clear(g_m[j][k]);
				}
				free(g_m[j]);
			}
			free(g_m);
			return 1;
		}
	}
	
	// Storage for marginal normalizing constants G(N-e_r) needed for throughput computation
	mpq_t* marginal_G = (mpq_t*)calloc(qnm->R, sizeof(mpq_t));
	if (marginal_G == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for marginal_G array\n");
		free(g_m);
		return 1;
	}
	for (int i = 0; i < qnm->R; i++) {
		mpq_init(marginal_G[i]);
	}
	
	// Storage for marginal G^k values needed for queue length computation  
	// G^k(N-e_r) for each station k and class r - array [M][R]
	mpq_t** marginal_Gk = (mpq_t**)calloc(qnm->M, sizeof(mpq_t*));
	if (marginal_Gk == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for marginal_Gk array\n");
		free(g_m);
		for (int i = 0; i < qnm->R; i++) {
			mpq_clear(marginal_G[i]);
		}
		free(marginal_G);
		return 1;
	}
	for (int k = 0; k < qnm->M; k++) {
		marginal_Gk[k] = (mpq_t*)calloc(qnm->R, sizeof(mpq_t));
		if (marginal_Gk[k] == NULL) {
			fprintf(stderr, "Error: Memory allocation failed for marginal_Gk[%d]\n", k);
			// Clean up
			for (int j = 0; j < k; j++) {
				for (int r = 0; r < qnm->R; r++) {
					mpq_clear(marginal_Gk[j][r]);
				}
				free(marginal_Gk[j]);
			}
			free(marginal_Gk);
			for (int i = 0; i < qnm->R; i++) {
				mpq_clear(marginal_G[i]);
			}
			free(marginal_G);
			free(g_m);
			return 1;
		}
		for (int r = 0; r < qnm->R; r++) {
			mpq_init(marginal_Gk[k][r]);
		}
	}
	
	// Storage for G_1 (previous iteration's G vector) needed for final class performance measures
	mpq_vec_t g_prev = NULL;

	/* Scaling of think-time classes, as in mom (mom/main.c): the step's
	 * division by n_r gives a class with Z_r > 0 denominators growing like
	 * n_r!, and the gcds that canonicalize them dominate the run.  So such
	 * a class runs on the basis times n_r! (COMOM_SCALED, comom_step), and
	 * the scale is kept across classes: g carries P = prod N_s! over the
	 * finished scaled classes times n_r! of the current one.  A vector
	 * saved at n_r = N_r - j (g_m[j], g_prev, the marginals of class R)
	 * carries P / (N_r (N_r-1) ... (N_r-j+1)).  Removed once, before the
	 * constants are read.  Off under bincomom (COMOM_ADVANCE), whose
	 * binary splitting reads the unscaled step off comom_step. */
	mpq_t P, sf;
	mpq_init(P); mpq_init(sf);
	mpq_set_ui(P, 1, 1);
	int zprev = 0; /* class r-1 ran scaled */
	COMOM_SCALED = 0;

	/* solve the linear system for all classes */
	for(r=1;r<=qnm->R;r++)
	{
	class_start = CPUTIME;

	/* compute Dn */
	Dn=calloc(sizeof(combsrep),1);
	if (Dn == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for Dn at class %d\n", r);
		return 1;
	}
	Dn->n=r;
	Dn->k=qnm->M;
	Dn->card=nck(qnm->M+r-1,qnm->M);
	Dn->combs=(int**)multichoose(Dn->n,Dn->k);
	if (Dn->combs == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for Dn->combs at class %d\n", r);
		return 1;
	}
	for (i=1; i<=Dn->card; i++)
		Dn->combs[i-1][r-1]=0;
	Dn->combs=(int**)sortbynnzpos(Dn->combs,Dn->card,Dn->n);

	n=(int*)int_vec(qnm->R,0); /* current population vector */
	for (s=1;s<=r-1;s++) 
		n[s-1]=qnm->N[s-1];

	long int cardG = nck(qnm->M+r-1,qnm->M);
	if (cardG <= 0) {
		fprintf(stderr, "Error: Invalid cardG value %ld at class %d (overflow or calculation error)\n", cardG, r);
		return 1;
	}
	long int cardGk = cardG*qnm->M;
	if (cardGk <= 0 || cardGk < cardG) {
		fprintf(stderr, "Error: Invalid cardGk value %ld at class %d (overflow or calculation error)\n", cardGk, r);
		return 1;
	} 


	g = (mpq_vec_t) mpq_vec(cardG+cardGk,0,1);
	if (g == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for g vector (size %ld) at class %d\n", cardG+cardGk, r);
		return 1;
	}
	
	mpq_vec_t b1 = (mpq_vec_t) mpq_vec(cardGk,0,1);
	if (b1 == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for b1 vector (size %ld) at class %d\n", cardGk, r);
		return 1;
	}
	mpq_vec_t b1b = (mpq_vec_t) mpq_vec(cardGk,0,1);
	if (b1b == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for b1b vector (size %ld) at class %d\n", cardGk, r);
		return 1;
	}
	mpq_vec_t G = (mpq_vec_t) mpq_vec(cardG,0,1);
	if (G == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for G vector (size %ld) at class %d\n", cardG, r);
		return 1;
	}

	/* g_m[j], saved at n_{r-1} = N_{r-1} - j, carries P / (N_{r-1}!/(N_{r-1}-j)!):
	 * bring every one to P before it seeds class r */
	if (r >= 2 && zprev) {
		int Np = qnm->N[r-2];
		for (int j = 1; j <= qnm->M && j <= Np; j++) {
			mpq_set_ui(sf, 1, 1);
			for (int t = Np-j+1; t <= Np; t++) { mpq_t ft; mpq_init(ft); mpq_set_si(ft, t, 1); mpq_mul(sf, sf, ft); mpq_clear(ft); }
			vec_scale(g_m[j], max_size, sf);
		}
	}
	COMOM_SCALED = !COMOM_ADVANCE && mpz_sgn(qnm->Z[r-1]) != 0;

	/* initialize g */
	if (r==1)
	{
		int* comb=(int*)int_vec(r,0);  // Zero population vector
		// Initialize all elements to 0 first
		for (int idx = 0; idx < cardG + cardGk; idx++) {
			mpq_set_ui(g[idx], 0, 1);
		}
		// Set initial conditions: G(0,m) = 1 for all m
		// m=0 means no queue added (G value)
		// m=1..M means queue m added (G^k values)
		for (i=0;i<=qnm->M;i++) {
			int hash_idx = hash(Dn,comb,i);
			if (hash_idx < 0 || hash_idx > cardG + cardGk) {
				fprintf(stderr, "Error: Invalid hash index %d for i=%d in basis initialization\n", hash_idx, i);
				free(comb);
				return 1;
			}
			mpq_set_si(g[hash_idx-1],1,1);
		}
		free(comb);
	}
	else
	{
		// Create temporary array for hash function with correct size
		int* temp_comb = (int*)calloc(r-1, sizeof(int));
		if (temp_comb == NULL) {
			fprintf(stderr, "Error: Memory allocation failed for temp_comb at class %d\n", r);
			return 1;
		}
		
		for (d=1;d<=Dn->card;d++)
			for (i=0;i<=qnm->M;i++)
			{
				int col=hash(Dn,Dn->combs[d-1],i)-1;
				s=Dn->combs[d-1][r-2];
				
				if (s < 0 || s > qnm->M) {
					fprintf(stderr, "\nError at class %d, d=%d, i=%d:\n", r, d, i);
					fprintf(stderr, "  s = Dn->combs[%d][%d] = %d is out of bounds (should be 0-%d)\n", d-1, r-2, s, qnm->M);
					fprintf(stderr, "  Dn->combs[%d] = [", d-1);
					for (int j = 0; j < r; j++) {
						fprintf(stderr, "%d%s", Dn->combs[d-1][j], j < r-1 ? ", " : "");
					}
					fprintf(stderr, "]\n");
					free(temp_comb);
					return 1;
				}
				
				if (g_m[s] == NULL) {
					fprintf(stderr, "\nError at class %d, d=%d, i=%d:\n", r, d, i);
					fprintf(stderr, "  g_m[%d] is NULL (was never initialized)\n", s);
					fprintf(stderr, "  g_m array status:\n");
					for (int j = 0; j <= qnm->M; j++) {
						fprintf(stderr, "    g_m[%d] = %s\n", j, g_m[j] ? "initialized" : "NULL");
					}
					free(temp_comb);
					return 1;
				}
				
				// Copy first r-1 elements to temp array for hash with Dn_old
				for (int j = 0; j < r-1; j++) {
					temp_comb[j] = Dn->combs[d-1][j];
				}
				temp_comb[r-2] = 0;  // Set the element we're varying to 0
				
				int col_old=hash(Dn_old,temp_comb,i)-1;
				
				// Calculate the old cardG and cardGk for bounds checking
				long int old_cardG = nck(qnm->M+(r-1)-1,qnm->M);
				long int old_cardGk = old_cardG*qnm->M;
				
				if (col_old < 0 || col_old >= old_cardG + old_cardGk) {
					fprintf(stderr, "\nError at class %d, d=%d, i=%d:\n", r, d, i);
					fprintf(stderr, "  col_old = %d is out of bounds (should be 0-%ld)\n", col_old, old_cardG + old_cardGk - 1);
					fprintf(stderr, "  temp_comb = [");
					for (int j = 0; j < r-1; j++) {
						fprintf(stderr, "%d%s", temp_comb[j], j < r-2 ? ", " : "");
					}
					fprintf(stderr, "]\n");
					free(temp_comb);
					return 1;
				}
				
				mpq_set(g[col],g_m[s][col_old]);
			}
		
		free(temp_comb);
	}

	LS* linsys=NULL;
	double setup_start, setup_elapsed;

		/* Save initial g (before any iteration) into g_m if needed.
		 * When N[r] <= M, the inner loop doesn't produce enough saved vectors.
		 * g_m[N[r]] should hold the initial g for class r, corresponding to
		 * population n_r=0.  This matches the MATLAB code's Branch A propagation
		 * equations that carry the initial basis through the full matrix solve. */
		if (r < qnm->R && qnm->N[r-1] <= qnm->M) {
			int idx = qnm->N[r-1];
			mpq_vecdup(g_m[idx], g, cardG+cardGk);
			Dn_old = Dn;
		}

		for (nr=1;nr<=qnm->N[r-1];nr++)
		{
			n[r-1] = nr;	
			step_start = CPUTIME;
			step_elapsed = step_start - t0;
			if (!log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output) {
				printcompact(n,qnm->R,step_elapsed);
			}
	
			if (n[r-1]==1)
			{
				setup_start = CPUTIME;
				int show_progress = !log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output;
				linsys=setupls(Dn, qnm, n, r, setup_start, show_progress);
				
				/* Initialize non-filtered combo fields */
				linsys->A11_lu = NULL;
				linsys->A11_lu_indices = NULL;
				linsys->A11_reduced = NULL;
				linsys->A11_reduced_indices = NULL;
				linsys->pivot_rows = NULL;
				linsys->n_filt_cols = 0;
				linsys->filt_col_map = NULL;
				linsys->n_nf_combos = 0;
				linsys->nf_combo_indices = NULL;
				linsys->nf_col_indices = NULL;

				/* Try BTF first, then direct LU on original A11.
				 * Most models work fine even with non-filtered combos. */
				if (debug_output) {
					fprintf(stderr, "DEBUG r=%d: A11 is %ldx%ld, Dn->card=%d\n", r, cardGk, cardGk, Dn->card);
					for (int ii = 0; ii < (int)cardGk; ii++) {
						fprintf(stderr, "  A11[%d]: ", ii);
						for (int jj = 0; jj < (int)cardGk; jj++)
							gmp_fprintf(stderr, "%Qd ", linsys->A11[ii][jj]);
						fprintf(stderr, "\n");
					}
				}
				linsys->btf = btf_decompose(linsys->A11, Dn, r, qnm->M, cardGk);
				if (!linsys->btf || btf_factorize(linsys->btf) < 0) {
					if (debug_output) fprintf(stderr, "DEBUG r=%d: BTF failed, trying direct LU\n", r);
					if (linsys->btf) { btf_free(linsys->btf); linsys->btf = NULL; }
					linsys->A11_lu = (mpq_mat_t)mpq_matzeros(cardGk, cardGk);
					for (int ii = 0; ii < cardGk; ii++)
						for (int jj = 0; jj < cardGk; jj++)
							mpq_set(linsys->A11_lu[ii][jj], linsys->A11[ii][jj]);
					linsys->A11_lu_indices = mpq_ludcmp(linsys->A11_lu, (int)cardGk);
					if (linsys->A11_lu_indices == NULL) {
						if (debug_output) fprintf(stderr, "DEBUG r=%d: Direct LU failed; A11 singular, refusing\n", r);
						/* Direct LU failed; A11 is truly singular. Refuse like the MoM
						 * solver instead of fabricating an augmented system, which would
						 * yield an incorrect (non-unique) normalizing constant. */
						for (int ii = 0; ii < cardGk; ii++) {
							for (int jj = 0; jj < cardGk; jj++)
								mpq_clear(linsys->A11_lu[ii][jj]);
							free(linsys->A11_lu[ii]);
						}
						free(linsys->A11_lu);
						linsys->A11_lu = NULL;
						goto singular_matrix_detected;
					}
				}
				setup_elapsed = CPUTIME - setup_start;
				
				if (show_progress) {
					printf("\r\033[K");
					printcompact(n,qnm->R,step_elapsed);
					printf(" [Basis setup: %.6f s]", setup_elapsed);
					fflush(stdout);
				}
			}
			/* the last M+1 steps stay here: they feed the next class's
			 * initial basis (g_m) and the final marginals */
			if (nr == 1 && COMOM_ADVANCE && qnm->N[r-1] - (qnm->M + 1) >= 1) {
				long target = qnm->N[r-1] - (qnm->M + 1);
				int adv = COMOM_ADVANCE(linsys, Dn, r, target, g, cardG, cardGk);
				if (adv < 0) goto singular_matrix_detected;
				if (adv > 0) { nr = (int) target; continue; }
			}
			if (comom_step(linsys, Dn, r, nr, g, G, b1, b1b, cardG, cardGk, debug_output) < 0)
				goto singular_matrix_detected;

			/* Save G_1 for final class - MATLAB: G_1=G before G=Gn */
			/* This happens at the LAST iteration of the LAST class */
			if (r == qnm->R && nr == qnm->N[r-1]) {
				// Save current g before overwriting with new values
				if (g_prev == NULL) {
					g_prev = (mpq_vec_t) mpq_vec(cardG+cardGk,0,1);
				}
				if (g_prev != NULL) {
					mpq_vecdup(g_prev, g, cardG+cardGk);
				}
			}

			copy_Gk_in_g(b1,g);
			copy_G_in_g(G,g);

				/* save last M g vectors for initialization of next class */
			if(r<qnm->R && qnm->N[r-1]-nr<=qnm->M)
			{
				int idx = qnm->N[r-1]-nr;
				if (idx < 0 || idx > qnm->M) {
					fprintf(stderr, "Error: Invalid g_m index %d at class %d, nr=%d\n", idx, r, nr);
					return 1;
				}
				// Copy g to g_m[idx] - no need to allocate since already initialized
				mpq_vecdup(g_m[idx],g,cardG+cardGk);
				Dn_old = Dn;
			}
			
			/* Save marginal normalizing constants for performance measures */
			if (r == qnm->R && nr == qnm->N[r-1] - 1) {
				mpq_set(marginal_G[qnm->R-1], g[cardGk]); // G(N-e_R) for class R
				// Save G^k(N-e_R) for each station k
				for (int k = 0; k < qnm->M; k++) {
					mpq_set(marginal_Gk[k][qnm->R-1], g[k]);
				}
			} else if (r == qnm->R && nr == qnm->N[r-1]) {
				int d = 1;
				int * comb = calloc(sizeof(int),r);

				for (int s = 1; s <= r; s++)
					comb[s-1]=Dn->combs[d-1][s-1];

				for (int s = 1; s <= qnm->R-1; s++) {
					comb[s-1]++;

					// Calculate index using hash function - 0 for G values
					int index = hash(Dn, comb, 0) - 1;

					mpq_set(marginal_G[s-1], g[index]);

					// Save G^k values for this class
					for (int k = 1; k <= qnm->M; k++) {
						index = hash(Dn, comb, k) - 1;
						// Print all contents of marginal_G and marginal_Gk
						mpq_set(marginal_Gk[k-1][s-1], g[index]);
					}
					comb[s-1]--;
				}
				free(comb);

				// For final class R, save penultimate basis for debug output
				// Free existing allocation
				//for (int t=0; t<cardG+cardGk; t++) mpq_clear(g_m[1][t]);
				//free(g_m[1]);
				//g_m[1] = mpq_vec(cardG+cardGk,0,1);
				//mpq_vecdup(g_m[1], g, cardG+cardGk);
			}
		}

		/* N_R = 0: the loop above never ran, so the marginals of classes
		 * 1..R-1 were never extracted.  g still holds the class-R basis at
		 * n_R = 0, i.e. G(N - comb) with N = (N_1..N_{R-1},0), which is
		 * exactly the population the extraction above reads at nr = N_R. */
		if (r == qnm->R && qnm->N[r-1] == 0) {
			int * comb = calloc(sizeof(int),r);
			for (int s = 1; s <= r; s++)
				comb[s-1]=Dn->combs[0][s-1];
			for (int s = 1; s <= qnm->R-1; s++) {
				comb[s-1]++;
				int index = hash(Dn, comb, 0) - 1;
				mpq_set(marginal_G[s-1], g[index]);
				for (int k = 1; k <= qnm->M; k++) {
					index = hash(Dn, comb, k) - 1;
					mpq_set(marginal_Gk[k-1][s-1], g[index]);
				}
				comb[s-1]--;
			}
			free(comb);
		}
		/* A class with no jobs has zero throughput and queue length; its
		 * basis slot G(N-e_s) is an unreachable population. */
		if (r == qnm->R) {
			for (int s = 1; s <= qnm->R-1; s++) {
				if (qnm->N[s-1] != 0) continue;
				mpq_set_ui(marginal_G[s-1], 0, 1);
				for (int k = 0; k < qnm->M; k++)
					mpq_set_ui(marginal_Gk[k][s-1], 0, 1);
			}
		}
		if (COMOM_SCALED)
			for (int t = 2; t <= qnm->N[r-1]; t++) { mpq_set_si(sf, t, 1); mpq_mul(P, P, sf); }
		zprev = COMOM_SCALED;
		COMOM_SCALED = 0;
		class_elapsed = CPUTIME - class_start;

		if (!log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output) {
			printf(" (Class %d: %.6f s)\n", r, class_elapsed);
		}	
	}
	/* remove the scale: g and the marginals of classes 1..R-1 carry P;
	 * g_prev and the class-R marginals, saved at N_R - 1, carry P / N_R */
	if (mpz_cmp_ui(mpq_numref(P), 1) != 0) {
		int R = qnm->R, M = qnm->M;
		long int fGk = nck(M+R-1,M)*M, fG = nck(M+R-1,M);
		mpq_inv(sf, P);
		vec_scale(g, fG+fGk, sf);
		for (int s2 = 0; s2 < R-1; s2++) {
			mpq_mul(marginal_G[s2], marginal_G[s2], sf);
			for (int k = 0; k < M; k++) mpq_mul(marginal_Gk[k][s2], marginal_Gk[k][s2], sf);
		}
		if (zprev && qnm->N[R-1] > 0) { mpq_set_si(P, qnm->N[R-1], 1); mpq_mul(sf, sf, P); }
		if (g_prev) vec_scale(g_prev, fG+fGk, sf);
		mpq_mul(marginal_G[R-1], marginal_G[R-1], sf);
		for (int k = 0; k < M; k++) mpq_mul(marginal_Gk[k][R-1], marginal_Gk[k][R-1], sf);
	}
	mpq_clear(P); mpq_clear(sf);
	if (!log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output) {
		printf("\n");
	}



	// Print performance indices
	mpf_t fval;
	mpf_init(fval);
	
	// G(N) is stored at position cardGk in the g vector
	// The first cardGk elements are G^k values, followed by cardG elements which are G values
	long int finalCardGk = nck(qnm->M+qnm->R-1,qnm->M)*qnm->M;
	mpq_t G_total;
	mpq_init(G_total);
	mpq_set(G_total, g[finalCardGk]);

	if (COMOM_CAPTURE) {
		/* the constants the report below reads, in the SG_NRES layout */
		int R = qnm->R, M = qnm->M;
		mpq_set(COMOM_CAPTURE[0], G_total);
		for (int s = 0; s < R; s++) {
			bool last = (s == R-1) && g_prev != NULL;
			mpq_set(COMOM_CAPTURE[1+s], last ? g_prev[finalCardGk] : marginal_G[s]);
			for (int k = 0; k < M; k++)
				mpq_set(COMOM_CAPTURE[SG_IDX_GK(R,k,s)], last ? g_prev[k] : marginal_Gk[k][s]);
			if (qnm->N[s] == 0) {
				mpq_set_ui(COMOM_CAPTURE[1+s], 0, 1);
				for (int k = 0; k < M; k++) mpq_set_ui(COMOM_CAPTURE[SG_IDX_GK(R,k,s)], 0, 1);
			}
		}
		mpq_clear(G_total);
		return 0;
	}
	
	mpf_set_q(fval, G_total);
	double logG = log(mpf_get_d(fval));
	
	// Apply scaling correction to G if perturbation was used
	mpq_t G_scaled;
	mpq_init(G_scaled);
	mpq_set(G_scaled, G_total);
	
	if (mpz_cmp_ui(scale_factor, 1) > 0) {
		// G needs to be divided by scale_factor^Ntot
		int Ntot = 0;
		for (int j = 0; j < qnm->R; j++) {
			Ntot += qnm->N[j];
		}
		mpz_t scale_power;
		mpz_init(scale_power);
		mpz_pow_ui(scale_power, scale_factor, Ntot);
		mpq_t divisor;
		mpq_init(divisor);
		mpq_set_z(divisor, scale_power);
		mpq_div(G_scaled, G_scaled, divisor);
		mpq_clear(divisor);
		mpz_clear(scale_power);
	}
	
	mpf_set_q(fval, G_scaled);
	/* log(mpf_get_d) is kept whenever G fits a double so the output stays
	 * byte-identical to the other solvers; beyond ~1e308 it would print
	 * inf, so the exact rational is used instead (as comommod does). */
	{
		double dG = mpf_get_d(fval);
		logG = (dG > 0.0 && !isinf(dG)) ? log(dG) : mpq_log(G_scaled);
	}
	
	if (log_output) {
		printf("%.15e\n", logG);
	} else if (normconst_output) {
		// Print exact numerator and denominator
		mpq_canonicalize(G_scaled);
		mpz_t num, den;
		mpz_init(num);
		mpz_init(den);
		mpq_get_num(num, G_scaled);
		mpq_get_den(den, G_scaled);
		gmp_printf("%Zd\n", num);
		gmp_printf("%Zd\n", den);
		mpz_clear(num);
		mpz_clear(den);
	} else if (normconst_g_output) {
		// Print normalizing constant as double
		printf("%.15e\n", mpf_get_d(fval));
	} else if (throughput_output) {
		// Print only throughputs, one per row
		mpq_t X_r;
		mpq_init(X_r);
		for (int r = 1; r <= qnm->R; r++) {
			// Use the same logic as in normal output mode
			if (r < qnm->R) {
				// For classes s=1 to R-1: use marginal_G[r-1]
				mpq_div(X_r, marginal_G[r-1], G_total);
			} else {
				// For final class R: use g_prev if available
				if (g_prev != NULL) {
					long int finalCardGk = nck(qnm->M + qnm->R - 1, qnm->M) * qnm->M;
					mpq_div(X_r, g_prev[finalCardGk], G_total);
				} else {
					// Fallback if g_prev not available
					mpq_div(X_r, marginal_G[r-1], G_total);
				}
			}
			
			// Apply scaling correction if perturbation was used
			mpq_t X_scaled;
			mpq_init(X_scaled);
			mpq_set(X_scaled, X_r);
			if (mpz_cmp_ui(scale_factor, 1) > 0) {
				mpq_t multiplier;
				mpq_init(multiplier);
				mpq_set_z(multiplier, scale_factor);
				mpq_mul(X_scaled, X_scaled, multiplier);
				mpq_clear(multiplier);
			}
			mpf_set_q(fval, X_scaled);
			printf("%.15e\n", mpf_get_d(fval));
			mpq_clear(X_scaled);
		}
		mpq_clear(X_r);
	} else if (queue_output) {
		// Print queue lengths, all classes for same queue on same row
		mpq_t Q_kr, tmp, tmp2;
		mpq_init(Q_kr);
		mpq_init(tmp);
		mpq_init(tmp2);
		for (int k = 1; k <= qnm->M; k++) {
			for (int r = 1; r <= qnm->R; r++) {
				// Check if the original demand was 0.0
				mpz_t original_L_value;
				mpz_init(original_L_value);
				mpz_tdiv_q(original_L_value, qnm->L[k-1][r-1], scale_factor);
				
				if (mpz_cmp_ui(original_L_value, 0) == 0) {
					// Original demand was 0, so Q should be 0
					mpq_set_ui(Q_kr, 0, 1);
				} else {
					// Q[k,r] = L[k,r] * G^k(N-e_r) / G(N)
					mpq_set_z(tmp, qnm->L[k-1][r-1]);
					
					if (r < qnm->R) {
						// For classes s=1 to R-1: use the saved marginal_Gk values
						mpq_mul(tmp2, marginal_Gk[k-1][r-1], tmp);
						mpq_div(Q_kr, tmp2, G_total);
					} else {
						// For final class R: use g_prev if available
						if (g_prev != NULL) {
							// G^k(N) for station k is at position (k-1) in g_prev
							int gk_position = (k-1);
							mpq_mul(tmp2, g_prev[gk_position], tmp);
							mpq_div(Q_kr, tmp2, G_total);
						} else {
							// Fallback if g_prev not available
							mpq_mul(tmp2, marginal_Gk[k-1][r-1], tmp);
							mpq_div(Q_kr, tmp2, G_total);
						}
					}
				}
				
				mpz_clear(original_L_value);
				
				// Multiply by the multiplicity mi[k-1] for station k
				if (qnm->mi[k-1] != qn_mden(qnm)) {
					mpq_t mi_q;
					mpq_init(mi_q);
					qn_mult(mi_q, qnm, k-1, 0);   /* mi/mden (util.h) */
					mpq_mul(Q_kr, Q_kr, mi_q);
					mpq_clear(mi_q);
				}
				
				mpf_set_q(fval, Q_kr);
				printf("%.15e", mpf_get_d(fval));
				if (r < qnm->R) printf(" ");
			}
			printf("\n");
		}
		mpq_clear(Q_kr);
		mpq_clear(tmp);
		mpq_clear(tmp2);
	} else {
		printf("========== Performance Metrics ==========\n");
		
		if (debug_output) {
			// Print exact rational G, omit log(G) in debug mode
			gmp_printf("G = %Qd\n", G_scaled);
		} else {
			// Print double G and log(G)
			printf("G = %.15e\n", mpf_get_d(fval));
			printf("log(G) = %.15e\n", logG);
		}
		
		// Compute exact throughputs using stored marginal normalizing constants
		// X[r] = G(N-e_r) / G(N)
		// For classes 1 to R-1, compute G(N-e_r) from the final basis
		// We need to search the final g vector for the right normalizing constants
		// The final basis has all combinations with total population N
		
		// For classes 1 to R-1, we need G(N-e_r) from the final basis
		// The challenge is that in multi-class models, the g vector contains
		// normalizing constants for different queue population distributions,
		// not directly for class populations.
		// 
		// The combinations are sorted by number of zeros (more zeros first),
		// then by leftmost zero position. We need to find the right combination
		// that represents N-e_r for each class.
		
		printf("\nX (throughputs):\n");
		mpq_t X_r;
		mpq_init(X_r);
		
		for (r = 1; r <= qnm->R; r++) {
			// Compute exact throughput using MATLAB approach
			if (r < qnm->R) {
				// For classes s=1 to R-1: X(s) = G(hash(N,oner(N,s),0+1))/ G(hash(N,N,0+1))
				// 
				// TODO: For classes 1 to R-1, need to extract G(N-e_r) from final basis
				// Currently using marginal_G which was saved at wrong population for multi-class
				mpq_div(X_r, marginal_G[r-1], G_total);
			} else {
				// For final class R: X(R) = G_1(hash(N,N,0+1))/ G(hash(N,N,0+1))
				// G_1 is the g vector from iteration N[R]-1, use its G(N) value
				if (g_prev != NULL) {
					long int finalCardGk = nck(qnm->M + qnm->R - 1, qnm->M) * qnm->M;
					// G(N) is at position finalCardGk in g_prev
					
					
					mpq_div(X_r, g_prev[finalCardGk], G_total);
				} else {
					// Fallback if g_prev not available
					mpq_div(X_r, marginal_G[r-1], G_total);
				}
			}
			
			// Apply scaling correction: X[r] needs to be multiplied by scale_factor
			mpq_t X_scaled;
			mpq_init(X_scaled);
			mpq_set(X_scaled, X_r);
			
			if (mpz_cmp_ui(scale_factor, 1) > 0) {
				mpq_t multiplier;
				mpq_init(multiplier);
				mpq_set_z(multiplier, scale_factor);
				mpq_mul(X_scaled, X_scaled, multiplier);
				mpq_clear(multiplier);
			}
			
			if (debug_output) {
				// Print exact rational throughputs
				gmp_printf("X[%d] = %Qd\n", r, X_scaled);
			} else {
				// Print double throughputs
				mpf_set_q(fval, X_scaled);
				printf("X[%d] = %.15e\n", r, mpf_get_d(fval));
			}
			mpq_clear(X_scaled);
		}
		
		
		// Compute queue lengths Q[k,r] = L[k,r] * G^k_r(N-e_r) / G(N)
		printf("\nQ (mean queue lengths):\n");
		
		mpq_t Q_kr, tmp, tmp2, total_q;
		mpq_init(Q_kr);
		mpq_init(tmp);
		mpq_init(tmp2);
		
		for (int k = 1; k <= qnm->M; k++) {
			printf("Q[%d] =", k);
			mpq_init(total_q);
			mpq_set_ui(total_q, 0, 1);
			
			for (r = 1; r <= qnm->R; r++) {
				// Check if the original demand was 0.0
				mpz_t original_L_value;
				mpz_init(original_L_value);
				mpz_tdiv_q(original_L_value, qnm->L[k-1][r-1], scale_factor);
				
				if (mpz_cmp_ui(original_L_value, 0) == 0) {
					// Original demand was 0, so Q should be 0
					mpq_set_ui(Q_kr, 0, 1);
				} else {
					// Compute queue lengths using MATLAB approach
					mpq_set_z(tmp, qnm->L[k-1][r-1]);
					
					if (r < qnm->R) {
						// For classes s=1 to R-1: Q(k,s) = L(k,s)*G(hash(N,oner(N,s),k+1))/ G(hash(N,N,0+1))
						// Use the saved marginal_Gk values for station k and class r
						mpq_mul(tmp2, marginal_Gk[k-1][r-1], tmp);
						mpq_div(Q_kr, tmp2, G_total);
					} else {
						// For final class R: Q(k,R) = L(k,R)*G_1(hash(N,N,k+1))/ G(hash(N,N,0+1))
						// Use g_prev (G_1) at position corresponding to G^k(N)
						if (g_prev != NULL) {
							// G^k(N) for station k is at position (k-1) in g_prev
							// The first M elements of g_prev are G^1(N), G^2(N), ..., G^M(N)
							int gk_position = (k-1);
							mpq_mul(tmp2, g_prev[gk_position], tmp);
							mpq_div(Q_kr, tmp2, G_total);
						} else {
							// Fallback if g_prev not available
							mpq_mul(tmp2, marginal_Gk[k-1][r-1], tmp);
							mpq_div(Q_kr, tmp2, G_total);
						}
					}
				}
				
				mpz_clear(original_L_value);
				
				// Multiply by the multiplicity mi[k-1] for station k
				if (qnm->mi[k-1] != qn_mden(qnm)) {
					mpq_t mi_q;
					mpq_init(mi_q);
					qn_mult(mi_q, qnm, k-1, 0);   /* mi/mden (util.h) */
					mpq_mul(Q_kr, Q_kr, mi_q);
					mpq_clear(mi_q);
				}
				mpq_add(total_q, total_q, Q_kr);
				
				if (debug_output) {
					// Print exact rational queue lengths
					printf("\t");
					gmp_printf("%Qd", Q_kr);
				} else {
					// Print double queue lengths
					mpf_set_q(fval, Q_kr);
					printf("\t%.15e", mpf_get_d(fval));
				}
			}
			
			if (debug_output) {
				printf("\t(total: ");
				gmp_printf("%Qd", total_q);
				printf(")\n");
			} else {
				mpf_set_q(fval, total_q);
				printf("\t(total: %.15e)\n", mpf_get_d(fval));
			}
			mpq_clear(total_q);
		}
		
		mpq_clear(Q_kr);
		mpq_clear(tmp);
		mpq_clear(tmp2);
		
		printf("=========================================\n");
		t1=CPUTIME;
		printf("Elapsed time (CoMoM): %g s\n",t1-t0);
		
		mpq_clear(X_r);
	}
	
	mpq_clear(G_total);
	mpq_clear(G_scaled);
	mpf_clear(fval);
	
	
	// Cleanup marginal_G array
	for (int i = 0; i < qnm->R; i++) {
		mpq_clear(marginal_G[i]);
	}
	free(marginal_G);
	
	// Cleanup marginal_Gk 2D array [M][R]
	for (int k = 0; k < qnm->M; k++) {
		for (int r = 0; r < qnm->R; r++) {
			mpq_clear(marginal_Gk[k][r]);
		}
		free(marginal_Gk[k]);
	}
	free(marginal_Gk);
	
	// Cleanup g_m arrays
	for (int i = 0; i <= qnm->M; i++) {
		if (g_m[i]) {
			for (int k = 0; k < max_size; k++) {
				mpq_clear(g_m[i][k]);
			}
			free(g_m[i]);
		}
	}
	free(g_m);
	
	mpz_clear(scale_factor);
	return 0;

singular_matrix_detected:
	if (COMOM_CAPTURE) return 1;     /* derived model of the fallback below */
	if (!auto_perturbation && perturbation_digit == 0) {
		// -X: exact-only probe for bin/comom --safe, fail fast
		if (no_perturb) {
			fprintf(stderr, "\nError: Model cannot be solved exactly by the CoMoM solver.\n");
			fprintf(stderr, "The system of equations is singular; -X suppresses the singular fallback.\n");
			mpz_clear(scale_factor);
			return 1;
		}
		/* Singular CoMoM system: solve it exactly through other class
		 * orders, merged stations or classes, or interpolation of the
		 * exact limit of a perturbation (util/singular.h), as mom and
		 * comommod do.  This replaces the earlier automatic perturbation
		 * at digit 20 (approximate, and no answer at all for -e). */
		mpz_clear(scale_factor);
		return comom_fallback(qnm, log_output, normconst_output, normconst_g_output,
		                      throughput_output, queue_output, debug_output);
	}
	{
		// Manual perturbation was used but still singular
		fprintf(stderr, "\nError: Model is still singular even with perturbation at digit %d.\n", perturbation_digit);
		fprintf(stderr, "Please try running manually with a different perturbation digit.\n");
		fprintf(stderr, "\nExample invocations:\n");
		fprintf(stderr, "  %s %s -p 25     # Apply perturbation at 25th digit\n", argv[0], model_file);
		fprintf(stderr, "  %s %s -p 30     # Apply perturbation at 30th digit\n", argv[0], model_file);
		fprintf(stderr, "  %s %s -p 15 -s 12345  # Different perturbation at 15th digit with custom seed\n\n", argv[0], model_file);
		mpz_clear(scale_factor);
		return 1;
	}
}


/* ---- exact fallback for singular models (util/singular.h) ---- */

/* Exact CoMoM solve of a derived model: the exported constants go to out[]
 * instead of being printed.  0 on success, 1 if its system is singular. */
static int comom_sg_direct(qnmodel* q, mpq_t* out, void* ctx)
{
	char a0[] = "comom", a1[] = "-e", a2[] = "(derived model)";
	char* av[] = { a0, a1, a2, NULL };
	qnmodel* saved = qnm;
	int rc;
	(void)ctx;
	COMOM_CAPTURE = out; COMOM_MODEL = q;
	rc = comom_main(3, av);
	COMOM_CAPTURE = NULL; COMOM_MODEL = NULL;
	qnm = saved;
	return rc == 0 ? 0 : 1;
}

static void put_double(const mpq_t q, mpf_t f) { mpf_set_q(f, q); printf("%.15e", mpf_get_d(f)); }

/* X_r = G(N-1_r)/G and Q_kr = m_k L_kr G^{+k}(N-1_r)/G, as comom forms them */
static void sg_measure(qnmodel* q, mpq_t* ex, int k, int r, mpq_t out)
{
	int R = q->R;
	if (k < 0) { mpq_div(out, ex[1+r], ex[0]); return; }
	if (mpz_sgn(q->L[k][r]) == 0) { mpq_set_ui(out, 0, 1); return; }
	mpq_t w; mpq_init(w);
	mpq_div(out, ex[SG_IDX_GK(R,k,r)], ex[0]);
	mpq_set_z(w, q->L[k][r]); mpq_mul(out, out, w);
	qn_mult(w, q, k, 0);  mpq_mul(out, out, w);
	mpq_clear(w);
}

static int comom_fallback(qnmodel* q, bool log_output, bool normconst_output, bool normconst_g_output,
                          bool throughput_output, bool queue_output, bool debug_output)
{
	int nres = SG_NRES(q);
	mpq_t* ex = sg_mpq_arr(nres);
	char tier[256];
	/* Tier 4 runs on comommod's engine: the Ntot+1 perturbed solves of
	 * interpolation done over Q would each be a full exact CoMoM solve with
	 * long rationals, while per prime in Z/p they are word-size
	 * recursions, combined by CRT into the same exact value. */
	comommod_config(COMOM_THREADS, 61, 0, 0, 0);
	sg_ops ops = { comom_sg_direct, qn_mden(q) > 1 ? NULL : comommod_interp, NULL, qn_mden(q) > 1 ? "" : " per prime" };
	sg_qn_fix_nt(q);
	int rc = sg_solve_tiered(q, ex, tier, sizeof tier, &ops, 1);
	if (rc != 0) {
		fprintf(stderr, "\nError: the CoMoM system is singular for this model, and every exact fallback\n"
		                "failed (other class orders, merged stations or classes, interpolation).\n"
		                "The normalizing constant may be zero or undefined; bin/ca solves any\n"
		                "well-posed model by convolution.  -p digit gives a perturbed approximation.\n");
		sg_mpq_arr_free(ex, nres);
		return 1;
	}
	fprintf(stderr, "comom: singular CoMoM system, solved exactly via %s\n", tier);
	char head[300];
	snprintf(head, sizeof head, "Singular CoMoM system, solved exactly via %s", tier);
	comom_print(q, ex, head, log_output, normconst_output, normconst_g_output,
	            throughput_output, queue_output, debug_output);
	sg_mpq_arr_free(ex, nres);
	return 0;
}

/* Print the measures of q from its exported constants ex[], in comom's
 * formats; head is the route line of the full report. */
static void comom_print(qnmodel* q, mpq_t* ex, const char* head, bool log_output, bool normconst_output,
                        bool normconst_g_output, bool throughput_output, bool queue_output, bool debug_output)
{
	int R = q->R, M = q->M, k, r;
	bool report = !log_output && !normconst_output && !normconst_g_output && !throughput_output && !queue_output;
	mpf_t f; mpf_init(f);
	mpq_t v, tot; mpq_init(v); mpq_init(tot);
	if (log_output)
		printf("%.15e\n", mpq_log(ex[0]));
	else if (normconst_output)
		gmp_printf("%Zd\n%Zd\n", mpq_numref(ex[0]), mpq_denref(ex[0]));
	else if (normconst_g_output) { put_double(ex[0], f); printf("\n"); }
	else if (throughput_output)
		for (r = 0; r < R; r++) { sg_measure(q, ex, -1, r, v); put_double(v, f); printf("\n"); }
	else if (queue_output)
		for (k = 0; k < M; k++) {
			for (r = 0; r < R; r++) {
				sg_measure(q, ex, k, r, v); put_double(v, f);
				if (r < R-1) printf(" ");
			}
			printf("\n");
		}
	else if (report) {
		printf("\n%s\n", head);
		printf("\n========== Performance Metrics ==========\n");
		if (debug_output) gmp_printf("G = %Qd\n", ex[0]);
		else {
			printf("G = "); put_double(ex[0], f); printf("\n");
			printf("log(G) = %.15e\n", mpq_log(ex[0]));
		}
		printf("\nX (throughputs):\n");
		for (r = 0; r < R; r++) {
			sg_measure(q, ex, -1, r, v);
			if (debug_output) gmp_printf("X[%d] = %Qd\n", r+1, v);
			else { printf("X[%d] = ", r+1); put_double(v, f); printf("\n"); }
		}
		printf("\nQ (mean queue lengths):\n");
		for (k = 0; k < M; k++) {
			printf("Q[%d] =", k+1);
			mpq_set_ui(tot, 0, 1);
			for (r = 0; r < R; r++) {
				sg_measure(q, ex, k, r, v);
				mpq_add(tot, tot, v);
				if (debug_output) gmp_printf("\t%Qd", v);
				else { printf("\t"); put_double(v, f); }
			}
			if (debug_output) gmp_printf("\t(total: %Qd)\n", tot);
			else { printf("\t(total: "); put_double(tot, f); printf(")\n"); }
		}
		printf("=========================================\n");
		t1 = CPUTIME;
		printf("Elapsed time (CoMoM): %.6f s\n", t1-t0);
	}
	mpq_clear(v); mpq_clear(tot); mpf_clear(f);
}

/* Exact reduction before the solve (util/singular.h): stations with
 * identical demand rows folded, classes with proportional demands and
 * think times aggregated, the smaller model solved and its constants
 * mapped back.  -1 if nothing reduces, else the exit code. */
static int comom_reduced(qnmodel* q, bool log_output, bool normconst_output, bool normconst_g_output,
                         bool throughput_output, bool queue_output, bool debug_output, bool no_perturb)
{
	int nres = SG_NRES(q);
	mpq_t* ex = sg_mpq_arr(nres);
	char tier[256];
	if (!no_perturb) comommod_config(COMOM_THREADS, 61, 0, 0, 0);
	sg_ops ops = { comom_sg_direct, qn_mden(q) > 1 ? NULL : comommod_interp, NULL, qn_mden(q) > 1 ? "" : " per prime" };
	sg_qn_fix_nt(q);
	int rc = sg_solve_reduced(q, ex, tier, sizeof tier, &ops, !no_perturb);
	if (rc == -1) { sg_mpq_arr_free(ex, nres); return -1; }
	if (rc != 0) {
		if (no_perturb)
			fprintf(stderr, "\nError: Model cannot be solved exactly by the CoMoM solver.\n"
			                "The system of equations of the reduced model is singular; -X suppresses the singular fallback.\n");
		else
			fprintf(stderr, "\nError: the CoMoM system of the reduced model is singular, and every exact fallback failed.\n"
			                "bin/ca solves any well-posed model by convolution.\n");
		sg_mpq_arr_free(ex, nres);
		return 1;
	}
	fprintf(stderr, "comom: solved the reduced model (%s)\n", tier);
	char head[300];
	snprintf(head, sizeof head, "Solved the exactly reduced model (%s)", tier);
	comom_print(q, ex, head, log_output, normconst_output, normconst_g_output,
	            throughput_output, queue_output, debug_output);
	sg_mpq_arr_free(ex, nres);
	return 0;
}

int comommod_main(int argc, char** argv);   /* --mod: comommod/main.c, linked as cli.o */
int bincomom_main(int argc, char** argv);   /* --bin: bincomom/main.c, linked as bincomom.o */

/* --safe: always exact, by the tiers of util/safe_tiers.h (plain comom -X, then
 * comom -X over class orders, then exact convolution); was bin/comom --safe */
#include "safe_tiers.h"
static const safe_cfg SAFE_CFG = {
	.name         = "comom --safe",
	.solver       = "comom",
	.solver_flags = "-X",     /* skip comom's own exact fallback: the tiers here decide */
	.probe_flags  = "-e -X",  /* cheap exact-only probe: fails at once if singular */
	.fallback     = "ca",
	.permuted_flags = "-t -q -d", /* indexed by class; -d also remaps the text report */
	.usage =
	  "  CoMoM that always returns the exact answer, via the hybrid\n"
	  "  MVA/CoMoM of TSE'09 Appendix A: plain CoMoM, then CoMoM with a\n"
	  "  permuted class order, then exact convolution for genuine\n"
	  "  loading degeneracies.\n"
};

/* --prob: marginal probabilities on this basis, procomom/ (util/prob.h) */
#include "prob.h"
int procomom_main(int argc, char** argv);

#include "bin.h"

/* --lld: limited load-dependent stations as a sum of fixed-rate models, each
 * solved by this solver (util/lld.h) */
#include "lld.h"
static void comom_lld_config(int threads, int no_perturb) { COMOM_THREADS = threads; if (!no_perturb) comommod_config(threads, 61, 0, 0, 0); }
/* --lld --mod: each piece through comommod's engine */
static lld_engopt LLD_EO = LLD_ENGOPT_INIT;
static int comom_lld_mod_opt(int argc, char** argv, int* i) { return lld_engopt_parse(&LLD_EO, argc, argv, i, comommod_apriori); }
static void comom_lld_mod_config(int threads, int no_perturb)
{
	(void) no_perturb;
	comommod_config(threads, LLD_EO.primebits, LLD_EO.nwitness, LLD_EO.use_bounded, LLD_EO.denbits < 0 ? 0 : LLD_EO.denbits);
}
static void comom_lld_mod_report(void)
{
	long p, u; unsigned long b;
	if (!LLD_EO.stats) return;
	comommod_stats(&p, &u, &b);
	fprintf(stderr, "comom --mod --lld: %ld primes, %ld unlucky, last modulus %lu bits\n", p, u, b);
}
static const lld_cfg LLD_MOD = { "comom --mod", comommod_solve_direct, comommod_interp, " per prime", comom_lld_mod_config, 0, 1,
                                 NULL, comom_lld_mod_opt, NULL, comom_lld_mod_report, LLD_ENGOPT_USAGE };
static const lld_cfg LLD_CFG = { "comom", comom_sg_direct, comommod_interp, " per prime", comom_lld_config, 0, 1, &LLD_MOD };

int main(int argc, char**argv)
{
	{ int rc = lld_dispatch(&LLD_CFG, argc, argv); if (rc != LLD_NONE) return rc; }
	{ int rc = bin_dispatch(argc, argv, bincomom_main); if (rc != BIN_NONE) return rc; }
	{ int rc = prob_dispatch(argc, argv, procomom_main); if (rc != PROB_NONE) return rc; }
	{ int rc = safe_dispatch(&SAFE_CFG, argc, argv); if (rc != SAFE_NONE) return rc; }
	for (int a = 1; a < argc; a++) if (!strcmp(argv[a], "--mod")) return comommod_main(argc, argv);
	return comom_main(argc, argv);
}
