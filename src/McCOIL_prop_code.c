#include <R.h>
#include <Rmath.h>
#include <stdio.h>

// THE REAL McCOIL proportional model. Each sample has M strains with
// proportions w ~ Dirichlet(1) shared by all of its loci; each strain carries
// one allele per locus; the true allele-1 fraction at a locus is
// S = sum_m w_m * a_mj.
//
// Allele prior (mode): 0 treats strains as independent Bernoulli(P_j) draws.
// 1 and 2 make a host's strains exchangeable with pattern probability
// B(tP + c, tQ + M - c) / B(tP, tQ) for c allele-1 strains among M,
// t = (1 - r) / r, so r is the chance two strains of one host are IBD at a
// locus; r = 0 recovers mode 0. Mode 1 estimates one r for the population;
// mode 2 one r per sample, r_i = rmax * u_i with u_i ~ Beta(a, b) and
// log a, log b ~ Normal(0, 1). wmin > 0 truncates the Dirichlet(1) weights to
// w >= wmin, renormalised so it does not itself favour fewer strains.

#define MAX_ENUM 10  // COI moves sum over all 2^M allele subsets up to this M

static int g_k, g_mode;
static double *g_A1, *g_A2, *g_P, *g_S, *g_L, *g_sum, *g_t, *g_th;
static int *g_cnt;
static char *g_a;
static double g_err, g_rho, g_pout, g_tau, g_minreads;
static double g_lp, g_lq;  // log(pout), log(1 - pout), refreshed whenever pout changes
static double *g_tab, *g_mx, *g_z;  // per-locus subset terms kept from the proposed state

static void set_pout(double v) {
  g_pout = v;
  g_lp = log(v);
  g_lq = log(1 - v);
}

static double logsumexp2(double x, double y) {
  double m = x > y ? x : y;
  return m + log(exp(x - m) + exp(y - m));
}

// Log likelihood of one locus's read counts given the true fraction S. A
// detected minor allele scores the observed fraction against
// Normal(S, binomial + rho * S(1-S)) mixed with a uniform outlier of weight
// pout; an absent allele scores the probability of falling below the
// detection limit tau. Negative counts mark a missing locus.
static double llobs(double a1, double a2, double S) {
  if (a1 < 0 || a2 < 0 || a1 + a2 == 0) return 0.0;
  if (S < 0) S = 0;
  if (S > 1) S = 1;
  double nn = a1 + a2, p = S * (1 - g_err) + (1 - S) * g_err;
  double sd = sqrt(p * (1 - p) / nn + g_rho * S * (1 - S));
  if (a1 == 0 || a2 == 0) {
    double tau = g_tau > g_minreads / nn ? g_tau : g_minreads / nn;
    double pabs = a1 == 0 ? p : 1 - p;
    return logsumexp2(g_lq + pnorm(tau, pabs, sd, 1, 1), g_lp + log(tau));
  }
  // log Normal density written as Rmath's dnorm computes it
  double z = (a1 / nn - p) / sd;
  return logsumexp2(g_lq + -(M_LN_SQRT_2PI + 0.5 * z * z + log(sd)), g_lp);
}

// log prior of one allele pattern with c allele-1 strains among M
static double lpat(double th, double P, int c, int M) {
  double tp = th * P, tq = th * (1 - P), s = 0;
  int x;
  for (x = 0; x < c; x++) s += log(tp + x);
  for (x = 0; x < M - c; x++) s += log(tq + x);
  for (x = 0; x < M; x++) s -= log(th + x);
  return s;
}

// log prior of allele x for one strain given c allele-1 strains among m others
static double lpred(double th, double P, int c, int m, int x) {
  if (g_mode == 0) return x ? log(P) : log(1 - P);
  return x ? log((th * P + c) / (th + m)) : log((th * (1 - P) + m - c) / (th + m));
}

// log normaliser of Dirichlet(1) truncated to all weights >= wmin
static double lztr(int M, double wmin) { return wmin > 0 ? (M - 1) * log(1 - M * wmin) : 0; }

#define W(i, m) w[(size_t)(i) * maxM + (m)]
#define AL(i, m, j) g_a[((size_t)(i) * maxM + (m)) * g_k + (j)]
#define D1(i, j) g_A1[(size_t)(i) * g_k + (j)]
#define D2(i, j) g_A2[(size_t)(i) * g_k + (j)]

// Log likelihood of sample i with alleles summed out (M <= MAX_ENUM). With
// keep set, each locus's subset terms are saved for marg_draw().
static double marg(int i, int M, const double *wi, int keep) {
  int ns = 1 << M, s, j, c;
  double lp[MAX_ENUM + 1];
  g_sum[0] = 0;
  g_cnt[0] = 0;
  for (s = 1; s < ns; s++) {
    int low = __builtin_ctz(s);
    g_sum[s] = g_sum[s & (s - 1)] + wi[low];
    g_cnt[s] = g_cnt[s & (s - 1)] + 1;
  }
  double tot = 0;
  for (j = 0; j < g_k; j++) {
    double a1 = D1(i, j), a2 = D2(i, j), lP = log(g_P[j]), lQ = log(1 - g_P[j]);
    double *gt = keep ? g_tab + (size_t)j * ns : g_t;
    // llobs() with the locus's constants hoisted out of the subset loop
    int miss = a1 < 0 || a2 < 0 || a1 + a2 == 0, cens = a1 == 0 || a2 == 0;
    double nn = a1 + a2, f = a1 / nn, tau = 0, ltau = 0;
    if (!miss && cens) {
      tau = g_tau > g_minreads / nn ? g_tau : g_minreads / nn;
      ltau = log(tau);
    }
    if (g_mode != 0) {
      // pattern log prior for c = 0..M from cumulative log sums
      double th = g_th[i], tp = th * g_P[j], tq = th * (1 - g_P[j]);
      double ca[MAX_ENUM + 1], cb[MAX_ENUM + 1], den = 0;
      ca[0] = cb[0] = 0;
      for (c = 1; c <= M; c++) {
        ca[c] = ca[c - 1] + log(tp + c - 1);
        cb[c] = cb[c - 1] + log(tq + c - 1);
        den += log(th + c - 1);
      }
      for (c = 0; c <= M; c++) lp[c] = ca[c] + cb[M - c] - den;
    }
    double mx = -1e300, z = 0;
    for (s = 0; s < ns; s++) {
      double pr = g_mode == 0 ? g_cnt[s] * lP + (M - g_cnt[s]) * lQ : lp[g_cnt[s]];
      double o = 0.0;
      if (!miss) {
        double S = g_sum[s];
        if (S < 0) S = 0;
        if (S > 1) S = 1;
        double p = S * (1 - g_err) + (1 - S) * g_err;
        double sd = sqrt(p * (1 - p) / nn + g_rho * S * (1 - S));
        if (cens) {
          double pabs = a1 == 0 ? p : 1 - p;
          o = logsumexp2(g_lq + pnorm(tau, pabs, sd, 1, 1), g_lp + ltau);
        } else {
          double zz = (f - p) / sd;
          o = logsumexp2(g_lq + -(M_LN_SQRT_2PI + 0.5 * zz * zz + log(sd)), g_lp);
        }
      }
      gt[s] = pr + o;
      if (gt[s] > mx) mx = gt[s];
    }
    for (s = 0; s < ns; s++) z += exp(gt[s] - mx);
    tot += mx + log(z);
    if (keep) {
      g_mx[j] = mx;
      g_z[j] = z;
    }
  }
  return tot;
}

// Draws sample i's alleles from the subset terms the last marg(keep = 1) saved,
// and refreshes S and L. g_sum still holds that call's subset sums.
static void marg_draw(int i, int M, int maxM) {
  int ns = 1 << M, s, j, m;
  for (j = 0; j < g_k; j++) {
    const double *gt = g_tab + (size_t)j * ns;
    double r = runif(0, g_z[j]), cum = 0;
    for (s = 0; s < ns - 1; s++) {
      cum += exp(gt[s] - g_mx[j]);
      if (cum >= r) break;
    }
    for (m = 0; m < M; m++) AL(i, m, j) = (char)((s >> m) & 1);
    g_S[(size_t)i * g_k + j] = g_sum[s];
    g_L[(size_t)i * g_k + j] = llobs(D1(i, j), D2(i, j), g_sum[s]);
  }
}

// Runs one chain. A1/A2: allele read counts, samples x loci, row-major. M0:
// starting COI per sample. err: per-read error rate. rho0/pout0: starting
// noise floor and outlier weight. tau0/minreads0: detection limit as a
// fraction and as a read count. mode0/r0/rmax0: allele prior (see top), the
// starting r and its upper bound. wmin0: minimum strain weight. Writes one
// tab-separated row per iteration (iteration, M per sample, P per locus, rho,
// pout, then r for mode 1 or r per sample and a, b for mode 2) to file, then a
// row of acceptance counts.
void McCOIL_prop(int *max0, int *iterations, int *n0, int *k0, double *A1,
                 double *A2, double *err0, double *rho0, double *pout0,
                 double *tau0, double *minreads0, int *M0, int *mode0,
                 double *r0, double *rmax0, double *wmin0, char **file) {
  int maxM = *max0, iter = *iterations, n = *n0, k = *k0;
  int i, j, m, t, it;
  const double eps = 0.05;  // half-width of the weight-transfer proposal
  const double rmin = 1e-4, rmax = *rmax0, wmin = *wmin0;

  g_k = k; g_A1 = A1; g_A2 = A2; g_mode = *mode0;
  g_err = *err0; g_rho = *rho0; set_pout(*pout0); g_tau = *tau0; g_minreads = *minreads0;

  int *M = (int *)R_alloc(n, sizeof(int));
  double *w = (double *)R_alloc((size_t)n * maxM, sizeof(double));
  g_a = (char *)R_alloc((size_t)n * maxM * k, sizeof(char));
  g_S = (double *)R_alloc((size_t)n * k, sizeof(double));
  g_L = (double *)R_alloc((size_t)n * k, sizeof(double));
  g_P = (double *)R_alloc(k, sizeof(double));
  g_th = (double *)R_alloc(n, sizeof(double));
  double *r_i = (double *)R_alloc(n, sizeof(double));
  int *C = (int *)R_alloc((size_t)n * k, sizeof(int));  // allele-1 strains per sample and locus
  g_sum = (double *)R_alloc(1 << MAX_ENUM, sizeof(double));
  g_t = (double *)R_alloc(1 << MAX_ENUM, sizeof(double));
  g_cnt = (int *)R_alloc(1 << MAX_ENUM, sizeof(int));
  g_tab = (double *)R_alloc((size_t)k << MAX_ENUM, sizeof(double));
  g_mx = (double *)R_alloc(k, sizeof(double));
  g_z = (double *)R_alloc(k, sizeof(double));
  double *S = g_S, *L = g_L, *P = g_P;
  double *Snew = (double *)R_alloc(k, sizeof(double));
  double *Lnew = (double *)R_alloc(k, sizeof(double));
  double *logZ = (double *)R_alloc(k, sizeof(double));
  double *lz1 = (double *)R_alloc(k, sizeof(double));
  double *Lall = (double *)R_alloc((size_t)n * k, sizeof(double));
  double *wn = (double *)R_alloc(maxM + 1, sizeof(double));
  int *acc = (int *)R_alloc(n + 2, sizeof(int));
  int *accr = (int *)R_alloc(n, sizeof(int));
  int accR = 0, accAB = 0;
  for (i = 0; i < n + 2; i++) acc[i] = 0;
  double rpop = *r0, ha = 1.0, hb = 1.0;
  for (i = 0; i < n; i++) {
    accr[i] = 0;
    r_i[i] = rpop;
    g_th[i] = (1 - rpop) / rpop;
  }

  GetRNGstate();
  // strain 1 carries each locus's major allele; any further starting strains
  // get Dirichlet(1) weights and random alleles
  for (j = 0; j < k; j++) P[j] = 0.5;
  for (i = 0; i < n; i++) {
    M[i] = M0[i] < 1 ? 1 : (M0[i] > maxM ? maxM : M0[i]);
    while (wmin > 0 && M[i] > 1 && M[i] * wmin >= 1) M[i]--;
    double tot = 0;
    for (m = 0; m < M[i]; m++) {
      W(i, m) = M[i] == 1 ? 1.0 : exp_rand();
      tot += W(i, m);
      for (j = 0; j < k; j++)
        AL(i, m, j) = (char)(m == 0 ? D1(i, j) >= D2(i, j) : unif_rand() < 0.5);
    }
    for (m = 0; m < M[i]; m++) W(i, m) = wmin + (1 - M[i] * wmin) * W(i, m) / tot;
  }

  FILE *V0 = fopen(file[0], "w");

  for (it = 1; it <= iter; it++) {
    for (i = 0; i < n; i++) {
      double th = g_th[i];
      // recompute from scratch to avoid floating-point drift
      for (j = 0; j < k; j++) {
        double s = 0;
        int c = 0;
        for (m = 0; m < M[i]; m++) {
          s += W(i, m) * AL(i, m, j);
          c += AL(i, m, j);
        }
        S[i * k + j] = s;
        C[i * k + j] = c;
        L[i * k + j] = llobs(D1(i, j), D2(i, j), s);
      }

      // Gibbs update of each strain's allele
      for (m = 0; m < M[i]; m++) {
        for (j = 0; j < k; j++) {
          int cm = C[i * k + j] - AL(i, m, j);
          double S0 = S[i * k + j] - W(i, m) * AL(i, m, j);
          double o0 = llobs(D1(i, j), D2(i, j), S0), o1 = llobs(D1(i, j), D2(i, j), S0 + W(i, m));
          double l0 = lpred(th, P[j], cm, M[i] - 1, 0) + o0;
          double l1 = lpred(th, P[j], cm, M[i] - 1, 1) + o1;
          int x = runif(0, 1) < 1.0 / (1.0 + exp(l0 - l1));
          AL(i, m, j) = (char)x;
          C[i * k + j] = cm + x;
          S[i * k + j] = S0 + W(i, m) * x;
          L[i * k + j] = x ? o1 : o0;
        }
      }

      // pairwise weight transfer; the Dirichlet(1) prior is flat above wmin
      for (t = 0; M[i] >= 2 && t < M[i]; t++) {
        int m1 = (int)floor(runif(0, M[i]));
        int m2 = (int)floor(runif(0, M[i] - 1));
        if (m2 >= m1) m2++;
        double d = runif(-eps, eps), w1 = W(i, m1) + d, w2 = W(i, m2) - d;
        if (w1 <= wmin || w2 <= wmin) continue;
        double diff = 0;
        for (j = 0; j < k; j++) {
          int da = AL(i, m1, j) - AL(i, m2, j);
          Snew[j] = S[i * k + j] + d * da;
          Lnew[j] = da ? llobs(D1(i, j), D2(i, j), Snew[j]) : L[i * k + j];
          diff += Lnew[j] - L[i * k + j];
        }
        if (log(runif(0, 1)) < diff) {
          W(i, m1) = w1;
          W(i, m2) = w2;
          for (j = 0; j < k; j++) {
            S[i * k + j] = Snew[j];
            L[i * k + j] = Lnew[j];
          }
        }
      }

      // birth/death/split/merge of a strain. lr holds the prior, proposal and
      // Jacobian terms: the Dirichlet(1) density is (M-1)!, births draw
      // u ~ Beta(1, M) and splits v ~ U(0, 1).
      int Mc = M[i], Mn = Mc, kind = (int)floor(runif(0, 4)), rr = 0, ma = 0, ms = 0;
      double lr = -1e300, u = 0, v = 0, wnew = 0;
      for (m = 0; m < Mc; m++) wn[m] = W(i, m);
      if (kind == 0 && Mc < maxM) {  // birth
        u = rbeta(1.0, (double)Mc);
        rr = (int)floor(runif(0, Mc + 1));
        Mn = Mc + 1;
        for (m = Mc; m > rr; m--) wn[m] = wn[m - 1] * (1 - u);
        for (m = 0; m < rr; m++) wn[m] *= (1 - u);
        wn[rr] = u;
        lr = log((double)Mc) + (Mc - 1) * log(1 - u) - dbeta(u, 1.0, (double)Mc, 1);
      } else if (kind == 1 && Mc > 1) {  // death
        rr = (int)floor(runif(0, Mc));
        u = wn[rr];
        for (m = rr; m < Mc - 1; m++) wn[m] = wn[m + 1];
        Mn = Mc - 1;
        for (m = 0; m < Mn; m++) wn[m] /= (1 - u);
        lr = -log((double)Mn) - (Mn - 1) * log(1 - u) + dbeta(u, 1.0, (double)Mn, 1);
      } else if (kind == 2 && Mc < maxM) {  // split
        ms = (int)floor(runif(0, Mc));
        v = runif(0, 1);
        double wold = wn[ms];
        wnew = (1 - v) * wold;
        wn[ms] = v * wold;
        rr = (int)floor(runif(0, Mc + 1));
        for (m = Mc; m > rr; m--) wn[m] = wn[m - 1];
        wn[rr] = wnew;
        Mn = Mc + 1;
        lr = log((double)Mc) + log(wold);
      } else if (kind == 3 && Mc > 1) {  // merge
        rr = (int)floor(runif(0, Mc));
        ma = (int)floor(runif(0, Mc - 1));
        if (ma >= rr) ma++;
        wn[ma] += wn[rr];
        double wm = wn[ma];
        for (m = rr; m < Mc - 1; m++) wn[m] = wn[m + 1];
        Mn = Mc - 1;
        lr = -log((double)Mn) - log(wm);
      }
      if (lr > -1e299 && Mn > Mc) {
        if (wmin > 0 && Mn * wmin >= 1) lr = -1e300;
        for (m = 0; m < Mn && lr > -1e299; m++)
          if (wn[m] < wmin) lr = -1e300;
      }
      if (lr > -1e299) lr -= lztr(Mn, wmin) - lztr(Mc, wmin);
      if (lr > -1e299 && Mc <= MAX_ENUM && Mn <= MAX_ENUM) {
        // alleles summed out, so the move targets p(M, w | data); alleles are
        // then redrawn from their conditional
        double Lc = marg(i, Mc, &W(i, 0), 0);
        double Ln = marg(i, Mn, wn, 1);
        if (log(runif(0, 1)) < lr + Ln - Lc) {
          M[i] = Mn;
          for (m = 0; m < Mn; m++) W(i, m) = wn[m];
          marg_draw(i, Mn, maxM);
          for (j = 0; j < k; j++) {
            int c = 0;
            for (m = 0; m < Mn; m++) c += AL(i, m, j);
            C[i * k + j] = c;
          }
          acc[i]++;
        }
      } else if (lr > -1e299) {
        // too many strains to enumerate: explicit alleles. The new strain's
        // alleles are proposed from their conditional, so the ratio needs only
        // each locus's normaliser logZ; merge keeps the absorbing strain's
        // alleles. The added or removed strain's allele prior is its predictive
        // given the strains that remain.
        double wr = 0;
        for (j = 0; j < k; j++) {
          double a1 = D1(i, j), a2 = D2(i, j), Sb, l0, l1;
          if (kind == 0 || kind == 2) {
            double wadd = kind == 0 ? u : wnew;
            Sb = kind == 0 ? (1 - u) * S[i * k + j] : S[i * k + j] - wnew * AL(i, ms, j);
            Snew[j] = Sb;
            l0 = lpred(th, P[j], C[i * k + j], Mc, 0) + llobs(a1, a2, Sb);
            lz1[j] = lpred(th, P[j], C[i * k + j], Mc, 1) + llobs(a1, a2, Sb + wadd);
            logZ[j] = logsumexp2(l0, lz1[j]);
            lr += logZ[j] - L[i * k + j];
          } else {
            wr = W(i, rr);
            int co = C[i * k + j] - AL(i, rr, j);
            Sb = S[i * k + j] - wr * AL(i, rr, j);
            Snew[j] = kind == 1 ? Sb / (1 - wr) : Sb + wr * AL(i, ma, j);
            Lnew[j] = llobs(a1, a2, Snew[j]);
            l0 = lpred(th, P[j], co, Mc - 1, 0) + llobs(a1, a2, Sb);
            l1 = lpred(th, P[j], co, Mc - 1, 1) + llobs(a1, a2, Sb + wr);
            lr += Lnew[j] - logsumexp2(l0, l1);
          }
        }
        if (log(runif(0, 1)) < lr) {
          if (kind == 0 || kind == 2) {
            double wadd = kind == 0 ? u : wnew;
            for (m = Mc; m > rr; m--)
              for (j = 0; j < k; j++) AL(i, m, j) = AL(i, m - 1, j);
            for (j = 0; j < k; j++) {
              int x = runif(0, 1) < exp(lz1[j] - logZ[j]);
              AL(i, rr, j) = (char)x;
              C[i * k + j] += x;
              S[i * k + j] = Snew[j] + wadd * x;
              L[i * k + j] = llobs(D1(i, j), D2(i, j), S[i * k + j]);
            }
          } else {
            for (j = 0; j < k; j++) C[i * k + j] -= AL(i, rr, j);
            for (m = rr; m < Mc - 1; m++)
              for (j = 0; j < k; j++) AL(i, m, j) = AL(i, m + 1, j);
            for (j = 0; j < k; j++) {
              S[i * k + j] = Snew[j];
              L[i * k + j] = Lnew[j];
            }
          }
          M[i] = Mn;
          for (m = 0; m < Mn; m++) W(i, m) = wn[m];
          acc[i]++;
        }
      }
    }

    // population allele frequencies, uniform prior
    if (g_mode == 0) {
      // conjugate update
      for (j = 0; j < k; j++) {
        double ones = 0, tot = 0;
        for (i = 0; i < n; i++)
          for (m = 0; m < M[i]; m++) {
            ones += AL(i, m, j);
            tot++;
          }
        P[j] = rbeta(1 + ones, 1 + tot - ones);
        if (P[j] < 1e-12) P[j] = 1e-12;
        if (P[j] > 1 - 1e-12) P[j] = 1 - 1e-12;
      }
    } else {
      // no conjugate form under the pattern prior: random walk on logit(P)
      for (j = 0; j < k; j++) {
        double p0 = P[j], p1 = plogis(qlogis(p0, 0, 1, 1, 0) + rnorm(0, 0.3), 0, 1, 1, 0);
        if (p1 < 1e-6 || p1 > 1 - 1e-6) continue;
        double d = log(p1 * (1 - p1)) - log(p0 * (1 - p0));
        for (i = 0; i < n; i++)
          d += lpat(g_th[i], p1, C[i * k + j], M[i]) - lpat(g_th[i], p0, C[i * k + j], M[i]);
        if (log(runif(0, 1)) < d) P[j] = p1;
      }
    }

    // relatedness: random walk on logit(r / rmax), uniform prior on r / rmax
    if (g_mode == 1) {
      double s0 = rpop / rmax, s1 = plogis(qlogis(s0, 0, 1, 1, 0) + rnorm(0, 0.15), 0, 1, 1, 0);
      double r1 = rmax * s1, t1 = (1 - r1) / r1, t0 = (1 - rpop) / rpop;
      if (r1 > rmin) {
        double d = log(s1 * (1 - s1)) - log(s0 * (1 - s0));
        for (i = 0; i < n; i++)
          if (M[i] > 1)
            for (j = 0; j < k; j++)
              d += lpat(t1, P[j], C[i * k + j], M[i]) - lpat(t0, P[j], C[i * k + j], M[i]);
        if (log(runif(0, 1)) < d) {
          rpop = r1;
          accR++;
          for (i = 0; i < n; i++) {
            r_i[i] = r1;
            g_th[i] = t1;
          }
        }
      }
    } else if (g_mode == 2) {
      for (i = 0; i < n; i++) {
        double s0 = r_i[i] / rmax, s1 = plogis(qlogis(s0, 0, 1, 1, 0) + rnorm(0, 0.5), 0, 1, 1, 0);
        double r1 = rmax * s1;
        if (r1 <= rmin || s1 >= 1 - 1e-9) continue;
        double t1 = (1 - r1) / r1, t0 = g_th[i];
        double d = dbeta(s1, ha, hb, 1) - dbeta(s0, ha, hb, 1) + log(s1 * (1 - s1)) - log(s0 * (1 - s0));
        if (M[i] > 1)
          for (j = 0; j < k; j++)
            d += lpat(t1, P[j], C[i * k + j], M[i]) - lpat(t0, P[j], C[i * k + j], M[i]);
        if (log(runif(0, 1)) < d) {
          r_i[i] = r1;
          g_th[i] = t1;
          accr[i]++;
        }
      }
      // Beta(a, b) hyperparameters, random walk on the log scale
      for (t = 0; t < 2; t++) {
        double a1 = ha, b1 = hb;
        if (t == 0) a1 = exp(log(ha) + rnorm(0, 0.2));
        else b1 = exp(log(hb) + rnorm(0, 0.2));
        double d = dnorm(log(a1), 0, 1, 1) + dnorm(log(b1), 0, 1, 1) -
                   dnorm(log(ha), 0, 1, 1) - dnorm(log(hb), 0, 1, 1);
        for (i = 0; i < n; i++) d += dbeta(r_i[i] / rmax, a1, b1, 1) - dbeta(r_i[i] / rmax, ha, hb, 1);
        if (log(runif(0, 1)) < d) {
          ha = a1;
          hb = b1;
          accAB++;
        }
      }
    }

    // noise parameters: random walk on log(rho) and logit(pout); priors are
    // log-uniform on rho over [1e-6, 0.25] and uniform on pout over [0, 0.5]
    for (t = 0; t < 2; t++) {
      double rh0 = g_rho, p0 = g_pout, cur = 0, can = 0;
      if (t == 0) g_rho = exp(log(g_rho) + rnorm(0, 0.1));
      else set_pout(plogis(qlogis(g_pout, 0, 1, 1, 0) + rnorm(0, 0.2), 0, 1, 1, 0));
      int ok = g_rho > 1e-6 && g_rho < 0.25 && g_pout > 0 && g_pout < 0.5;
      for (i = 0; ok && i < n; i++)
        for (j = 0; j < k; j++) {
          cur += L[i * k + j];
          Lall[i * k + j] = llobs(D1(i, j), D2(i, j), S[i * k + j]);
          can += Lall[i * k + j];
        }
      // Jacobian of the logit proposal for pout
      double jac = t == 1 ? log(g_pout * (1 - g_pout)) - log(p0 * (1 - p0)) : 0;
      if (ok && log(runif(0, 1)) < can - cur + jac) {
        for (i = 0; i < n * k; i++) L[i] = Lall[i];
        acc[n + t]++;
      } else {
        g_rho = rh0;
        set_pout(p0);
      }
    }

    fprintf(V0, "%d", it);
    for (i = 0; i < n; i++) fprintf(V0, "\t%d", M[i]);
    for (j = 0; j < k; j++) fprintf(V0, "\t%.6f", P[j]);
    fprintf(V0, "\t%.8f\t%.6f", g_rho, g_pout);
    if (g_mode == 1) fprintf(V0, "\t%.6f", rpop);
    if (g_mode == 2) {
      for (i = 0; i < n; i++) fprintf(V0, "\t%.5f", r_i[i]);
      fprintf(V0, "\t%.5f\t%.5f", ha, hb);
    }
    fprintf(V0, "\n");
  }

  // same column count as the trace so it reads as one table
  fprintf(V0, "total_acceptance");
  for (i = 0; i < n; i++) fprintf(V0, "\t%d", acc[i]);
  for (j = 0; j < k; j++) fprintf(V0, "\t0");
  fprintf(V0, "\t%d\t%d", acc[n], acc[n + 1]);
  if (g_mode == 1) fprintf(V0, "\t%d", accR);
  if (g_mode == 2) {
    for (i = 0; i < n; i++) fprintf(V0, "\t%d", accr[i]);
    fprintf(V0, "\t%d\t%d", accAB, accAB);
  }
  fprintf(V0, "\n");
  fclose(V0);
  PutRNGstate();
}
