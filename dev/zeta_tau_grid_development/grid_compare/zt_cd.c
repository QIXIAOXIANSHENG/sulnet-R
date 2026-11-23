/*
 * Stand-alone coordinate descent for the Gaussian zeta-tau problem, used only
 * by the grid comparison in this folder (it does not touch the sulnet
 * package).  On column-centered F and centered y (the intercept is profiled
 * out) it solves, for a list of (zeta, tau) pairs,
 *
 *   (1/2n)||y - F theta||^2 + sum_j zeta pf1_j |theta_j|
 *                           + sum_j tau  pf3_j (theta_j)_-
 *
 * with the same coordinate update, active-set cycling and convergence rule
 * as suniZTNETpath: a full pass converges when max_j maj_j d_j^2 < eps *
 * mean(y^2).  Pairs are solved in the given order.  pred[l] chooses the warm
 * start of pair l: > 0 is an earlier pair of this call (1-based), < 0 is
 * column -pred[l] of `init`, and 0 is a zero start.  hard[l] != 0 means
 * tau = infinity: theta_j >= 0 for every column with pf3_j > 0 (no Inf is
 * multiplied into the threshold).
 *
 * Build: R CMD SHLIB zt_cd.c
 */
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <string.h>

SEXP zt_cd(SEXP F_, SEXP y_, SEXP zeta_, SEXP tau_, SEXP hard_, SEXP pred_,
           SEXP init_, SEXP pf1_, SEXP pf3_, SEXP eps_, SEXP maxit_)
{
    const int n = nrows(F_), p = ncols(F_);
    const int L = length(zeta_);
    const double *F = REAL(F_), *y = REAL(y_);
    const double *zeta = REAL(zeta_), *tau = REAL(tau_);
    const int *hard = INTEGER(hard_), *pred = INTEGER(pred_);
    const double *init = REAL(init_);
    const int ninit = ncols(init_);
    const double *pf1 = REAL(pf1_), *pf3 = REAL(pf3_);
    const double eps = asReal(eps_);
    const int maxit = asInteger(maxit_);

    if (length(y_) != n || length(tau_) != L || length(hard_) != L ||
        length(pred_) != L || length(pf1_) != p || length(pf3_) != p ||
        (ninit > 0 && nrows(init_) != p))
        error("zt_cd: inconsistent argument lengths");

    SEXP theta_ = PROTECT(allocMatrix(REALSXP, p, L));
    SEXP npass_ = PROTECT(allocVector(INTSXP, L));
    SEXP conv_ = PROTECT(allocVector(INTSXP, L));
    double *theta = REAL(theta_);
    int *npass = INTEGER(npass_), *conv = INTEGER(conv_);

    double *maj = (double *) R_alloc(p, sizeof(double));
    double *t = (double *) R_alloc(p, sizeof(double));
    double *r = (double *) R_alloc(n, sizeof(double));
    int *active = (int *) R_alloc(p, sizeof(int));
    int *inset = (int *) R_alloc(p, sizeof(int));

    double nulldev = 0.0;
    for (int i = 0; i < n; i++) nulldev += y[i] * y[i];
    nulldev /= n;
    if (nulldev <= 0.0) nulldev = 1.0;
    const double thr = eps * nulldev;

    for (int j = 0; j < p; j++) {
        const double *fj = F + (size_t) j * n;
        double s = 0.0;
        for (int i = 0; i < n; i++) s += fj[i] * fj[i];
        maj[j] = s / n;
    }

    int cur = -1;                      /* pair whose solution is in t, r */
    for (int l = 0; l < L; l++) {
        const int pr = pred[l];
        if (!(pr > 0 && pr - 1 == cur)) {
            const double *src = NULL;
            if (pr > 0) {
                if (pr - 1 >= l) error("zt_cd: pred must refer to an earlier pair");
                src = theta + (size_t) (pr - 1) * p;
            } else if (pr < 0) {
                if (-pr > ninit) error("zt_cd: init column out of range");
                src = init + (size_t) (-pr - 1) * p;
            }
            memcpy(r, y, sizeof(double) * n);
            for (int j = 0; j < p; j++) {
                t[j] = src ? src[j] : 0.0;
                if (t[j] != 0.0) {
                    const double *fj = F + (size_t) j * n;
                    for (int i = 0; i < n; i++) r[i] -= fj[i] * t[j];
                }
            }
        }
        int na = 0;
        for (int j = 0; j < p; j++) {
            inset[j] = (t[j] != 0.0);
            if (inset[j]) active[na++] = j;
        }
        const double z = zeta[l], tu = tau[l];
        const int hd = hard[l];
        int passes = 0, ok = 1;

#define ZT_UPDATE(J)                                                         \
        {                                                                    \
            const int jj = (J);                                              \
            if (maj[jj] > 0.0) {                                             \
                const double *fj = F + (size_t) jj * n;                      \
                double g = 0.0;                                              \
                for (int i = 0; i < n; i++) g += fj[i] * r[i];               \
                const double u = maj[jj] * t[jj] + g / n;                    \
                const double pos = z * pf1[jj];                              \
                double nt;                                                   \
                if (u > pos) {                                               \
                    nt = (u - pos) / maj[jj];                                \
                } else if (hd && pf3[jj] > 0.0) {                            \
                    nt = 0.0;                                                \
                } else {                                                     \
                    const double neg = pos + tu * pf3[jj];                   \
                    nt = (u < -neg) ? (u + neg) / maj[jj] : 0.0;             \
                }                                                            \
                const double d = nt - t[jj];                                 \
                if (d != 0.0) {                                              \
                    t[jj] = nt;                                              \
                    for (int i = 0; i < n; i++) r[i] -= d * fj[i];           \
                    const double c = maj[jj] * d * d;                        \
                    if (c > dif) dif = c;                                    \
                    if (!inset[jj]) { inset[jj] = 1; active[na++] = jj; }    \
                }                                                            \
            }                                                                \
        }

        for (;;) {
            double dif = 0.0;
            for (int j = 0; j < p; j++) ZT_UPDATE(j)
            passes++;
            if (dif < thr) break;
            if (passes > maxit) { ok = 0; break; }
            for (;;) {
                dif = 0.0;
                for (int a = 0; a < na; a++) ZT_UPDATE(active[a])
                passes++;
                if (dif < thr) break;
                if (passes > maxit) { ok = 0; break; }
            }
            if (!ok) break;
        }
#undef ZT_UPDATE
        memcpy(theta + (size_t) l * p, t, sizeof(double) * p);
        npass[l] = passes;
        conv[l] = ok;
        cur = l;
        if ((l & 255) == 0) R_CheckUserInterrupt();
    }

    SEXP out = PROTECT(allocVector(VECSXP, 3));
    SET_VECTOR_ELT(out, 0, theta_);
    SET_VECTOR_ELT(out, 1, npass_);
    SET_VECTOR_ELT(out, 2, conv_);
    SEXP nm = PROTECT(allocVector(STRSXP, 3));
    SET_STRING_ELT(nm, 0, mkChar("theta"));
    SET_STRING_ELT(nm, 1, mkChar("npass"));
    SET_STRING_ELT(nm, 2, mkChar("conv"));
    setAttrib(out, R_NamesSymbol, nm);
    UNPROTECT(5);
    return out;
}
