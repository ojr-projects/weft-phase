/* Fast exact weighted conditional multinomial logit with sparse binary nuisance
 * columns and 2 dense target columns, plus 100 kb block-clustered Liang-Zeger
 * sandwich covariance.
 *
 * ZERO assert() statements: returns explicit integer error codes.
 *
 * Log-likelihood (with option offset off[o] and set weight w[s]):
 *   L(theta) = sum_{s: K_s > 0} w[s] * ( sum_{o in s} y[o]*eta[o]
 *                                        - K_s * logsumexp_{o in s}(eta[o]) )
 *              - 0.5 * ridge_nuis * sum_{j=0}^{p_nuis-1} theta[j]^2
 * where:
 *   eta[o] = off[o]
 *            + (cat1[o] >= 0 ? theta[cat1[o]] : 0)
 *            + (cat2[o] >= 0 ? theta[cat2[o]] : 0)
 *            + (cat3[o] >= 0 ? theta[cat3[o]] : 0)
 *            + x0[o] * theta[p_nuis]
 *            + x1[o] * theta[p_nuis + 1]
 *
 * Zero ridge is applied to the two target parameters theta[p_nuis], theta[p_nuis+1].
 * Compile with: gcc -O3 -march=native -shared -fPIC _fly_clogit_fast.c -o _fly_clogit_fast.so -lm
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int cholesky_spd(int n, double *A, double *L) {
    /* Compute lower-triangular Cholesky A = L L^T. Returns 0 on success, -1 if not SPD. */
    memset(L, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = A[(size_t)i * n + j];
            const double *Li = &L[(size_t)i * n];
            const double *Lj = &L[(size_t)j * n];
            for (int k = 0; k < j; k++) {
                sum -= Li[k] * Lj[k];
            }
            if (i == j) {
                if (sum <= 1e-12 || !isfinite(sum)) return -1;
                L[(size_t)i * n + j] = sqrt(sum);
            } else {
                L[(size_t)i * n + j] = sum / L[(size_t)j * n + j];
            }
        }
    }
    return 0;
}

static void chol_solve_vec(int n, const double *L, const double *b, double *x) {
    for (int i = 0; i < n; i++) {
        double sum = b[i];
        const double *Li = &L[(size_t)i * n];
        for (int k = 0; k < i; k++) sum -= Li[k] * x[k];
        x[i] = sum / Li[i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double sum = x[i];
        for (int k = i + 1; k < n; k++) sum -= L[(size_t)k * n + i] * x[k];
        x[i] = sum / L[(size_t)i * n + i];
    }
}

static void eval_grad_hess(
    int n_sets,
    int p_nuis,
    int fit_target,
    const int *set_ptr,
    const double *w_set,
    const double *k_set,
    const double *y,
    const double *off,
    const int *cat1,
    const int *cat2,
    const int *cat3,
    const double *x0,
    const double *x1,
    const double *theta,
    double ridge_nuis,
    double *grad,
    double *neg_hess,
    double *ll_out,
    /* scratch arrays sized >= max_n_opt and >= p */
    double *eta_buf,
    double *prob_buf,
    double *mu_buf,
    int *active_idx,
    int *active_flag
) {
    int p = fit_target ? (p_nuis + 2) : p_nuis;
    double th0 = fit_target ? theta[p_nuis] : 0.0;
    double th1 = fit_target ? theta[p_nuis + 1] : 0.0;

    memset(grad, 0, (size_t)p * sizeof(double));
    memset(neg_hess, 0, (size_t)p * (size_t)p * sizeof(double));
    double ll = 0.0;

    int i_t0 = p_nuis;
    int i_t1 = p_nuis + 1;

    for (int s = 0; s < n_sets; s++) {
        double ks = k_set[s];
        double ws = w_set[s];
        if (ks <= 0.0 || ws <= 0.0) continue;

        int o0 = set_ptr[s];
        int o1 = set_ptr[s + 1];
        int ns = o1 - o0;
        if (ns <= 1) continue;

        double max_e = -1e300;
        for (int i = 0; i < ns; i++) {
            int o = o0 + i;
            double e = off[o];
            int c1 = cat1[o]; if (c1 >= 0) e += theta[c1];
            int c2 = cat2[o]; if (c2 >= 0) e += theta[c2];
            int c3 = cat3[o]; if (c3 >= 0) e += theta[c3];
            if (fit_target) {
                e += x0[o] * th0 + x1[o] * th1;
            }
            eta_buf[i] = e;
            if (e > max_e) max_e = e;
        }

        double denom = 0.0;
        for (int i = 0; i < ns; i++) {
            double ex = exp(eta_buf[i] - max_e);
            prob_buf[i] = ex;
            denom += ex;
        }
        double inv_denom = 1.0 / denom;
        double log_denom = max_e + log(denom);

        /* Track active indices in this set for sparse -mu*mu^T */
        int n_act = 0;
        if (fit_target) {
            mu_buf[i_t0] = 0.0; active_flag[i_t0] = 1; active_idx[n_act++] = i_t0;
            mu_buf[i_t1] = 0.0; active_flag[i_t1] = 1; active_idx[n_act++] = i_t1;
        }

        double wks = ws * ks;
        for (int i = 0; i < ns; i++) {
            int o = o0 + i;
            double pr = prob_buf[i] * inv_denom;
            double yi = y[o];
            double diff = ws * (yi - ks * pr);
            double wt = wks * pr;
            if (yi > 0.0) ll += ws * yi * eta_buf[i];

            int idx[5];
            double val[5];
            int m = 0;
            int c1 = cat1[o]; if (c1 >= 0) { idx[m] = c1; val[m] = 1.0; m++; }
            int c2 = cat2[o]; if (c2 >= 0) { idx[m] = c2; val[m] = 1.0; m++; }
            int c3 = cat3[o]; if (c3 >= 0) { idx[m] = c3; val[m] = 1.0; m++; }
            if (fit_target) {
                idx[m] = i_t0; val[m] = x0[o]; m++;
                idx[m] = i_t1; val[m] = x1[o]; m++;
            }

            for (int a = 0; a < m; a++) {
                int ia = idx[a];
                double va = val[a];
                if (!active_flag[ia]) {
                    active_flag[ia] = 1;
                    mu_buf[ia] = 0.0;
                    active_idx[n_act++] = ia;
                }
                mu_buf[ia] += pr * va;
                grad[ia] += diff * va;
                double wva = wt * va;
                double *row = &neg_hess[(size_t)ia * p];
                for (int b = 0; b <= a; b++) {
                    int ib = idx[b];
                    double contrib = wva * val[b];
                    if (ib <= ia) {
                        row[ib] += contrib;
                    } else {
                        neg_hess[(size_t)ib * p + ia] += contrib;
                    }
                }
            }
        }
        ll -= wks * log_denom;

        /* Subtract wks * mu_s * mu_s^T (lower triangle) and reset flags */
        for (int a = 0; a < n_act; a++) {
            int ia = active_idx[a];
            double wm = wks * mu_buf[ia];
            double *row = &neg_hess[(size_t)ia * p];
            for (int b = 0; b < n_act; b++) {
                int ib = active_idx[b];
                if (ib <= ia) row[ib] -= wm * mu_buf[ib];
            }
        }
        for (int a = 0; a < n_act; a++) {
            active_flag[active_idx[a]] = 0;
        }
    }

    /* Ridge strictly on nuisance parameters */
    for (int i = 0; i < p_nuis; i++) {
        grad[i] -= ridge_nuis * theta[i];
        neg_hess[(size_t)i * p + i] += ridge_nuis;
        ll -= 0.5 * ridge_nuis * theta[i] * theta[i];
    }
    /* Symmetrize upper triangle */
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < i; j++) {
            neg_hess[(size_t)j * p + i] = neg_hess[(size_t)i * p + j];
        }
    }
    if (ll_out) *ll_out = ll;
}

static double eval_ll_only(
    int n_sets,
    int p_nuis,
    int fit_target,
    const int *set_ptr,
    const double *w_set,
    const double *k_set,
    const double *y,
    const double *off,
    const int *cat1,
    const int *cat2,
    const int *cat3,
    const double *x0,
    const double *x1,
    const double *theta,
    double ridge_nuis,
    double *eta_buf
) {
    double th0 = fit_target ? theta[p_nuis] : 0.0;
    double th1 = fit_target ? theta[p_nuis + 1] : 0.0;
    double ll = 0.0;
    for (int s = 0; s < n_sets; s++) {
        double ks = k_set[s];
        double ws = w_set[s];
        if (ks <= 0.0 || ws <= 0.0) continue;
        int o0 = set_ptr[s];
        int o1 = set_ptr[s + 1];
        int ns = o1 - o0;
        if (ns <= 1) continue;
        double max_e = -1e300;
        for (int i = 0; i < ns; i++) {
            int o = o0 + i;
            double e = off[o];
            int c1 = cat1[o]; if (c1 >= 0) e += theta[c1];
            int c2 = cat2[o]; if (c2 >= 0) e += theta[c2];
            int c3 = cat3[o]; if (c3 >= 0) e += theta[c3];
            if (fit_target) e += x0[o] * th0 + x1[o] * th1;
            eta_buf[i] = e;
            if (e > max_e) max_e = e;
            if (y[o] > 0.0) ll += ws * y[o] * e;
        }
        double denom = 0.0;
        for (int i = 0; i < ns; i++) denom += exp(eta_buf[i] - max_e);
        ll -= ws * ks * (max_e + log(denom));
    }
    for (int i = 0; i < p_nuis; i++) ll -= 0.5 * ridge_nuis * theta[i] * theta[i];
    return ll;
}

int fit_clogit_block_sandwich(
    int n_sets,
    int n_blocks,
    int p_nuis,
    int fit_target,
    int max_iter,
    double tol,
    double ridge_nuis,
    const int *set_ptr,
    const int *block_id,
    const double *w_set,
    const double *k_set,
    const double *y,
    const double *off,
    const int *cat1,
    const int *cat2,
    const int *cat3,
    const double *x0,
    const double *x1,
    double *theta_io,         /* length p = p_nuis + (fit_target ? 2 : 0) */
    double *target_cov_out,   /* length 4 (2x2 block-clustered cov of target), may be NULL */
    double *naive_cov_out,    /* length 4 (2x2 naive bread cov of target), may be NULL */
    int *iters_out
) {
    if (n_sets <= 0 || p_nuis < 0 || max_iter <= 0) return -1;
    if (target_cov_out != NULL && n_blocks <= 0) return -1;
    int p = fit_target ? (p_nuis + 2) : p_nuis;
    if (p <= 0) return -2;

    int max_ns = 1;
    for (int s = 0; s < n_sets; s++) {
        int ns = set_ptr[s + 1] - set_ptr[s];
        if (ns > max_ns) max_ns = ns;
    }

    double *grad = (double *)malloc((size_t)p * sizeof(double));
    double *neg_hess = (double *)malloc((size_t)p * (size_t)p * sizeof(double));
    double *L = (double *)malloc((size_t)p * (size_t)p * sizeof(double));
    double *step = (double *)malloc((size_t)p * sizeof(double));
    double *cand = (double *)malloc((size_t)p * sizeof(double));
    double *eta_buf = (double *)malloc((size_t)max_ns * sizeof(double));
    double *prob_buf = (double *)malloc((size_t)max_ns * sizeof(double));
    double *mu_buf = (double *)calloc((size_t)p, sizeof(double));
    int *active_idx = (int *)malloc((size_t)p * sizeof(int));
    int *active_flag = (int *)calloc((size_t)p, sizeof(int));
    if (!grad || !neg_hess || !L || !step || !cand || !eta_buf || !prob_buf || !mu_buf || !active_idx || !active_flag) {
        free(grad); free(neg_hess); free(L); free(step); free(cand);
        free(eta_buf); free(prob_buf); free(mu_buf); free(active_idx); free(active_flag);
        return -3;
    }

    int rc = 0;
    int it = 0;
    int converged = 0;
    for (it = 0; it < max_iter; it++) {
        double ll_cur = 0.0;
        eval_grad_hess(n_sets, p_nuis, fit_target, set_ptr, w_set, k_set, y, off,
                       cat1, cat2, cat3, x0, x1, theta_io, ridge_nuis,
                       grad, neg_hess, &ll_cur, eta_buf, prob_buf, mu_buf, active_idx, active_flag);

        double damp = 0.0;
        double prev_damp = 0.0;
        int ok = 0;
        for (int attempt = 0; attempt < 8; attempt++) {
            if (damp > 0.0) {
                double delta_d = damp - prev_damp;
                for (int i = 0; i < p; i++) neg_hess[(size_t)i * p + i] += delta_d;
                prev_damp = damp;
            }
            if (cholesky_spd(p, neg_hess, L) == 0) {
                ok = 1;
                break;
            }
            damp = (damp == 0.0) ? 1e-4 : damp * 10.0;
        }
        if (!ok) { rc = -4; break; }

        chol_solve_vec(p, L, grad, step);
        double max_step = 0.0;
        for (int i = 0; i < p; i++) {
            double a = fabs(step[i]);
            if (a > max_step) max_step = a;
        }
        if (!isfinite(max_step)) { rc = -5; break; }

        /* Backtracking line search for strict concavity robustness */
        double alpha = 1.0;
        int accepted = 0;
        while (alpha >= 1.0 / 64.0) {
            for (int i = 0; i < p; i++) cand[i] = theta_io[i] + alpha * step[i];
            double ll_new = eval_ll_only(n_sets, p_nuis, fit_target, set_ptr, w_set, k_set, y, off,
                                         cat1, cat2, cat3, x0, x1, cand, ridge_nuis, eta_buf);
            if (isfinite(ll_new) && ll_new >= ll_cur - 1e-9 * (1.0 + fabs(ll_cur))) {
                memcpy(theta_io, cand, (size_t)p * sizeof(double));
                accepted = 1;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted) {
            /* Check if gradient is already tiny */
            double max_g = 0.0;
            for (int i = 0; i < p; i++) {
                double a = fabs(grad[i]);
                if (a > max_g) max_g = a;
            }
            if (max_g < 1e-4) { converged = 1; rc = 0; break; }
            rc = -6;
            break;
        }
        if (alpha * max_step < tol) {
            converged = 1;
            it++;
            break;
        }
    }
    if (rc == 0 && !converged) rc = -10;
    if (iters_out) *iters_out = it;

    /* Compute exact 2x2 block-clustered sandwich covariance for the 2 target parameters ONLY.
     * Notice: if B_2 is the (2 x p) bottom two rows of (-H)^{-1}, then
     *   Cov_cl(target) = [G / (G - 1)] * sum_g (B_2 s_g)(B_2 s_g)^T
     * requiring only TWO Cholesky solves instead of forming a full p x p meat matrix!
     */
    if (rc == 0 && fit_target && (target_cov_out != NULL || naive_cov_out != NULL)) {
        double ll_f = 0.0;
        eval_grad_hess(n_sets, p_nuis, 1, set_ptr, w_set, k_set, y, off,
                       cat1, cat2, cat3, x0, x1, theta_io, ridge_nuis,
                       grad, neg_hess, &ll_f, eta_buf, prob_buf, mu_buf, active_idx, active_flag);
        /* Never damp the final covariance Hessian: adding damp to un-ridged target
         * diagonals biases b0/b1 and can report artificially small SEs with rc=0. */
        if (cholesky_spd(p, neg_hess, L) != 0) {
            rc = -7;
        } else {
            double *e0 = (double *)calloc((size_t)p, sizeof(double));
            double *e1 = (double *)calloc((size_t)p, sizeof(double));
            double *b0 = (double *)malloc((size_t)p * sizeof(double));
            double *b1 = (double *)malloc((size_t)p * sizeof(double));
            double *bg0 = (double *)calloc((size_t)n_blocks, sizeof(double));
            double *bg1 = (double *)calloc((size_t)n_blocks, sizeof(double));
            int *b_used = (int *)calloc((size_t)n_blocks, sizeof(int));
            if (!e0 || !e1 || !b0 || !b1 || !bg0 || !bg1 || !b_used) {
                free(e0); free(e1); free(b0); free(b1); free(bg0); free(bg1); free(b_used);
                rc = -8;
            } else {
                e0[p_nuis] = 1.0;
                e1[p_nuis + 1] = 1.0;
                chol_solve_vec(p, L, e0, b0);
                chol_solve_vec(p, L, e1, b1);

                if (naive_cov_out != NULL) {
                    naive_cov_out[0] = b0[p_nuis];
                    naive_cov_out[1] = b0[p_nuis + 1];
                    naive_cov_out[2] = b1[p_nuis];
                    naive_cov_out[3] = b1[p_nuis + 1];
                }

                if (target_cov_out != NULL) {
                    double th0 = theta_io[p_nuis];
                    double th1 = theta_io[p_nuis + 1];
                    for (int s = 0; s < n_sets; s++) {
                        double ks = k_set[s];
                        double ws = w_set[s];
                        if (ks <= 0.0 || ws <= 0.0) continue;
                        int o0 = set_ptr[s];
                        int o1 = set_ptr[s + 1];
                        int ns = o1 - o0;
                        if (ns <= 1) continue;
                        int bid = block_id[s];
                        if (bid < 0 || bid >= n_blocks) { rc = -9; break; }
                        b_used[bid] = 1;
                        double max_e = -1e300;
                        for (int i = 0; i < ns; i++) {
                            int o = o0 + i;
                            double e = off[o];
                            int c1 = cat1[o]; if (c1 >= 0) e += theta_io[c1];
                            int c2 = cat2[o]; if (c2 >= 0) e += theta_io[c2];
                            int c3 = cat3[o]; if (c3 >= 0) e += theta_io[c3];
                            e += x0[o] * th0 + x1[o] * th1;
                            eta_buf[i] = e;
                            if (e > max_e) max_e = e;
                        }
                        double denom = 0.0;
                        for (int i = 0; i < ns; i++) {
                            double ex = exp(eta_buf[i] - max_e);
                            prob_buf[i] = ex;
                            denom += ex;
                        }
                        double inv_d = 1.0 / denom;
                        double s0 = 0.0, s1 = 0.0;
                        for (int i = 0; i < ns; i++) {
                            int o = o0 + i;
                            double pr = prob_buf[i] * inv_d;
                            double diff = ws * (y[o] - ks * pr);
                            if (diff == 0.0) continue;
                            double dot0 = x0[o] * b0[p_nuis] + x1[o] * b0[p_nuis + 1];
                            double dot1 = x0[o] * b1[p_nuis] + x1[o] * b1[p_nuis + 1];
                            int c1 = cat1[o]; if (c1 >= 0) { dot0 += b0[c1]; dot1 += b1[c1]; }
                            int c2 = cat2[o]; if (c2 >= 0) { dot0 += b0[c2]; dot1 += b1[c2]; }
                            int c3 = cat3[o]; if (c3 >= 0) { dot0 += b0[c3]; dot1 += b1[c3]; }
                            s0 += diff * dot0;
                            s1 += diff * dot1;
                        }
                        bg0[bid] += s0;
                        bg1[bid] += s1;
                    }
                    if (rc == 0) {
                        int G = 0;
                        double m00 = 0.0, m01 = 0.0, m11 = 0.0;
                        for (int b = 0; b < n_blocks; b++) {
                            if (b_used[b]) {
                                G++;
                                m00 += bg0[b] * bg0[b];
                                m01 += bg0[b] * bg1[b];
                                m11 += bg1[b] * bg1[b];
                            }
                        }
                        if (G == 0) {
                            rc = -7;
                        } else {
                            double adj = (G > 1) ? ((double)G / (double)(G - 1)) : 1.0;
                            target_cov_out[0] = adj * m00;
                            target_cov_out[1] = adj * m01;
                            target_cov_out[2] = adj * m01;
                            target_cov_out[3] = adj * m11;
                        }
                    }
                }
                free(e0); free(e1); free(b0); free(b1); free(bg0); free(bg1); free(b_used);
            }
        }
    }

    free(grad); free(neg_hess); free(L); free(step); free(cand);
    free(eta_buf); free(prob_buf); free(mu_buf); free(active_idx); free(active_flag);
    return rc;
}

/* Batch scan over n_freqs frequencies for ONE simulated draw.
 * Each frequency uses the shared null nuisance warm-start theta_null.
 */
int scan_freqs_clogit(
    int n_freqs,
    int n_sets,
    int n_blocks,
    int p_nuis,
    int max_iter,
    double tol,
    double ridge_nuis,
    const int *set_ptr,
    const int *block_id,
    const double *w_set,
    const double *k_set,
    const double *y,
    const double *off,
    const int *cat1,
    const int *cat2,
    const int *cat3,
    const double *t_set,       /* length n_sets (0.0 gain, 1.0 loss) */
    const double *m_std_all,   /* shape (n_freqs, n_opts) row-major */
    const int *valid_opt,      /* shape (n_opts) shared across freqs, or NULL; if 0, x1=0 (excluded by off=-70) */
    double *beta_m_out,        /* length n_freqs */
    double *delta_out,         /* length n_freqs */
    double *se_delta_cl_out,   /* length n_freqs */
    double *se_delta_nv_out,   /* length n_freqs */
    int *rc_out                /* length n_freqs */
) {
    if (n_freqs <= 0 || n_sets <= 0) return -1;
    int n_opts = set_ptr[n_sets];
    int p_full = p_nuis + 2;
    double *theta_null = (double *)calloc((size_t)p_nuis, sizeof(double));
    double *theta = (double *)calloc((size_t)p_full, sizeof(double));
    double *x1 = (double *)malloc((size_t)n_opts * sizeof(double));
    if (!theta_null || !theta || !x1) {
        free(theta_null); free(theta); free(x1);
        return -1;
    }

    int it_null = 0;
    int rc_null = fit_clogit_block_sandwich(
        n_sets, n_blocks, p_nuis, 0, max_iter, tol, ridge_nuis,
        set_ptr, block_id, w_set, k_set, y, off, cat1, cat2, cat3,
        NULL, NULL, theta_null, NULL, NULL, &it_null
    );
    if (rc_null != 0) {
        memset(theta_null, 0, (size_t)p_nuis * sizeof(double));
    }

    /* Pre-broadcast t_set -> option level indicator inside x1 per freq */
    for (int f = 0; f < n_freqs; f++) {
        const double *m_f = m_std_all + (size_t)f * (size_t)n_opts;
        for (int s = 0; s < n_sets; s++) {
            double ts = t_set[s];
            int o0 = set_ptr[s];
            int o1 = set_ptr[s + 1];
            if (ts == 0.0) {
                for (int o = o0; o < o1; o++) x1[o] = 0.0;
            } else if (valid_opt) {
                for (int o = o0; o < o1; o++) x1[o] = valid_opt[o] ? (ts * m_f[o]) : 0.0;
            } else {
                for (int o = o0; o < o1; o++) x1[o] = ts * m_f[o];
            }
        }
        memcpy(theta, theta_null, (size_t)p_nuis * sizeof(double));
        theta[p_nuis] = 0.0;
        theta[p_nuis + 1] = 0.0;
        double cov_cl[4] = {0.0, 0.0, 0.0, 0.0};
        double cov_nv[4] = {0.0, 0.0, 0.0, 0.0};
        int it_f = 0;
        int rc_f = fit_clogit_block_sandwich(
            n_sets, n_blocks, p_nuis, 1, max_iter, tol, ridge_nuis,
            set_ptr, block_id, w_set, k_set, y, off, cat1, cat2, cat3,
            m_f, x1, theta, cov_cl, cov_nv, &it_f
        );
        rc_out[f] = rc_f;
        beta_m_out[f] = theta[p_nuis];
        delta_out[f] = theta[p_nuis + 1];
        se_delta_cl_out[f] = (cov_cl[3] > 0.0 && isfinite(cov_cl[3])) ? sqrt(cov_cl[3]) : 1e9;
        se_delta_nv_out[f] = (cov_nv[3] > 0.0 && isfinite(cov_nv[3])) ? sqrt(cov_nv[3]) : 1e9;
    }
    free(theta_null); free(theta); free(x1);
    return 0;
}
