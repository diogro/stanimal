#!/usr/bin/env python3
"""Generate the rotated-basis Stan model from the default one.

Run from the package root after any change to inst/stan/animalModelGH2.stan:

    python3 tools/make_basis_models.py

Each replacement asserts that its target text occurs the expected number of
times, so a change upstream that this script does not understand is an error
rather than a silently stale model.
"""

HEADER = """// %s with the priors applied in a rotated basis.
//
// The data give a K x K matrix `basis` (T), and the covariances are
//   G = T G_b T',   E = T E_b T',
// with the scale and LKJ priors of %s on G_b and E_b. With T the
// scaled eigenvectors of the residual phenotypic covariance, G_b + E_b is close
// to the identity, so the priors shrink G toward the shape of P instead of
// toward uncorrelated traits.
//
// The heritabilities of the basis axes are pooled toward a common value,
//   logit(h2_basis[k]) = logit(h2_common) + tau_h2 * z_h2[k],  z_h2 ~ N(0, 1),
// with the beta prior on h2_common and tau_h2 ~ half-normal(0, 0.5). With
// independent beta priors the likelihood sends the leading axes of P to G and
// the trailing ones to E at small sample sizes. At tau_h2 = 0 every axis has
// the same heritability and G is proportional to P. The likelihood is still that of the traits:
// lambda G + E = T (lambda G_b + E_b) T', so the residuals are rotated by
// T^{-1} and the log determinant of T is added once per individual. Missing
// values stay parameters on the trait scale.
//
// Generated from %s by tools/make_basis_models.py: edit that file or the
// script, not this one.
//
"""


def make(src, dst, h2):
    s = open("inst/stan/" + src).read()

    def rep(a, b, count=1):
        nonlocal s
        assert s.count(a) == count, (src, a[:70], s.count(a))
        s = s.replace(a, b)

    s = HEADER % (src, src, src) + s
    rep("  real<lower=0> lkj_prior; // LKJ shape for the correlation matrices\n",
        "  real<lower=0> lkj_prior; // LKJ shape for the correlation matrices\n"
        "  matrix[K, K] basis; // T: standardized traits = T * basis coordinates\n")
    rep("  matrix[N, J] Xs;\n\n  {",
        "  matrix[N, J] Xs;\n  matrix[K, K] basis_inv_t = inverse(basis)';\n"
        "  real log_det_basis = log_determinant(basis);\n\n  {")
    # Residuals rotated into the basis, in the model and the log_lik blocks.
    rep("    matrix[N, K] resid = Ys - Xs * beta_scaled';\n",
        "    matrix[N, K] resid = (Ys - Xs * beta_scaled') * basis_inv_t;\n", 2)
    rep("""    matrix[N, K] mu = Xs * beta_scaled';
    for (n in 1:N)
      target += multi_normal_cholesky_lpdf(Ys[n] | mu[n],
                                           cholesky_decompose(lambda[n] * G + E));
  }
""", """    matrix[N, K] resid = (Ys - Xs * beta_scaled') * basis_inv_t;
    for (n in 1:N)
      target += multi_normal_cholesky_lpdf(resid[n] | rep_row_vector(0, K),
                                           cholesky_decompose(lambda[n] * G + E));
  }
  target += -N * log_det_basis; // Jacobian of the rotation, per individual
""")
    rep("""        log_lik[n] = -0.5 * (K * log(2 * pi())
                             + 2 * sum(log_diag_E)
                             + log_denom + quad);""",
        """        log_lik[n] = -0.5 * (K * log(2 * pi())
                             + 2 * sum(log_diag_E)
                             + log_denom + quad) - log_det_basis;""")
    # Generated quantities on the scale of the traits.
    rep("  corr_matrix[K] corrG;\n  vector[K] sigma_G = y_sd .* s_G;\n"
        "  vector[K] sigma_E = y_sd .* s_E;\n",
        "  matrix[K, K] corrG;\n  vector[K] sigma_G;\n  vector[K] sigma_E;\n")
    rep("  matrix[K, K] G_std = multiply_lower_tri_self_transpose("
        "diag_pre_multiply(s_G, L_Omega_G));\n",
        "  // basis-scale covariances, then rotated to the standardized traits\n"
        "  matrix[K, K] G_std = quad_form_sym(multiply_lower_tri_self_transpose("
        "diag_pre_multiply(s_G, L_Omega_G)), basis');\n")
    rep("    E_std = multiply_lower_tri_self_transpose(diag_pre_multiply(s_E, "
        "L_Omega_E));\n  else\n    E_std = diag_matrix(square(s_E));\n",
        "    E_std = quad_form_sym(multiply_lower_tri_self_transpose("
        "diag_pre_multiply(s_E, L_Omega_E)), basis');\n  else\n"
        "    E_std = quad_form_sym(diag_matrix(square(s_E)), basis');\n")
    rep("  corrG = multiply_lower_tri_self_transpose(L_Omega_G);\n",
        "  sigma_G = sqrt(diagonal(G));\n  sigma_E = sqrt(diagonal(E));\n"
        "  for (i in 1:K)\n    for (j in 1:K)\n"
        "      corrG[i, j] = G[i, j] / (sigma_G[i] * sigma_G[j]);\n")
    if h2:
        rep("  vector<lower=0, upper=1>[K] h2; // trait heritability, standardized scale\n",
            "  real<lower=0, upper=1> h2_common; // heritability the axes are pooled toward\n"
            "  real<lower=0> tau_h2; // spread of the axis heritabilities, logit scale\n"
            "  vector[K] z_h2;\n")
        rep("  vector[K] s_G = sqrt(h2) .* s_P; // genetic sds\n",
            "  // heritability of each basis axis, pooled toward h2_common\n"
            "  vector<lower=0, upper=1>[K] h2_basis = inv_logit(logit(h2_common) + tau_h2 * z_h2);\n"
            "  vector[K] s_G = sqrt(h2_basis) .* s_P; // genetic sds, basis scale\n")
        rep("  vector[K] s_E = sqrt(1 - h2) .* s_P; // residual sds\n",
            "  vector[K] s_E = sqrt(1 - h2_basis) .* s_P; // residual sds, basis scale\n")
        rep("  h2 ~ beta(beta_prior[1], beta_prior[2]);\n",
            "  h2_common ~ beta(beta_prior[1], beta_prior[2]);\n"
            "  tau_h2 ~ normal(0, 0.5);\n  z_h2 ~ std_normal();\n")
        rep("  vector[K] sigma_E;\n",
            "  vector[K] sigma_E;\n  vector[K] h2; // trait heritability\n")
        rep("  P = G + E;\n",
            "  P = G + E;\n  for (k in 1:K)\n    h2[k] = G[k, k] / P[k, k];\n")
    open("inst/stan/" + dst, "w").write(s)


make("animalModelGH2.stan", "animalModelGH2Basis.stan", True)
