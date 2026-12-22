// Gilbert & Himmelsbach persistence meta-regression, fully marginal likelihood.
//
//   theta1_jk = mu    + x_jk' g1 + u1_k + eps1_jk
//   theta2_jk = alpha + x_jk' g2 + b_jk * theta1_jk + u2_k + eps2_jk
//   b_jk      = beta  + z_jk' lam
//   (es1_jk, es2_jk) ~ N((theta1_jk, theta2_jk), Sigma_jk),  corr(e1, e2) = rho_jk
//
// x holds the moderators (P columns) and z the moderators that interact with
// the true endline effect (Q columns, a subset of x); with P = Q = 0 this is
// the model without moderators. g1 shifts the true endline effects, so that
// the shrinkage of theta1 accounts for the moderators.
//
// theta, eps, and u are integrated out analytically: per-pair 2x2 blocks plus
// a rank-2 study term, by Woodbury. The study effects u = (u1, u2) reach pair i
// through L_i = [1, 0; b_i, 1], which differs across pairs when the slope does.
// has_study = 0 drops the study level (u1, u2).
data {
  int<lower=1> K;                       // ES pairs
  int<lower=1> J;                       // studies
  array[K] int<lower=1, upper=J> g;     // study index
  int<lower=0, upper=1> has_study;      // 0: two-level model
  vector[K] y1;
  vector[K] y2;
  vector<lower=0>[K] v1;                // se1^2
  vector<lower=0>[K] v2;                // se2^2
  vector[K] c12;                        // rho * se1 * se2
  int<lower=0> P;                       // moderators
  matrix[K, P] xm;
  int<lower=0> Q;                       // moderators interacting with theta1
  matrix[K, Q] xi;
  vector[2] p_mu;                       // normal(mean, sd) priors
  vector[2] p_alpha;
  vector[2] p_beta;
  vector[2] p_mods;                     // on g1, g2, and lam
  real<lower=0> sd_scale;               // half-Cauchy(0, sd_scale) on all SDs
}
parameters {
  real mu;
  real alpha;
  real beta;
  vector[P] g1;
  vector[P] g2;
  vector[Q] lam;
  vector<lower=0>[has_study] study_sd1;
  vector<lower=0>[has_study] study_sd2;
  real<lower=0> es_sd1;
  real<lower=0> es_sd2;
}
model {
  mu ~ normal(p_mu[1], p_mu[2]);
  alpha ~ normal(p_alpha[1], p_alpha[2]);
  beta ~ normal(p_beta[1], p_beta[2]);
  g1 ~ normal(p_mods[1], p_mods[2]);
  g2 ~ normal(p_mods[1], p_mods[2]);
  lam ~ normal(p_mods[1], p_mods[2]);
  study_sd1 ~ cauchy(0, sd_scale);
  study_sd2 ~ cauchy(0, sd_scale);
  es_sd1 ~ cauchy(0, sd_scale);
  es_sd2 ~ cauchy(0, sd_scale);

  {
    real t1 = square(es_sd1);
    real t2 = square(es_sd2);
    vector[K] b = beta + xi * lam;      // pair-specific slopes
    vector[K] m1 = mu + xm * g1;
    vector[K] m2 = alpha + xm * g2 + b .* m1;
    // per pair: D = V + S_e, where S_e is the ES-level covariance of (theta1, theta2)
    vector[K] d11 = v1 + t1;
    vector[K] d12 = c12 + b * t1;
    vector[K] d22 = v2 + square(b) * t1 + t2;
    vector[K] det_d = d11 .* d22 - square(d12);
    vector[K] e1 = y1 - m1;
    vector[K] e2 = y2 - m2;
    // D^-1 e
    vector[K] w1 = (d22 .* e1 - d12 .* e2) ./ det_d;
    vector[K] w2 = (d11 .* e2 - d12 .* e1) ./ det_d;
    real quad = dot_product(e1, w1) + dot_product(e2, w2);
    real logdet = sum(log(det_d));

    if (has_study) {
      // S = diag(sa, sb): covariance of the study effects (u1, u2)
      real sa = square(study_sd1[1]);
      real sb = square(study_sd2[1]);
      // per study: A = sum_i L_i' D_i^-1 L_i (symmetric), f = sum_i L_i' D_i^-1 e_i
      vector[J] a11 = rep_vector(0, J);
      vector[J] a12 = rep_vector(0, J);
      vector[J] a22 = rep_vector(0, J);
      vector[J] f1 = rep_vector(0, J);
      vector[J] f2 = rep_vector(0, J);
      for (i in 1:K) {
        real q11 = d22[i] / det_d[i];
        real q12 = -d12[i] / det_d[i];
        real q22 = d11[i] / det_d[i];
        a11[g[i]] += q11 + 2 * b[i] * q12 + square(b[i]) * q22;
        a12[g[i]] += q12 + b[i] * q22;
        a22[g[i]] += q22;
        f1[g[i]] += w1[i] + b[i] * w2[i];
        f2[g[i]] += w2[i];
      }
      // M = I + A S; H = S M^-1 = (S^-1 + A)^-1 (symmetric)
      vector[J] m11 = 1 + a11 * sa;
      vector[J] m22 = 1 + a22 * sb;
      vector[J] det_m = m11 .* m22 - square(a12) * (sa * sb);
      vector[J] h11 = sa * m22 ./ det_m;
      vector[J] h12 = -(sa * sb) * a12 ./ det_m;
      vector[J] h22 = sb * m11 ./ det_m;
      quad -= dot_product(f1, h11 .* f1) + 2 * dot_product(f1, h12 .* f2)
              + dot_product(f2, h22 .* f2);
      logdet += sum(log(det_m));
    }
    target += -0.5 * (logdet + quad);
  }
}
