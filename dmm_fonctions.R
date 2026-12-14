# Dirichlet Multinomial Mixtures (Holmes, Harris & Quince 2012), a charger avec source("dmm_fonctions.R")
# X : comptages N x S ; alpha_k, theta_k = sum(alpha_k), m_k = alpha_k / theta_k ; pi_k poids ; z_ik responsabilites
# lambda = log(alpha) ; (eta, nu) : prior Gamma sur alpha


# log P(X_i | alpha) = log B(alpha + X_i) - log B(alpha), a la constante multinomiale pres
log_evidence <- function(X, alpha) {
  N <- nrow(X)
  S <- ncol(X)
  A <- sum(alpha)
  J <- rowSums(X)
  alpha_mat <- matrix(alpha, nrow = N, ncol = S, byrow = TRUE)  # alpha recopie sur chaque ligne

  log_B_post  <- rowSums(lgamma(X + alpha_mat)) - lgamma(J + A)  # log B(alpha + X_i)
  log_B_prior <- sum(lgamma(alpha)) - lgamma(A)                  # log B(alpha)
  log_B_post - log_B_prior
}


# Etape E (Eq. 12), en log avec log-sum-exp
etape_E <- function(X, alphas, pis) {
  K <- length(pis)
  L <- matrix(0, nrow = nrow(X), ncol = K)
  for (k in 1:K) {
    L[, k] <- log(pis[k]) + log_evidence(X, alphas[k, ])
  }
  maxi <- apply(L, 1, max)
  P <- exp(L - maxi)
  log_vrais_i <- maxi + log(rowSums(P))   # log sum_k pi_k P(X_i | alpha_k)
  z <- P / rowSums(P)
  list(z = z, log_vrais_i = log_vrais_i)
}


# Etape M : on minimise moins l'Eq. 11, avec alpha = exp(lambda)
objectif_composante <- function(lambda, X, z, eta, nu) {
  alpha <- exp(lambda)
  terme_donnees <- sum(z * log_evidence(X, alpha))
  terme_prior   <- -nu * sum(alpha) + eta * sum(lambda)
  -(terme_donnees + terme_prior)
}

# Gradient de objectif_composante
gradient_composante <- function(lambda, X, z, eta, nu) {
  alpha <- exp(lambda)
  N <- nrow(X)
  S <- ncol(X)
  A <- sum(alpha)
  J <- rowSums(X)
  alpha_mat <- matrix(alpha, nrow = N, ncol = S, byrow = TRUE)

  termes <- digamma(X + alpha_mat) - digamma(alpha_mat)   # matrice N x S
  termes <- termes + (digamma(A) - digamma(A + J))         # on ajoute a chaque ligne i
  g <- alpha * colSums(z * termes) - nu * alpha + eta
  -g
}


# Hessienne de -log posterior pour une composante (formules apres l'Eq. 15)
hessienne_composante <- function(X, alpha, z, nu) {
  N <- nrow(X)
  S <- ncol(X)
  A <- sum(alpha)
  J <- rowSums(X)
  alpha_mat <- matrix(alpha, nrow = N, ncol = S, byrow = TRUE)

  t1 <- digamma(X + alpha_mat) - digamma(alpha_mat) + (digamma(A) - digamma(A + J))
  t2 <- trigamma(X + alpha_mat) - trigamma(alpha_mat) + (trigamma(A) - trigamma(A + J))

  # termes hors diagonale : - alpha_j alpha_j' sum_i z_i (psi'(A) - psi'(A + J_i))
  c_hors <- sum(z * (trigamma(A) - trigamma(A + J)))
  H <- -c_hors * outer(alpha, alpha)

  diag(H) <- -alpha * colSums(z * t1) - alpha^2 * colSums(z * t2) + nu * alpha
  H
}


# Etape M par Newton (alternative a BFGS) : Levenberg-Marquardt + recherche lineaire d'Armijo.
# structure = TRUE : H = diag(d) - c * alpha alpha^T est inversee par Sherman-Morrison, sans matrice S x S.
hessienne_structure <- function(X, alpha, z, nu) {
  N <- nrow(X)
  S <- ncol(X)
  A <- sum(alpha)
  J <- rowSums(X)
  alpha_mat <- matrix(alpha, nrow = N, ncol = S, byrow = TRUE)
  t1 <- digamma(X + alpha_mat) - digamma(alpha_mat) + (digamma(A) - digamma(A + J))
  t2 <- trigamma(X + alpha_mat) - trigamma(alpha_mat)      # sans le terme commun
  c_hors <- sum(z * (trigamma(A) - trigamma(A + J)))       # > 0
  d <- -alpha * colSums(z * t1) - alpha^2 * colSums(z * t2) + nu * alpha
  list(d = d, c = c_hors)
}

newton_composante <- function(lambda, X, z, eta, nu, maxit = 100, reltol = 1e-8,
                              structure = FALSE) {
  f <- objectif_composante(lambda, X, z, eta, nu)
  n_fn <- 1
  n_gr <- 0
  S <- length(lambda)

  for (it in 1:maxit) {
    g <- gradient_composante(lambda, X, z, eta, nu)
    n_gr <- n_gr + 1

    if (!structure) {
      # direction de Newton : on resout (H + mu I) p = -g par Cholesky
      H <- hessienne_composante(X, exp(lambda), z, nu)
      mu <- 0
      repeat {
        R <- tryCatch(chol(H + mu * diag(S)), error = function(e) NULL)
        if (!is.null(R)) break
        mu <- if (mu == 0) 1e-3 * max(abs(diag(H))) else 10 * mu
      }
      p <- -backsolve(R, forwardsolve(t(R), g))
    } else {
      alpha <- exp(lambda)
      hs <- hessienne_structure(X, alpha, z, nu)
      mu <- 0
      repeat {
        dd <- hs$d + mu
        denom <- 1 - hs$c * sum(alpha^2 / dd)
        if (all(dd > 0) && denom > 0) break      # <=> H + mu I definie positive
        mu <- if (mu == 0) 1e-3 * max(abs(hs$d)) else 10 * mu
      }
      p <- -(g / dd + (alpha / dd) * hs$c * sum(alpha * g / dd) / denom)
    }
    pente <- sum(g * p)                  # negative : p est une direction de descente

    # recherche lineaire : pas = 1, 1/2, 1/4, ...
    pas <- 1
    repeat {
      lambda_new <- lambda + pas * p
      f_new <- objectif_composante(lambda_new, X, z, eta, nu)
      n_fn <- n_fn + 1
      if (is.finite(f_new) && f_new <= f + 1e-4 * pas * pente) break
      pas <- pas / 2
      if (pas < 1e-10) break
    }
    if (pas < 1e-10) break               # plus aucun progres possible

    progres <- f - f_new
    lambda <- lambda_new
    f <- f_new
    if (progres < reltol * (abs(f) + reltol)) break   # meme critere d'arret que optim()
  }
  list(par = lambda, value = f, counts = c(n_fn, n_gr), iterations = it)
}


# Approximation de Laplace de -log p(X | H_K) (Eq. 14), plus petit = meilleur
laplace_dmm <- function(X, alphas, pis, z, eta, nu) {
  K <- nrow(alphas)
  S <- ncol(alphas)
  J <- rowSums(X)

  # log p(X | Q) avec le coefficient multinomial (Equation 9)
  coef_multinomial <- sum(lgamma(J + 1)) - sum(lgamma(X + 1))
  log_vrais <- sum(etape_E(X, alphas, pis)$log_vrais_i) + coef_multinomial

  # log p(Q) : prior Gamma sur alpha, ecrit pour lambda = log(alpha) (Equation 6)
  log_prior <- K * S * (eta * log(nu) - lgamma(eta)) +
    sum(-nu * alphas + eta * log(alphas))

  # log du determinant de la hessienne (diagonale par blocs)
  log_det_H <- 0
  for (k in 1:K) {
    H_k <- hessienne_composante(X, alphas[k, ], z[, k], nu)
    log_det_H <- log_det_H + as.numeric(determinant(H_k, logarithm = TRUE)$modulus)
    log_det_H <- log_det_H + log(sum(z[, k]) / pis[k]^2)   # terme pour pi_k
  }

  M <- K * S + K   # nombre de parametres
  log_evidence_modele <- log_vrais + log_prior + M / 2 * log(2 * pi) - 0.5 * log_det_H
  -log_evidence_modele
}


# Algorithme EM complet ; z_init : responsabilites initiales optionnelles (N x K)
ajuster_dmm <- function(X, K, eta = 0.1, nu = 0.1, max_iter = 100,
                        tol = 1e-6, graine = 1, afficher = TRUE,
                        z_init = NULL, optimiseur = c("BFGS", "L-BFGS", "Newton")) {
  optimiseur <- match.arg(optimiseur)   # "BFGS" par defaut (comme l'article)
  compte <- c(objectif = 0, gradient = 0)   # nombre total d'evaluations a l'etape M
  X <- as.matrix(X)
  N <- nrow(X)
  S <- ncol(X)
  set.seed(graine)

  # Initialisation : k-means sur les proportions (ou z_init)
  P <- X / rowSums(X)
  if (!is.null(z_init)) {
    z <- z_init
  } else {
    if (K == 1) {
      groupes <- rep(1, N)
    } else {
      groupes <- kmeans(P, centers = K, nstart = 10)$cluster
    }
    z <- matrix(0, nrow = N, ncol = K)
    for (i in 1:N) z[i, groupes[i]] <- 1
  }

  # alpha initial = (moyenne ponderee des proportions du groupe) x 10
  lambdas <- matrix(0, nrow = K, ncol = S)
  for (k in 1:K) {
    moyenne <- colSums(z[, k] * P) / sum(z[, k])
    lambdas[k, ] <- log(10 * moyenne + 0.01)
  }

  ancien_logpost <- -Inf
  historique <- c()

  for (iter in 1:max_iter) {
    # Etape M : alpha_k puis pi_k (Eq. 13)
    for (k in 1:K) {
      if (optimiseur == "BFGS") {
        opt <- optim(par = lambdas[k, ], fn = objectif_composante,
                     gr = gradient_composante, X = X, z = z[, k],
                     eta = eta, nu = nu, method = "BFGS",
                     control = list(maxit = 1000))
      } else if (optimiseur == "L-BFGS") {
        # BFGS a memoire limitee (5 derniers couples)
        opt <- optim(par = lambdas[k, ], fn = objectif_composante,
                     gr = gradient_composante, X = X, z = z[, k],
                     eta = eta, nu = nu, method = "L-BFGS-B",
                     control = list(maxit = 1000, lmm = 5))
      } else {
        opt <- newton_composante(lambdas[k, ], X = X, z = z[, k],
                                 eta = eta, nu = nu)
      }
      lambdas[k, ] <- opt$par
      compte <- compte + opt$counts[1:2]
    }
    pis <- colMeans(z)

    # Etape E
    alphas <- exp(lambdas)
    E <- etape_E(X, alphas, pis)
    z <- E$z

    # log posterior (Eq. 10, a une constante pres)
    logpost <- sum(E$log_vrais_i) + sum(-nu * alphas + eta * lambdas)
    historique <- c(historique, logpost)
    if (afficher) cat("  K =", K, "| iteration", iter, "| log posterior =", round(logpost, 3), "\n")

    if (abs(logpost - ancien_logpost) < tol * abs(logpost)) break
    ancien_logpost <- logpost
  }

  colnames(alphas) <- colnames(X)
  theta <- rowSums(alphas)

  # erreurs standards de lambda = log(alpha) via l'inverse de la hessienne
  se_lambda <- matrix(0, nrow = K, ncol = S)
  for (k in 1:K) {
    H_k <- hessienne_composante(X, alphas[k, ], z[, k], nu)
    se_lambda[k, ] <- sqrt(diag(solve(H_k)))
  }
  colnames(se_lambda) <- colnames(X)

  list(K = K,
       alpha = alphas,
       theta = theta,
       m = alphas / theta,
       pi = pis,
       z = z,
       cluster = apply(z, 1, which.max),
       logpost = logpost,
       historique = historique,
       optimiseur = optimiseur,
       n_iter = length(historique),
       compte = compte,
       se_lambda = se_lambda,
       laplace = laplace_dmm(X, alphas, pis, z, eta, nu),
       eta = eta, nu = nu)
}


# log P(Y | Q) = log sum_k pi_k P(Y | alpha_k)
log_evidence_melange <- function(Y, modele) {
  Y <- as.matrix(Y)
  etape_E(Y, modele$alpha, modele$pi)$log_vrais_i
}


# Classifieur generatif (Eq. 16)
proba_classe1 <- function(Y, modele0, modele1, prior1) {
  l0 <- log_evidence_melange(Y, modele0) + log(1 - prior1)
  l1 <- log_evidence_melange(Y, modele1) + log(prior1)
  1 / (1 + exp(l0 - l1))
}


# Distance de Bray-Curtis entre les lignes d'une matrice de proportions
bray_curtis <- function(P) {
  n <- nrow(P)
  D <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      D[i, j] <- sum(abs(P[i, ] - P[j, ])) / sum(P[i, ] + P[j, ])
    }
  }
  rownames(D) <- rownames(P)
  colnames(D) <- rownames(P)
  as.dist(D)
}

# Aire sous la courbe ROC (methode des trapezes)
calcul_auc <- function(fpr, tpr) {
  o <- order(fpr, tpr)
  fpr <- fpr[o]
  tpr <- tpr[o]
  sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2)
}

# Courbe ROC : taux de faux positifs / vrais positifs pour tous les seuils
courbe_roc <- function(proba, vrai) {
  seuils <- c(Inf, sort(unique(proba), decreasing = TRUE))
  fpr <- c()
  tpr <- c()
  for (s in seuils) {
    pred <- as.numeric(proba >= s)
    tpr <- c(tpr, sum(pred == 1 & vrai == 1) / sum(vrai == 1))
    fpr <- c(fpr, sum(pred == 1 & vrai == 0) / sum(vrai == 0))
  }
  list(fpr = fpr, tpr = tpr, auc = calcul_auc(fpr, tpr))
}
