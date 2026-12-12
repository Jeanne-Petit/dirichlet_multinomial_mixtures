# =====================================================================
#  01 - Verification sur donnees simulees
#  On simule des donnees selon le modele DMM (avec K = 3 connu)
#  et on verifie que l'algorithme retrouve K, les poids et les clusters.
#
#  L'ajustement est fait par le package Bioconductor DirichletMultinomial
#  (code des auteurs de l'article) :
#    dmn(X, K)                 ajuste un melange a K composantes (EM)
#    laplace(fit)              - log evidence, approximation de Laplace (Eq. 14)
#    mixturewt(fit)            poids pi_k et precisions theta_k
#    mixture(fit, assign=TRUE) cluster le plus probable de chaque echantillon
# =====================================================================

# setwd("/Users/felixollivier/ups-mia/nsa/projet")   # a adapter si besoin
suppressPackageStartupMessages(library(DirichletMultinomial))   # (sans les messages de chargement)
dir.create("resultats", showWarnings = FALSE)
set.seed(123)

# ---------------- Parametres du modele "vrai" ----------------
N <- 150          # nombre d'echantillons
S <- 40           # nombre de taxons
K_vrai <- 3
pi_vrai <- c(0.5, 0.3, 0.2)
theta_vrai <- c(80, 150, 8)    # precisions : la composante 3 est tres variable

# moyennes m_k : on tire des profils au hasard, asymetriques (beaucoup de taxons rares)
m_vrai <- matrix(0, K_vrai, S)
for (k in 1:K_vrai) {
  w <- rexp(S)^3
  m_vrai[k, ] <- w / sum(w)
}
# Les composantes 2 et 3 ont LA MEME moyenne mais pas la meme variance
# (homogene vs tres variable, cf. "principe d'Anna Karenine" de l'article).
# Un k-means, qui ne regarde que les distances aux centres, ne peut pas les separer.
m_vrai[3, ] <- m_vrai[2, ]
alpha_vrai <- theta_vrai * m_vrai   # alpha_k = theta_k * m_k

# ---------------- Simulation (modele generatif de l'article) ----------------
# 1) on tire la metacommunaute z_i selon pi
# 2) on tire la communaute p_i ~ Dirichlet(alpha_z)
# 3) on tire les comptages X_i ~ Multinomiale(J_i, p_i)
rdirichlet <- function(alpha) {
  g <- rgamma(length(alpha), shape = alpha, rate = 1)
  g / sum(g)
}

z_vrai <- sample(1:K_vrai, N, replace = TRUE, prob = pi_vrai)
J <- sample(200:5000, N, replace = TRUE)     # tailles d'echantillons differentes
X <- matrix(0, N, S)
for (i in 1:N) {
  p_i <- rdirichlet(alpha_vrai[z_vrai[i], ])
  X[i, ] <- rmultinom(1, size = J[i], prob = p_i)
}
colnames(X) <- paste0("taxon", 1:S)
X <- X[, colSums(X) > 0]   # on enleve les taxons jamais observes

cat("Donnees simulees :", nrow(X), "echantillons,", ncol(X), "taxons\n")
cat("Proportion de zeros :", round(mean(X == 0), 2), "\n\n")

# ---------------- Ajustement pour K = 1, ..., 5 ----------------
K_max <- 5
modeles <- list()
score_laplace <- c()
for (K in 1:K_max) {
  modeles[[K]] <- dmn(X, K, seed = 1)          # seed fixe : resultat reproductible
  score_laplace[K] <- laplace(modeles[[K]])
  cat("K =", K, " -> Laplace =", round(score_laplace[K], 1), "\n")
}
K_choisi <- which.min(score_laplace)
cat("\nK choisi par Laplace :", K_choisi, "(vrai K =", K_vrai, ")\n")

png("resultats/simulation_laplace.png", width = 600, height = 450)
plot(1:K_max, score_laplace, type = "b", pch = 19,
     xlab = "Nombre de composantes K", ylab = "- log evidence (Laplace)",
     main = "Donnees simulees : choix de K")
abline(v = K_vrai, lty = 2, col = "red")
invisible(dev.off())

# ---------------- Comparaison avec la verite ----------------
fit <- modeles[[K_choisi]]
cluster_estime <- mixture(fit, assign = TRUE)
cat("\nTable de contingence  vrai cluster  x  cluster estime :\n")
print(table(vrai = z_vrai, estime = cluster_estime))

cat("\nPoids estimes     :", round(mixturewt(fit)$pi, 2), "\n")
cat("Poids vrais       :", pi_vrai, "\n")
cat("Precisions estimees :", round(mixturewt(fit)$theta, 1), "\n")
cat("Precisions vraies   :", theta_vrai, "\n")
cat("(le package numerote les composantes par poids decroissant)\n")

# Comparaison avec un k-means classique sur les proportions
km <- kmeans(X / rowSums(X), centers = K_vrai, nstart = 20)
cat("\nPour comparaison, k-means sur les proportions :\n")
print(table(vrai = z_vrai, kmeans = km$cluster))
