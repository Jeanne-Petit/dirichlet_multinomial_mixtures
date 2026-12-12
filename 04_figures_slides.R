# =====================================================================
#  04 - Figures pour les slides (format PDF, dans slides/figures/)
#  A lancer APRES 01, 02 et 03.
#  Les clusters sont renumerotes pour suivre la numerotation de l'article.
#
#  Les modeles viennent du package Bioconductor DirichletMultinomial
#  (ajustes dans les scripts 01, 02 et 03) ; on les interroge avec
#  laplace(), BIC(), AIC(), mixturewt(), mixture(), fitted() et roc().
# =====================================================================

# setwd("/Users/felixollivier/ups-mia/nsa/projet")   # a adapter si besoin
suppressPackageStartupMessages(library(DirichletMultinomial))   # (sans les messages de chargement)
library(MASS)
# Les figures sont ecrites avec pdf(), qui fonctionne partout
# (cairo_pdf() demande XQuartz sur Mac).
dir.create("slides/figures", recursive = TRUE, showWarnings = FALSE)

couleurs <- c("#D55E00", "#009E73", "#0072B2", "#CC79A7")
par_defaut <- function() par(mar = c(4.2, 4.2, 1, 1), cex.lab = 1.3, cex.axis = 1.1)

# ---------------------------------------------------------------------
# 1) Intuition : meme moyenne m, precision theta differente
# ---------------------------------------------------------------------
set.seed(4)
m <- c(0.35, 0.25, 0.15, 0.12, 0.08, 0.05)
tirer <- function(theta, n) {
  P <- matrix(0, length(m), n)
  for (i in 1:n) {
    g <- rgamma(length(m), shape = theta * m)
    P[, i] <- g / sum(g)
  }
  P
}
coul_taxons <- hcl.colors(6, "Set 2")
pdf("slides/figures/dirichlet_theta.pdf", width = 9, height = 3.6)
par(mfrow = c(1, 2), mar = c(2, 3, 2.5, 0.5))
barplot(tirer(100, 12), col = coul_taxons, border = NA, main = expression(theta == 100 ~ "(homogène)"),
        cex.main = 1.4, names.arg = 1:12)
barplot(tirer(5, 12), col = coul_taxons, border = NA, main = expression(theta == 5 ~ "(très variable)"),
        cex.main = 1.4, names.arg = 1:12)
invisible(dev.off())

# ---------------------------------------------------------------------
# 2) Simulation : vrai / DMM / k-means
# ---------------------------------------------------------------------
source("01_simulation.R")     # recree X, z_vrai, modeles, km ...
P_sim <- sqrt(X / rowSums(X))  # transformation de Hellinger
acp <- prcomp(P_sim)$x[, 1:2]

# les numeros de clusters estimes sont arbitraires : on renomme chaque cluster
# estime avec le vrai groupe majoritaire, pour avoir les memes couleurs
renommer <- function(estime, vrai) {
  nouveau <- estime
  for (k in unique(estime)) {
    nouveau[estime == k] <- as.numeric(names(which.max(table(vrai[estime == k]))))
  }
  nouveau
}
pdf("slides/figures/simulation.pdf", width = 10, height = 3.6)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), cex.main = 1.6, cex.lab = 1.3)
plot(acp, col = couleurs[z_vrai], pch = 19, main = "Vrais groupes", xlab = "ACP 1", ylab = "ACP 2")
plot(acp, col = couleurs[renommer(mixture(modeles[[3]], assign = TRUE), z_vrai)], pch = 19, main = "DMM (K = 3)", xlab = "ACP 1", ylab = "ACP 2")
plot(acp, col = couleurs[renommer(km$cluster, z_vrai)], pch = 19, main = "k-means (K = 3)", xlab = "ACP 1", ylab = "ACP 2")
invisible(dev.off())

# ---------------------------------------------------------------------
# 3) Twins : Laplace vs BIC vs AIC
# ---------------------------------------------------------------------
X <- t(as.matrix(read.csv("donnees/Twins.csv", row.names = 1)))
imc <- factor(scan("donnees/TwinStudy.t", quiet = TRUE), levels = 0:2,
              labels = c("Lean", "Obese", "Overweight"))
sauv <- readRDS("resultats/modeles_twins.rds")
N <- nrow(X)
# Les trois criteres sont fournis par le package (plus petit = meilleur).
# NB : le package calcule BIC et AIC a partir du log-posterior (vraisemblance
# + loi a priori Gamma sur les alpha), et non de la vraisemblance seule :
#   BIC = -log posterior + M/2 * log(N)   ;   AIC = -log posterior + M
# avec M = K*S + K - 1 parametres.
crit <- matrix(0, 6, 3, dimnames = list(1:6, c("Laplace", "BIC", "AIC")))
for (K in 1:6) {
  f <- sauv$modeles[[K]]
  crit[K, ] <- c(laplace(f), BIC(f), AIC(f))
}
print(round(crit, 1))
write.csv(round(crit, 1), "resultats/criteres_choix_K.csv")

pdf("slides/figures/choix_K.pdf", width = 6.5, height = 4.5)
par_defaut()
ecart <- sweep(crit, 2, apply(crit, 2, min))   # ecart au minimum de chaque critere
matplot(1:6, ecart, type = "b", pch = 19, lty = 1, lwd = 2, col = c("black", "#0072B2", "#D55E00"),
        xlab = "Nombre de composantes K", ylab = "Critère - minimum")
legend("top", legend = c("Laplace (article)", "BIC", "AIC"), col = c("black", "#0072B2", "#D55E00"),
       lwd = 2, pch = 19, bty = "n", cex = 1.1)
invisible(dev.off())

# ---------------------------------------------------------------------
# 4) Twins : NMDS, avec clusters dans l'ordre de l'article
# ---------------------------------------------------------------------
fit <- sauv$modeles[[4]]
poids   <- mixturewt(fit)$pi
theta   <- mixturewt(fit)$theta
cluster <- mixture(fit, assign = TRUE)       # cluster le plus probable de chaque echantillon
m       <- t(fitted(fit, scale = TRUE))      # moyennes m_k : K x S

# Le package numerote les clusters par poids decroissant, l'article autrement.
# On retrouve la correspondance grace aux precisions theta publiees dans l'article :
# cluster k de l'article = cluster ordre_article[k] du package.
theta_article <- c(30.2, 52.0, 53.3, 18.7)
ordre_article <- sapply(theta_article, function(t) which.min(abs(theta - t)))
stopifnot(length(unique(ordre_article)) == 4)
nouveau <- match(cluster, ordre_article)
m_art <- m[ordre_article, ]
cat("theta (ordre article) :", round(theta[ordre_article], 1), "\n")
cat("pi    (ordre article) :", round(poids[ordre_article], 2), "\n")
cat("tailles :", table(nouveau), "\n")

P <- X / rowSums(X)
# Bray-Curtis : pour des proportions, c'est la moitie de la distance de Manhattan
D <- dist(rbind(P, m_art), method = "manhattan") / 2
coord <- isoMDS(D, k = 2, trace = FALSE)$points
pdf("slides/figures/nmds.pdf", width = 6, height = 5.2)
par_defaut()
plot(coord[1:N, ], col = couleurs[nouveau], pch = 19, cex = 0.9, xlab = "NMDS 1", ylab = "NMDS 2")
points(coord[N + 1:4, ], pch = 4, cex = 3, lwd = 4)
text(coord[N + 1:4, ], labels = 1:4, pos = 3, font = 2, cex = 1.4)
# parse(text = ...) fait afficher la lettre grecque theta (notation mathematique de R)
legend("topright", legend = parse(text = paste0("'Cluster ", 1:4, "' ~ (theta == ", round(theta[ordre_article], 1), ")")),
       col = couleurs, pch = 19, bg = "white", cex = 1)
invisible(dev.off())

# ---------------------------------------------------------------------
# 5) Composition moyenne des 4 metacommunautes (genres principaux)
# ---------------------------------------------------------------------
genres <- c("Bacteroides", "Uknown", "Faecalibacterium", "Prevotella", "Roseburia", "Alistipes")
mat <- 100 * t(m_art[, genres])
colnames(mat) <- paste("Cluster", 1:4)
rownames(mat) <- c("Bacteroides", "Unknown", "Faecalibact.", "Prevotella", "Roseburia", "Alistipes")
pdf("slides/figures/composition.pdf", width = 8, height = 4.2)
par(mar = c(5, 4.5, 1, 1), cex.lab = 1.2)
barplot(t(mat), beside = TRUE, col = couleurs, border = NA, ylab = "Abondance moyenne m (%)",
        legend.text = TRUE, args.legend = list(x = "topright", bty = "n", cex = 1.1),
        cex.names = 1.05)
invisible(dev.off())

# ---------------------------------------------------------------------
# 6) IMC x enterotype (Table 4)
# ---------------------------------------------------------------------
tab4 <- 100 * prop.table(table(imc, nouveau), margin = 1)
print(round(tab4, 1))
pdf("slides/figures/imc_cluster.pdf", width = 6.5, height = 4.2)
par(mar = c(4, 4.5, 1, 1), cex.lab = 1.2)
barplot(t(tab4[1:2, ]), beside = TRUE, col = couleurs, border = NA,
        ylab = "% des individus de la classe", ylim = c(0, 70),
        legend.text = paste("Cluster", 1:4), args.legend = list(x = "topright", bty = "n"),
        cex.names = 1.3)
invisible(dev.off())

# ---------------------------------------------------------------------
# 7) Courbes ROC
# ---------------------------------------------------------------------
cl <- readRDS("resultats/classification_twins.rds")
# Aire sous la courbe ROC (formule des rangs, comme dans le script 03)
calcul_auc <- function(proba, vrai) {
  n1 <- sum(vrai == 1)
  n0 <- sum(vrai == 0)
  (sum(rank(proba)[vrai == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# roc() du package : colonnes TruePostive (sic) et FalsePositive ; on ajoute le point (0, 0)
roc_dmm <- roc(cl$t_classe == 1, cl$proba_dmm)
pdf("slides/figures/roc.pdf", width = 5.2, height = 5)
par_defaut()
plot(100 * c(0, roc_dmm$FalsePositive), 100 * c(0, roc_dmm$TruePostive), type = "l", lwd = 3, col = "#D55E00",
     xlab = "Faux positifs (%)", ylab = "Vrais positifs (%)")
abline(0, 1, lty = 2, col = "grey")
leg <- paste0("DMM (AUC = ", round(calcul_auc(cl$proba_dmm, cl$t_classe), 2), ")")
col_leg <- "#D55E00"
if (!is.null(cl$proba_rf)) {
  roc_rf <- roc(cl$t_classe == 1, cl$proba_rf)
  lines(100 * c(0, roc_rf$FalsePositive), 100 * c(0, roc_rf$TruePostive), lwd = 3, col = "#0072B2")
  leg <- c(leg, paste0("Random forest (AUC = ", round(calcul_auc(cl$proba_rf, cl$t_classe), 2), ")"))
  col_leg <- c(col_leg, "#0072B2")
}
legend("bottomright", legend = leg, col = col_leg, lwd = 3, bty = "n", cex = 1.25)
invisible(dev.off())

cat("Figures enregistrees dans slides/figures/\n")
