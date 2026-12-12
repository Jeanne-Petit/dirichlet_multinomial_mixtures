# =====================================================================
#  02 - Clustering des donnees "Twins" (Turnbaugh et al. 2009)
#  Reproduit : Figure 1 (choix de K), Figure 2 (NMDS), Figure 3 (heat map),
#              Table 1 (genres les plus discriminants), Table 4 (IMC x cluster)
#  Duree : environ 1 minute.
#
#  L'ajustement est fait par le package Bioconductor DirichletMultinomial
#  (code des auteurs de l'article) :
#    dmn(X, K)                  ajuste un melange a K composantes (EM)
#    laplace(fit)               - log evidence, approximation de Laplace (Eq. 14)
#    mixturewt(fit)             poids pi_k et precisions theta_k
#    mixture(fit, assign=TRUE)  cluster le plus probable de chaque echantillon
#    fitted(fit)                parametres alpha (S x K) ; scale=TRUE -> moyennes m_k
# =====================================================================

# setwd("/Users/felixollivier/ups-mia/nsa/projet")   # a adapter si besoin
suppressPackageStartupMessages(library(DirichletMultinomial))   # (sans les messages de chargement)
library(MASS)   # pour isoMDS (NMDS), installe par defaut avec R
dir.create("resultats", showWarnings = FALSE)

# ---------------- Chargement des donnees ----------------
# Twins.csv : une ligne par genre, une colonne par echantillon -> on transpose
donnees <- read.csv("donnees/Twins.csv", row.names = 1)
X <- t(as.matrix(donnees))                       # N x S
imc <- scan("donnees/TwinStudy.t", quiet = TRUE) # 0 = Lean, 1 = Obese, 2 = Overweight
imc <- factor(imc, levels = 0:2, labels = c("Lean", "Obese", "Overweight"))

cat("Nombre d'echantillons :", nrow(X), "\n")
cat("Nombre de genres      :", ncol(X), "\n")
cat("Nombre total de lectures :", sum(X), "\n")
cat("Taille des echantillons : min", min(rowSums(X)), "- mediane", median(rowSums(X)),
    "- max", max(rowSums(X)), "\n")
print(table(imc))

# ---------------- Figure 1 : choix du nombre de composantes ----------------
K_max <- 6
modeles <- list()
score_laplace <- c()
for (K in 1:K_max) {
  cat("\nAjustement avec K =", K, "...\n")
  modeles[[K]] <- dmn(X, K, seed = 1)          # seed fixe : resultat reproductible
  score_laplace[K] <- laplace(modeles[[K]])
  cat("  -> Laplace =", round(score_laplace[K], 1), "\n")
}

png("resultats/fig1_laplace.png", width = 600, height = 450)
plot(1:K_max, score_laplace, type = "b", pch = 19,
     xlab = "Nombre de composantes K", ylab = "- log evidence (Laplace)",
     main = "Twins : ajustement du modele selon K")
invisible(dev.off())

K_opt <- which.min(score_laplace)
fit <- modeles[[K_opt]]
fit0 <- modeles[[1]]          # modele a une seule composante = reference

# On sort du package les quantites dont on a besoin pour la suite
poids   <- mixturewt(fit)$pi                 # pi_k   (le package trie par poids decroissant)
theta   <- mixturewt(fit)$theta              # theta_k
cluster <- mixture(fit, assign = TRUE)       # cluster le plus probable de chaque echantillon
m       <- t(fitted(fit, scale = TRUE))      # moyennes m_k : K x S (une ligne par cluster)
m0      <- fitted(fit0, scale = TRUE)[, 1]   # moyenne de reference (modele a 1 composante)

cat("\nNombre optimal de composantes :", K_opt, "\n")
cat("Poids pi     :", round(poids, 2), "\n")
cat("Precisions theta :", round(theta, 1), "\n")
cat("Theta du modele a 1 composante (theta_0) :", round(mixturewt(fit0)$theta, 1), "\n")
cat("Taille des clusters :", table(cluster), "\n")

# ---------------- Table 1 : genres qui differencient les composantes ----------------
diff_abs <- abs(t(m) - m0)                # S x K : |m_kj - m_0j|
cat("\nDifference totale a la reference par composante (%) :",
    round(100 * colSums(diff_abs)), " total :", round(100 * sum(diff_abs)), "\n")

contribution <- rowSums(diff_abs)         # contribution de chaque genre
ordre <- order(contribution, decreasing = TRUE)
n_aff <- 30

table1 <- data.frame(Genre = colnames(X)[ordre[1:n_aff]],
                     m0 = round(100 * m0[ordre[1:n_aff]], 2))
for (k in 1:K_opt) {
  # Abondance moyenne (%) du genre dans le cluster k.
  # NB : l'article donne aussi un intervalle (estimation -/+ 2 ecarts-types). Le package
  # stocke ces bornes dans fit@fit$Lower et fit@fit$Upper, mais dans la version installee
  # (1.56.0) elles valent NaN pour les genres abondants : on ne les affiche donc pas.
  table1[[paste0("m", k)]] <- round(100 * m[k, ordre[1:n_aff]], 2)
}
table1$Diff <- round(100 * contribution[ordre[1:n_aff]], 1)
table1$Cumul <- round(100 * cumsum(contribution[ordre])[1:n_aff] / sum(contribution), 1)
cat("\nTable 1 : 30 genres les plus discriminants (en %)\n")
print(table1, row.names = FALSE)
write.csv(table1, "resultats/table1_genres.csv", row.names = FALSE)

# ---------------- Figure 2 : NMDS (distance de Bray-Curtis) ----------------
P <- X / rowSums(X)                       # proportions
P_tout <- rbind(P, m)                     # on ajoute les moyennes des composantes
rownames(P_tout) <- c(rownames(P), paste0("moyenne", 1:K_opt))
# Distance de Bray-Curtis : sum|p - q| / sum(p + q). Ici chaque ligne somme a 1,
# donc c'est la moitie de la distance de Manhattan.
D <- dist(P_tout, method = "manhattan") / 2
nmds <- isoMDS(D, k = 2, trace = FALSE)
coord <- nmds$points
n <- nrow(X)

couleurs <- c("red", "green3", "blue", "magenta", "orange", "cyan")
png("resultats/fig2_nmds_clusters.png", width = 650, height = 600)
plot(coord[1:n, ], col = couleurs[cluster], pch = 19, cex = 0.8,
     xlab = "NMDS 1", ylab = "NMDS 2",
     main = paste("Twins : NMDS colore par cluster DMM (K =", K_opt, ")"))
points(coord[n + 1:K_opt, ], pch = 4, cex = 2.5, lwd = 3)
text(coord[n + 1:K_opt, ], labels = 1:K_opt, pos = 3, font = 2)
legend("topright", legend = paste("Cluster", 1:K_opt), col = couleurs[1:K_opt], pch = 19)
invisible(dev.off())

# Figure 4 de l'article : meme NMDS colore par IMC
png("resultats/fig4_nmds_imc.png", width = 650, height = 600)
col_imc <- c("magenta", "cyan3", "grey")[as.numeric(imc)]
plot(coord[1:n, ], col = col_imc, pch = 19, cex = 0.8,
     xlab = "NMDS 1", ylab = "NMDS 2", main = "Twins : NMDS colore par IMC")
points(coord[n + 1:K_opt, ], pch = 4, cex = 2.5, lwd = 3)
legend("topright", legend = levels(imc), col = c("magenta", "cyan3", "grey"), pch = 19)
invisible(dev.off())

# ---------------- Figure 3 : heat map ----------------
genres <- ordre[1:n_aff]
mat <- NULL
sep <- c()          # fins de bloc (traits pleins)
debut_moy <- c()    # debuts des colonnes "moyenne" (traits pointilles)
for (k in 1:K_opt) {
  idx <- which(cluster == k)
  mat <- rbind(mat, sqrt(P[idx, genres]))                 # echantillons du cluster k
  debut_moy <- c(debut_moy, nrow(mat))
  mat <- rbind(mat, matrix(sqrt(m[k, genres]), nrow = 8, ncol = n_aff,
                           byrow = TRUE))                 # moyenne du cluster (8 colonnes)
  sep <- c(sep, nrow(mat))
}
png("resultats/fig3_heatmap.png", width = 1100, height = 650)
par(mar = c(4, 10, 3, 1))
image(1:nrow(mat), 1:n_aff, mat[, n_aff:1], col = hcl.colors(50, "YlOrRd", rev = TRUE),
      axes = FALSE, xlab = "Echantillons (groupes par cluster, moyenne a droite)", ylab = "",
      main = "Twins : racine carree des abondances relatives")
axis(2, at = 1:n_aff, labels = rev(colnames(X)[genres]), las = 1, cex.axis = 0.8)
abline(v = sep + 0.5, lwd = 3)
abline(v = debut_moy + 0.5, lty = 2)
mtext(paste("Cluster", 1:K_opt), side = 1, line = 1,
      at = (c(0, sep[-K_opt]) + sep) / 2)
invisible(dev.off())

# ---------------- Table 4 : IMC x cluster ----------------
cat("\nTable 4 : proportion des echantillons de chaque IMC dans chaque cluster (%)\n")
table4 <- round(100 * prop.table(table(imc, cluster = cluster), margin = 1), 1)
print(table4)

# ---------------- Comparaison avec un k-means ----------------
km <- kmeans(P, centers = K_opt, nstart = 20)
cat("\nComparaison DMM / k-means sur les proportions :\n")
print(table(DMM = cluster, kmeans = km$cluster))

# On sauvegarde les modeles pour le script 03
saveRDS(list(modeles = modeles, laplace = score_laplace, K_opt = K_opt),
        "resultats/modeles_twins.rds")
cat("\nFigures et tables enregistrees dans le dossier 'resultats'.\n")
