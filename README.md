# Dirichlet Multinomial Mixtures : code de l'article

Code R accompagnant l'étude de Holmes, Harris & Quince (2012), *Dirichlet Multinomial Mixtures: Generative Models for Microbial Metagenomics*, PLoS ONE 7(2): e30126 (PDF dans le dépôt).

## Préparation

```r
install.packages("BiocManager")
BiocManager::install("DirichletMultinomial")
install.packages("randomForest")
```

Les scripts lisent les données Twins dans un dossier `donnees/`. Elles sont fournies avec le package, on les copie une fois depuis la racine du dépôt :

```r
dir.create("donnees")
file.copy(list.files(system.file("extdata", package = "DirichletMultinomial"), full.names = TRUE), "donnees")
```

## Lancement

Se placer à la racine du dépôt (dossier qui contient les scripts), puis lancer dans l'ordre :

```sh
Rscript 01_simulation.R
Rscript 02_twins_clustering.R
Rscript 03_twins_classification.R
Rscript 04_figures_slides.R
Rscript 05_comparaison_optimiseurs.R
```

Les figures et tables sont écrites dans `resultats/` (et `slides/figures/` pour le script 04).

## Fichiers

| Fichier | Contenu | Durée |
|---|---|---|
| `01_simulation.R` | Données simulées selon le modèle (K = 3) : le package retrouve-t-il K, les poids et les clusters ? Comparaison avec un k-means | quelques secondes |
| `02_twins_clustering.R` | Données Twins : choix de K (Fig. 1), NMDS (Fig. 2 et 4), heat map (Fig. 3), Tables 1 et 4 | ~1 min |
| `03_twins_classification.R` | Classifieur Lean / Obese en leave-one-out : Table 2 (confusion), Fig. 5 (ROC), comparaison avec les forêts aléatoires | quelques minutes |
| `04_figures_slides.R` | Figures PDF des slides (Laplace / BIC / AIC, NMDS, ROC, etc.) | quelques secondes |
| `05_comparaison_optimiseurs.R` | Étape M par BFGS (article), L-BFGS ou Newton, sur Twins puis sur données simulées avec plus de genres | ~1 min 15 |
| `dmm_fonctions.R` | EM écrit à la main (étapes E et M, Laplace). Utilisé uniquement par le script 05 | |
| `recreating_paper_results.R` | Résultats de l'article reproduits avec le code de la documentation du package | |

Les scripts 01 à 04 utilisent le package **DirichletMultinomial**.
