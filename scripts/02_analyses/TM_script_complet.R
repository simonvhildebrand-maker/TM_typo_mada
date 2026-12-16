# =============================================================================
# TM — Script complet des analyses
# Structure calquée sur le mémoire :
#   0. Préparation (chemins, paquets, paramètres, fonctions)
#   1. Données (communautés, structure, environnement)
#   2. Objectif 1 — Identification des groupements et description multivariée
#   3. Objectif 2 — Caractérisation des groupements
# =============================================================================

# =============================================================================
# 0. PRÉPARATION
# =============================================================================
# --- Chemins : racine cherchée en remontant depuis l'emplacement du script.
#     Deux organisations possibles : dossier de travail (00.2_donnees/, 00.3_functions/)
#     ou dépôt GitHub (donnees/, fonctions/).
trouver_racine <- function(marqueurs) {
  departs <- getwd()
  fichier <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)      # appel via source()
  if (is.null(fichier) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) fichier <- rstudioapi::getSourceEditorContext()$path
  if (length(fichier) == 1 && nzchar(fichier)) departs <- c(dirname(fichier), departs)
  for (d in departs) for (i in 0:4) {
    if (any(dir.exists(file.path(d, marqueurs)))) return(normalizePath(d, winslash = "/"))
    d <- dirname(d)
  }
  stop("Racine du projet introuvable : ouvrir le script dans RStudio ou faire setwd() à la racine.")
}
dir_racine    <- trouver_racine(c("00.2_donnees", "donnees"))
depot         <- !dir.exists(file.path(dir_racine, "00.2_donnees"))   # TRUE : organisation du dépôt
dir_donnees   <- file.path(dir_racine, if (depot) "donnees" else "00.2_donnees")
dir_functions <- file.path(dir_racine, if (depot) "fonctions" else "00.3_functions")

# --- Paquets -----------------------------------------------------------------
suppressMessages({
  library(vegan); library(cluster); library(fpc); library(indicspecies)
  library(mclust); library(ade4); library(mgcv); library(DHARMa); library(FSA)
  library(car); library(multcompView)
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork); library(ggrepel)
})

# --- Paramètres --------------------------------------------------------------
# Graine aléatoire : set.seed(123) au début de chaque section comportant des tirages
# (permutations, bootstraps, NMDS), pour que chaque section soit reproductible seule.
# Classification (O1)
seuil.recursion   <- 10
kmax.struct       <- 10
B.boot            <- 200
nperm.search      <- 999
afficher.criteres <- TRUE    # TRUE : affiche les critères de K des nœuds décidés (résultats bruts, Annexe 11 ; lent)
decisions <- list("1" = 3, "1.1" = 3, "1.2" = 2, "1.3" = 3,
                  "1.1.1" = 1, "1.1.2" = 1, "1.1.3" = 1,
                  "1.2.1" = 1, "1.2.2" = 1,
                  "1.3.1" = 1, "1.3.2" = 1, "1.3.3" = 1)

# Figures : police et taille communes à toutes les figures, décimales à virgule,
# export PNG (600 dpi) dans Analyses/figures, nommé d'après le numéro de la figure du mémoire
options(OutDec = ",")
taille_police    <- 10                      # pt : texte de toutes les figures
taille_texte     <- taille_police / .pt     # même taille pour les étiquettes (geom_text, en mm)
exporter_figures <- TRUE
dir_figures      <- file.path(dir_racine, "figures")
dir.create(dir_figures, showWarnings = FALSE)

# --- Fonctions externes ------------------------------------------------------
source(file.path(dir_functions, "cleanplot.pca.R"))
source(file.path(dir_functions, "coldiss.R"))
source(file.path(dir_functions, "panelutils.R"))

# --- Fonctions : généralités -------------------------------------------------
etiq <- function(code) sub("^1\\.", "", code)   # affichage : 1.1 -> 1, 1.3.1 -> 3.1
degrade <- function(base, n) {                     # sous-groupes : clair -> foncé
  clair <- colorRampPalette(c(base, "white"))(10)[6]
  fonce <- colorRampPalette(c(base, "black"))(10)[5]
  colorRampPalette(c(clair, base, fonce))(n)
}
num <- function(x, d = 1) formatC(x, format = "f", digits = d, decimal.mark = ",")
fig_gg <- function(p, nom = NULL, largeur = 16, hauteur = 12) {   # affiche et exporte (cm)
  print(p)
  if (exporter_figures && !is.null(nom))
    ggsave(file.path(dir_figures, paste0(nom, ".png")), p, width = largeur, height = hauteur,
           units = "cm", dpi = 600, bg = "white")
  invisible(p)
}
fig_base <- function(nom, largeur = 16, hauteur = 12, expr) {     # idem, graphiques de base
  expr <- substitute(expr)
  if (exporter_figures && !is.null(nom)) {
    dev_ecran <- dev.cur()
    png(file.path(dir_figures, paste0(nom, ".png")), width = largeur, height = hauteur,
        units = "cm", res = 600, pointsize = taille_police)
    eval(expr, parent.frame())
    dev.off()
    if (dev_ecran > 1) dev.set(dev_ecran)
  }
  eval(expr, parent.frame())
}
theme_tm <- function(type = "bw")                               # thème commun : tout le texte à taille_police
  (if (type == "bw") theme_bw(base_size = taille_police) else theme_minimal(base_size = taille_police)) +
  theme(axis.text = element_text(size = taille_police), strip.text = element_text(size = taille_police),
        legend.text = element_text(size = taille_police),
        plot.title = element_text(size = taille_police, face = "bold"),
        plot.tag = element_text(size = taille_police + 2, face = "bold"))
num_A11 <- function(id, i) {   # Figures A11 : 3 figures par nœud (dendrogramme, critères, silhouettes)
  j <- match(id, c("1", "1.1", "1.2", "1.3"))
  if (is.na(j)) NULL else sprintf("Figure_A11.%d", 3 * (j - 1) + i)
}
noms_descr <- c(strate_0_rec = "0–0,5 m", strate_0.5_rec = "0,5–2 m", strate_2_rec = "2–4 m",
                strate_4_rec = "4–8 m", strate_8_rec = "8–16 m", strate_16_rec = "16–24 m",
                strate_24_rec = "24–32 m", canop_line = "Ligne de canopée")
lib_var <- function(v) ifelse(v %in% names(noms_descr), noms_descr[v], v)
tronquer <- function(code, profondeur)
  sapply(strsplit(code, "\\."), function(x)
    paste(x[seq_len(min(profondeur, length(x)))], collapse = "."))


# --- Fonctions : classification récursive ------------------------------------
hclustCBI_ward <- function(dmatrix, k, ...) {
  d  <- as.dist(dmatrix)
  hc <- as.hclust(agnes(d, diss = TRUE, method = "ward"))
  part <- cutree(hc, k = k)
  list(result = hc, nc = length(unique(part)),
       clusterlist = lapply(sort(unique(part)), function(g) part == g),
       partition = part, clustermethod = "agnes-ward")
}

plotcrit <- function(y, main, ylab, kvals) {
  kbest <- kvals[which.max(y)]
  cols  <- rep("grey30", length(kvals)); cols[which.max(y)] <- "red"
  plot(kvals, y, type = "h", lwd = 2, col = cols, main = main,
       xlab = "k (nb de groupes)", ylab = ylab)
  axis(1, at = kbest, labels = paste("opt", kbest, sep = "\n"),
       col.axis = "red", font = 2, col = "red")
  points(kbest, max(y), pch = 16, col = "red", cex = 1.3)
}

criteres_k <- function(d, comm_local, kmax_local, id) {
  kvals <- 2:kmax_local
  sil <- mcor <- ch <- ivsum <- ivprop <- jac <- nmin.w <- nmin.km <- setNames(rep(NA, length(kvals)), kvals)
  hc <- as.hclust(agnes(d, diss = TRUE, method = "ward"))
  hel_local <- decostand(comm_local, method = "hellinger")
  for (ki in seq_along(kvals)) {
    kk   <- kvals[ki]
    part <- cutree(hc, k = kk)
    nmin.w[ki]  <- min(table(part))   # effectif du plus petit groupe (Ward)
    centro <- t(sapply(seq_len(kk), function(g) colMeans(hel_local[part == g, , drop = FALSE])))
    nmin.km[ki] <- min(table(kmeans(hel_local, centers = centro, iter.max = 200)$cluster))   # après k-means
    sil[ki]  <- summary(silhouette(part, d))$avg.width
    mcor[ki] <- cor(d, daisy(as.data.frame(as.factor(part)), "gower"), method = "pearson")
    ch[ki]   <- calinhara(hel_local, part)
    mp <- multipatt(comm_local, part, func = "IndVal.g", duleg = TRUE,
                    control = how(nperm = nperm.search))
    sig.k <- which(mp$sign$p.value <= 0.05)
    ivsum[ki]  <- if (length(sig.k)) sum(mp$sign$stat[sig.k]^2) else 0
    ivprop[ki] <- if (length(sig.k))
      length(unique(max.col(mp$sign[sig.k, 1:kk, drop = FALSE]))) / kk else 0
    cb <- clusterboot(d, B = B.boot, bootmethod = "subset",
                      subtuning = floor(nrow(as.matrix(d)) / 2),
                      clustermethod = hclustCBI_ward,
                      k = kk, seed = 123, count = FALSE)
    jac[ki] <- mean(cb$subsetmean)
  }
  crit <- data.frame(k = kvals, n_min_Ward = nmin.w, n_min_kmeans = nmin.km, silhouette = sil, corr_mat = mcor, CH = ch,
                     IndVal_sum = ivsum, IndVal_prop = ivprop, Jaccard = jac)
  fig_base(num_A11(id, 2), 16, 11, {
    par(mfrow = c(2, 3))
    plotcrit(sil,    "Silhouette",              "Silhouette moyenne", kvals)
    plotcrit(mcor,   "Corrélation matricielle", "Corrélation (Pearson)", kvals)
    plotcrit(ch,     "Calinski-Harabasz",       "CH", kvals)
    plotcrit(ivsum,  "IndVal (force)",          "Somme IndVal signif.", kvals)
    plotcrit(ivprop, "IndVal (couverture)",     "Prop. groupes indicateur", kvals)
    plotcrit(jac,    "Stabilité bootstrap",     "Jaccard moyen", kvals)
    par(mfrow = c(1, 1))
  })
  n_local <- nrow(as.matrix(d))
  fig_base(num_A11(id, 1), 16, 8, {
    par(mfrow = c(1, 2))
    plot(hc, labels = FALSE, hang = -1, main = "CAH Ward", xlab = "", sub = "")
    plot(hc$height, n_local:2, type = "S", col = "grey", main = "Niveaux de fusion",
         xlab = "h (hauteur de nœud)", ylab = "k (nb de groupes)")
    text(hc$height, n_local:2, n_local:2, col = "red", cex = 0.7)
    par(mfrow = c(1, 1))
  })
  print(crit)
  invisible(crit)
}

optimiser_noeud <- function(d, comm_local, hc, k, id) {
  part.hc <- cutree(hc, k = k)
  hel     <- decostand(comm_local, "hellinger")
  centro  <- t(sapply(seq_len(k), function(g) colMeans(hel[part.hc == g, , drop = FALSE])))
  km      <- kmeans(hel, centers = centro, iter.max = 200)
  sil.hc <- silhouette(part.hc,    d)
  sil.km <- silhouette(km$cluster, d)
  ari    <- adjustedRandIndex(part.hc, km$cluster)
  cat(sprintf("[%s] silhouette Ward=%.4f (neg=%d) | k-means=%.4f (neg=%d) | ARI=%.3f\n",
              id, mean(sil.hc[, "sil_width"]), sum(sil.hc[, "sil_width"] < 0),
              mean(sil.km[, "sil_width"]), sum(sil.km[, "sil_width"] < 0), ari))
  print(table(Ward = part.hc, kmeans = km$cluster))
  fig_base(num_A11(id, 3), 16, 10, {
    par(mfrow = c(1, 2))
    plot(sil.hc, main = "Ward")
    plot(sil.km, main = "k-means")
    par(mfrow = c(1, 1))
  })
  meilleur_km <- (mean(sil.km[, "sil_width"]) > mean(sil.hc[, "sil_width"])) ||
    (mean(sil.km[, "sil_width"]) == mean(sil.hc[, "sil_width"]) &&
       sum(sil.km[, "sil_width"] < 0) < sum(sil.hc[, "sil_width"] < 0))
  if (meilleur_km) km$cluster else part.hc
}

noeud <- function(releves, id) {
  m <- length(releves)
  if (m < seuil.recursion)
    return(list(id = id, releves = releves, statut = "feuille", enfants = NULL))
  comm_local <- comm[releves, , drop = FALSE]
  comm_local <- comm_local[, colSums(comm_local) > 0, drop = FALSE]
  d_local    <- as.dist(as.matrix(spe.ch)[releves, releves])
  kmax_local <- min(kmax.struct, m - 1, floor(m / 2))
  k_dec <- decisions[[id]]
  if (is.null(k_dec) || is.na(k_dec)) {
    cat(sprintf("\n[%s] n=%d, K explorable 2:%d -> DÉCISION REQUISE\n", id, m, kmax_local))
    criteres_k(d_local, comm_local, kmax_local, id)
    return(list(id = id, releves = releves, statut = "en_attente", enfants = NULL))
  }
  stopifnot(k_dec >= 1, k_dec <= kmax_local)
  if (k_dec == 1)
    return(list(id = id, releves = releves, statut = "feuille", enfants = NULL))
  if (afficher.criteres) criteres_k(d_local, comm_local, kmax_local, id)
  hc_local <- as.hclust(agnes(d_local, diss = TRUE, method = "ward"))
  part_fin <- optimiser_noeud(d_local, comm_local, hc_local, k_dec, id)
  enfants <- lapply(sort(unique(part_fin)), function(g)
    noeud(releves[part_fin == g], paste0(id, ".", g)))
  list(id = id, releves = releves, statut = "noeud_interne", enfants = enfants)
}

aplatir <- function(nd) {
  if (nd$statut %in% c("feuille", "en_attente"))
    return(data.frame(releve = rownames(comm)[nd$releves], code = nd$id, statut = nd$statut))
  do.call(rbind, lapply(nd$enfants, aplatir))
}

resume_groupes <- function(nd, out = list()) {
  if (is.null(nd$enfants)) return(out)
  d_local <- as.dist(as.matrix(spe.ch)[nd$releves, nd$releves])
  part_local <- integer(length(nd$releves))
  for (i in seq_along(nd$enfants))
    part_local[nd$releves %in% nd$enfants[[i]]$releves] <- i
  sil <- silhouette(part_local, d_local)
  for (i in seq_along(nd$enfants)) {
    enf <- nd$enfants[[i]]
    idx <- which(part_local == i)
    hel_grp     <- spe.hel[nd$releves[idx], , drop = FALSE]
    dist_centro <- sqrt(rowSums(sweep(hel_grp, 2, colMeans(hel_grp))^2))
    out[[length(out) + 1]] <- data.frame(
      code = enf$id, profondeur = length(strsplit(enf$id, "\\.")[[1]]),
      n = length(enf$releves),
      silhouette_moy = round(mean(sil[idx, "sil_width"]), 4),
      ecart_type_centroide = round(sqrt(sum(dist_centro^2) / (length(dist_centro) - 1)), 4),
      n_sil_negative = sum(sil[idx, "sil_width"] < 0))
    out <- resume_groupes(enf, out)
  }
  out
}

# --- Fonctions : ordination --------------------------------------------------
spe_select_axes <- function(axes, n_val = 100, ord = pca) {
  # Taxons aux vecteurs les plus longs dans le plan (scaling 1 : vecteurs propres).
  # PCA : axes non contraints, hors du cercle d'équilibre (norme² > d / p, p = dimensions de l'espace PCA) ;
  # RDA : axes contraints, sans cercle (non défini en RDA).
  v     <- if (is.null(ord$CCA)) ord$CA$v else ord$CCA$v
  norm2 <- rowSums(v[, axes, drop = FALSE]^2)
  if (is.null(ord$CCA)) norm2 <- norm2[norm2 > length(axes) / ncol(v)]
  head(sort(norm2, decreasing = TRUE), n_val)
}

# --- Fonctions : structure ---------------------------------------------------
recouvrement_strates <- function(data, strates) {
  strates <- strates %>% arrange(hmin_s) %>% mutate(strate = factor(strate, levels = strate))
  data %>%
    mutate(key = 1) %>%
    full_join(mutate(strates, key = 1), by = "key", relationship = "many-to-many") %>%
    select(-key) %>%
    mutate(value = as.integer(!is.na(Hmin) & Hmin < hmax_s & Hmax >= hmin_s)) %>%
    group_by(NumRel, Longueur, strate, N_points) %>%
    summarise(value = as.integer(any(value == 1)), .groups = "drop") %>%
    group_by(NumRel, strate, N_points) %>%
    summarise(value = sum(value), .groups = "drop") %>%
    mutate(value = value / N_points) %>%
    select(-N_points) %>%
    pivot_wider(names_from = strate, values_from = value, values_fill = 0) %>%
    select(NumRel, as.character(strates$strate)) %>%
    column_to_rownames(var = "NumRel")
}

compute_strate_profile <- function(data, strates, pas) {
  data %>%
    group_by(NumRel) %>%
    group_modify(function(d, key) {
      n_pts <- unique(d$N_points)
      stopifnot(length(n_pts) == 1)
      vals <- unlist(mapply(function(hmin, hmax) {
        if (is.na(hmin) || is.na(hmax)) return(NULL)
        seq(hmin, hmax, by = pas)
      }, d$Hmin, d$Hmax))
      counts <- mapply(function(hmin_s, hmax_s)
        sum(vals > hmin_s & vals <= hmax_s, na.rm = TRUE) / (hmax_s - hmin_s) / n_pts,
        strates$hmin_s, strates$hmax_s)
      tibble(strate = as.character(strates$strate), valeur = counts)
    }) %>%
    pivot_wider(names_from = strate, values_from = valeur) %>%
    column_to_rownames("NumRel")
}

canopy_line <- function(data, pas_grille) {
  data %>%
    group_by(NumRel, Longueur) %>%
    summarise(N_points = first(N_points),
              Hmax_pt = case_when(all(is.na(Hmax)) & all(is.na(Hmin)) ~ NA_real_,
                                  all(is.na(Hmax)) ~ max(Hmin, na.rm = TRUE),
                                  TRUE ~ max(Hmax, na.rm = TRUE)),
              .groups = "drop") %>%
    group_by(NumRel) %>%
    complete(Longueur = seq(min(Longueur), max(Longueur), by = pas_grille)) %>%
    mutate(N_points = first(na.omit(N_points)), Hmax_pt = replace_na(Hmax_pt, 0)) %>%
    arrange(Longueur, .by_group = TRUE) %>%
    mutate(dx = lead(Longueur) - Longueur, dH = lead(Hmax_pt) - Hmax_pt,
           seg_len = sqrt(dx^2 + dH^2)) %>%
    summarise(top = max(Hmax_pt, na.rm = TRUE), top_mean = mean(Hmax_pt, na.rm = TRUE),
              canop_line = sum(seg_len, na.rm = TRUE) / first(N_points), .groups = "drop")
}

col_par_r <- function(r) {
  a <- abs(r)
  if (a < 0.6) "black" else if (a < 0.7) "#E6B800" else
    if (a < 0.8) "orange" else if (a < 0.9) "purple" else "red"
}
panel.cor.grad <- function(x, y, digits = 2, ...) {
  usr <- par("usr"); on.exit(par(usr)); par(usr = c(0, 1, 0, 1))
  r <- cor(x, y, method = "pearson", use = "pairwise.complete.obs")
  text(0.5, 0.5, format(round(r, digits), nsmall = digits),
       cex = 0.8 + 1.6 * abs(r), col = col_par_r(r), font = 2)
}

# --- Fonctions : comparaisons de groupes -------------------------------------
choisir_test <- function(y, g, alpha = 0.05, n_min_param = 30, n_min_nparam = 5) {
  d <- data.frame(y = y, g = droplevels(factor(g)))
  d <- d[!is.na(d$y) & !is.na(d$g), ]
  n_min <- min(table(d$g)); k <- nlevels(d$g)
  out <- list(test = NA_character_, p = NA_real_, stat = NA_real_, ddl1 = NA_real_, ddl2 = NA_real_,
              n_min = n_min, k = k, p_shapiro = NA_real_, p_levene = NA_real_, motif = NA_character_)
  if (k < 2)                       { out$motif <- "un seul groupe";       return(out) }
  if (n_min < n_min_nparam)        { out$motif <- sprintf("effectif < %d", n_min_nparam); return(out) }
  if (var(d$y, na.rm = TRUE) == 0) { out$motif <- "descripteur constant"; return(out) }
  if (n_min >= n_min_param) {
    aov0 <- aov(y ~ g, data = d)
    out$p_shapiro <- tryCatch(shapiro.test(residuals(aov0))$p.value, error = \(e) NA)
    out$p_levene  <- tryCatch(leveneTest(y ~ g, data = d)[1, "Pr(>F)"], error = \(e) NA)
    if (isTRUE(out$p_shapiro > alpha) && isTRUE(out$p_levene > alpha)) {
      tab <- summary(aov0)[[1]]
      out$test <- "ANOVA"; out$p <- tab[["Pr(>F)"]][1]
      out$stat <- tab[["F value"]][1]; out$ddl1 <- tab[["Df"]][1]; out$ddl2 <- tab[["Df"]][2]   # F(ddl1, ddl2)
      out$motif <- sprintf("n>=%d, résidus normaux, variances homogènes", n_min_param); return(out)
    }
    out$motif <- sprintf("n>=%d, normalité/homoscédasticité rejetée", n_min_param)
  } else out$motif <- sprintf("%d <= n < %d", n_min_nparam, n_min_param)
  kw <- kruskal.test(y ~ g, data = d)
  out$test <- "Kruskal-Wallis"; out$p <- kw$p.value
  out$stat <- unname(kw$statistic); out$ddl1 <- unname(kw$parameter)                       # H(ddl1)
  out
}

comparer_groupes <- function(mat, g, etiquette, alpha = 0.05) {
  g <- droplevels(factor(g))
  cat(sprintf("\n=== %s : %d groupes, n = %d (min/groupe = %d) ===\n",
              etiquette, nlevels(g), length(g), min(table(g))))
  res <- lapply(colnames(mat), function(v) {
    r <- choisir_test(mat[[v]], g, alpha = alpha)
    data.frame(jeu = etiquette, descripteur = v, k = r$k, n_min = r$n_min,
               test = r$test, motif = r$motif, p_shapiro = r$p_shapiro,
               p_levene = r$p_levene, stat = r$stat, ddl1 = r$ddl1, ddl2 = r$ddl2, p_value = r$p)
  }) %>% bind_rows()
  res$p_adj <- NA_real_
  testable  <- !is.na(res$p_value)
  if (any(testable)) res$p_adj[testable] <- p.adjust(res$p_value[testable], "BH")
  res$signif <- !is.na(res$p_adj) & res$p_adj <= alpha
  lettres <- lapply(which(res$signif), function(i) {
    v <- res$descripteur[i]
    d <- data.frame(y = mat[[v]], g = g); d <- d[!is.na(d$y), ]
    if (res$test[i] == "ANOVA") {
      ph <- TukeyHSD(aov(y ~ g, data = d))$g
      pv <- setNames(ph[, "p adj"], rownames(ph))
    } else {
      ph <- dunnTest(y ~ g, data = d, method = "none")$res   # Dunn (1964), ex aequo corrigés
      pv <- setNames(p.adjust(ph$P.unadj, "BH"), gsub(" ", "", ph$Comparison))
    }
    L <- multcompLetters(pv)$Letters
    data.frame(jeu = etiquette, descripteur = v, groupe = names(L), lettre = unname(L),
               y = tapply(d$y, d$g, max)[names(L)] + 0.08 * diff(range(d$y, na.rm = TRUE)))
  }) %>% bind_rows()
  print(res[, c("descripteur", "test", "n_min", "stat", "ddl1", "ddl2", "p_value", "p_adj", "signif")],
        row.names = FALSE, digits = 3)   # stat : F (ANOVA, ddl1 et ddl2) ou H (Kruskal-Wallis, ddl1)
  cat("Médianes par groupe :\n")
  print(round(sapply(mat, function(x) tapply(x, g, median, na.rm = TRUE)), 2))
  list(res = res, lettres = lettres, g = g, etiquette = etiquette)
}

figure_groupes <- function(cmp, mat, titre_x, nom = NULL, largeur = 16, hauteur = 16, pal = NULL) {
  testes <- cmp$res$descripteur[!is.na(cmp$res$test)]
  if (length(testes) == 0) return(invisible(NULL))
  ordre <- intersect(colnames(mat), testes)
  mat   <- mat[, ordre, drop = FALSE]
  res_t <- cmp$res[match(ordre, cmp$res$descripteur), ]
  p_txt <- ifelse(res_t$p_adj < 0.001, "p < 0,001", paste("p =", num(res_t$p_adj, 3)))   # p ajustée (BH)
  lab   <- setNames(sprintf("%s\n%s, %s", lib_var(res_t$descripteur),
                            ifelse(res_t$test == "Kruskal-Wallis", "KW", res_t$test), p_txt),
                    res_t$descripteur)
  d_long <- mat %>% mutate(groupe = cmp$g) %>%
    pivot_longer(-groupe, names_to = "descripteur", values_to = "valeur") %>%
    mutate(descripteur = factor(descripteur, levels = ordre))
  p <- ggplot(d_long, aes(groupe, valeur, colour = groupe)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
    facet_wrap(~ descripteur, scales = "free_y", labeller = labeller(descripteur = lab)) +
    labs(x = titre_x, y = "Valeur", colour = titre_x) +
    (if (is.null(pal)) scale_colour_discrete(labels = \(x) sprintf("%s (n = %d)", x, table(cmp$g)[x]))
     else scale_colour_manual(values = pal, labels = \(x) sprintf("%s (n = %d)", x, table(cmp$g)[x]))) +
    theme_tm()
  if (nrow(cmp$lettres) > 0) {
    let <- cmp$lettres %>% mutate(descripteur = factor(descripteur, levels = ordre),
                                  groupe = factor(groupe, levels = levels(cmp$g)))
    p <- p + geom_text(data = let, inherit.aes = FALSE, aes(groupe, y, label = lettre), size = taille_texte)
  }
  fig_gg(p, nom, largeur, hauteur)
}

# =============================================================================
# 1. DONNÉES
# =============================================================================

# --- 1.1 Données de communautés (matrice sites x genres) --------------------
comm <- read.csv(file.path(dir_donnees, "gen.csv"), check.names = FALSE, row.names = 1)
comm <- comm[, colSums(comm) > 0, drop = FALSE]
comm <- comm[rowSums(comm) > 0, , drop = FALSE]
n <- nrow(comm)
cat(sprintf("Communautés | relevés : %d | genres : %d\n", n, ncol(comm)))

# --- 1.2 Données structurales ------------------------------------------------
data_import <- read.csv(file.path(dir_donnees, "contacts_bruts.csv"), stringsAsFactors = FALSE)

data0 <- data_import %>%
  mutate(Hmax = if_else(is.na(Hmax), Hmin, Hmax)) %>%
  filter(!is.na(Hmin), !(Hmax < Hmin), NumRel %in% rownames(comm))

releves_1m <- data0 %>%
  distinct(NumRel, Longueur) %>%
  group_by(NumRel) %>%
  summarise(pas_med = median(diff(sort(Longueur))), .groups = "drop") %>%
  filter(pas_med == 1) %>% pull(NumRel)
PAS_GRILLE <- 2     # pas d'échantillonnage le long du transect (m)
data0 <- data0 %>% filter(!(NumRel %in% releves_1m & Longueur %% PAS_GRILLE != 0))

effort <- data0 %>%
  distinct(NumRel, Longueur) %>%
  group_by(NumRel) %>%
  summarise(N_points = (max(Longueur) - min(Longueur)) / PAS_GRILLE + 1, .groups = "drop")
data <- data0 %>% left_join(effort, by = "NumRel")
cat(sprintf("Structure | contacts : %d | relevés : %d | effort N_points : %d-%d\n",
            nrow(data), n_distinct(data$NumRel), min(effort$N_points), max(effort$N_points)))

hmax_data <- max(data$Hmax, na.rm = TRUE)
bornes    <- c(0, 0.5, 2, 4, 8, 16, 24, 32, ceiling(hmax_data))
strates   <- tibble(strate = sprintf("strate_%g", head(bornes, -1)),
                    hmin_s = head(bornes, -1), hmax_s = tail(bornes, -1))

df_rec     <- recouvrement_strates(data, strates) %>% rownames_to_column("NumRel")
PAS_VIRTUEL <- 0.2   # pas de la graduation virtuelle du jalon (m)
df_density <- compute_strate_profile(data, strates, pas = PAS_VIRTUEL)
rug        <- canopy_line(data, pas_grille = PAS_GRILLE)
shan <- diversity(df_density, index = "shannon") %>%
  as.data.frame() %>% setNames("shan") %>% rownames_to_column("NumRel")
strates_occup <- rowSums(df_density > 0, na.rm = TRUE) %>%
  as.data.frame() %>% setNames("strates_occup") %>% rownames_to_column("NumRel")
ind <- data %>%
  filter(!is.na(NumPieds)) %>%
  distinct(NumRel, NumPieds, N_points) %>%
  group_by(NumRel) %>%
  summarise(densite_ind = n() / first(N_points), .groups = "drop")

df <- shan %>%
  left_join(strates_occup, by = "NumRel") %>%
  left_join(rug, by = "NumRel") %>%
  left_join(rownames_to_column(df_density, "NumRel"), by = "NumRel") %>%
  left_join(ind, by = "NumRel") %>%
  left_join(df_rec, by = "NumRel", suffix = c("", "_rec")) %>%
  column_to_rownames("NumRel")
var_nulle <- names(which(apply(df, 2, var, na.rm = TRUE) == 0))
df <- df[, setdiff(colnames(df), var_nulle), drop = FALSE]

# Observation et corrélation des variables
print(round(cor(df, method = "pearson"), 2))
pca_expl <- rda(df, scale = TRUE)
fig_base("Figure_A9.2", 16, 9, {
  par(mfrow = c(1, 2))
  cleanplot.pca(pca_expl, scaling = 1, mar.percent = 0.05, col.spe = "grey40",
                col.site = "black", label.sites = FALSE)
  cleanplot.pca(pca_expl, scaling = 2, mar.percent = 0.05, col.spe = "grey40",
                col.site = "black", label.sites = FALSE)
  par(mfrow = c(1, 1))
})
fig_base("Figure_A9.1", 24, 24,
         pairs(df, lower.panel = panel.smooth, upper.panel = panel.cor.grad, gap = 0))

# Descripteurs retenus après exploration : recouvrement des 7 strates 0-32 m + rugosité de la canopée
vars_retenues <- c("strate_0_rec", "strate_0.5_rec", "strate_2_rec", "strate_4_rec",
                   "strate_8_rec", "strate_16_rec", "strate_24_rec", "canop_line")
df2 <- df[, intersect(vars_retenues, colnames(df)), drop = FALSE]
fig_base("Figure_A9.3", 16, 16,
         pairs(df2, labels = lib_var(colnames(df2)), lower.panel = panel.smooth,
               upper.panel = panel.cor.grad, gap = 0))

# --- 1.3 Données environnementales -------------------------------------------
env  <- read.csv(file.path(dir_donnees, "env.csv"), stringsAsFactors = FALSE, row.names = 1)
meta <- read.csv(file.path(dir_donnees, "meta_releves.csv"), stringsAsFactors = FALSE, row.names = 1)

communs <- sort(intersect(rownames(comm), rownames(env)))
stopifnot(all(communs %in% rownames(meta)))
env <- env[communs, , drop = FALSE]
comm.env <- comm[communs, , drop = FALSE]
comm.env <- comm.env[, colSums(comm.env) > 0, drop = FALSE]
spe.hel.env <- decostand(comm.env, "hellinger")
var_massif <- "Projet"   # identité du massif
massif <- data.frame(row.names = communs)
massif[[var_massif]] <- factor(meta[communs, var_massif])
cat(sprintf("Environnement | relevés : %d | %s : %d niveaux\n",
            length(communs), var_massif, nlevels(massif[[var_massif]])))

vars_zonales_cont  <- c("bio01", "bio02", "bio07", "bio12", "bio17",
                        "n_mois_secs_60mm", "cmi_annuel", "clt_annuel")
vars_azonales_cont <- c("cti", "slope", "eastness", "northness", "tpi", "pcurv")
cont_all <- c(vars_zonales_cont, vars_azonales_cont)
fig_base("Figure_A10.1", 24, 24,
         pairs(env[, cont_all], lower.panel = panel.smoothb, upper.panel = panel.cor,
               diag.panel = panel.hist, oma = c(2, 2, 2, 2), gap = 0.2))
# Filtre des corrélations deux à deux : bio07 (r = 0.98 avec bio02), cmi_annuel (r = 0.98 avec bio12)
# et pcurv (r = 0.85 avec tpi) écartés ; bio17 (continue) préféré à n_mois_secs_60mm (discret)
cand_vif <- c("bio01", "bio02", "bio12", "bio17", "clt_annuel",
              "cti", "slope", "eastness", "northness", "tpi")
# Colinéarité multiple : VIF des candidates restantes (diagonale de l'inverse de la matrice de corrélation)
print(round(diag(solve(cor(env[, cand_vif]))), 2))   # clt_annuel (15.7) et bio17 (11.5) > 10
# clt_annuel écarté (expliqué à 93 % par bio01, bio02, bio12 et bio17) ; bio17 conservé (saison sèche)
cont_retenus <- c("bio01", "bio02", "bio12", "bio17",
                  "cti", "slope", "eastness", "northness", "tpi")
print(round(diag(solve(cor(env[, cont_retenus]))), 2))   # VIF 1.1-2.6
pairs(env[, cont_retenus], lower.panel = panel.smoothb, upper.panel = panel.cor,
      diag.panel = panel.hist, main = "Variables retenues (Pearson)")

# =============================================================================
# 2. OBJECTIF 1 — IDENTIFICATION DES GROUPEMENTS ET DESCRIPTION MULTIVARIÉE
# =============================================================================

# --- 2.1 Mesure de dissimilarité ---------------------------------------------
spe.hel <- as.matrix(decostand(comm, method = "hellinger"))
spe.ch  <- dist(spe.hel, method = "euclidean")
print(summary(as.vector(spe.ch)))
hist(spe.ch, breaks = 60, col = "steelblue", border = "white", xlim = c(0, sqrt(2) * 1.03),
     main = "Distribution des dissimilarités", xlab = "Distance de Hellinger", ylab = "Fréquence")
abline(v = sqrt(2), col = "red", lwd = 2, lty = 2)
abline(v = median(spe.ch), col = "darkorange", lwd = 2)
coldiss(spe.ch, nc = 30, byrank = TRUE, diag = FALSE)

# --- 2.2 Classification hiérarchique, choix de K et optimisation -------------
set.seed(123)
racine <- noeud(seq_len(n), "1")
table_codes <- aplatir(racine)
table_codes <- table_codes[match(rownames(comm), table_codes$releve), ]
cat(sprintf("Feuilles : %d | en attente : %d\n",
            sum(table_codes$statut == "feuille"), sum(table_codes$statut == "en_attente")))
stopifnot(all(table_codes$statut == "feuille"))

diag_groupes <- do.call(rbind, resume_groupes(racine))
diag_groupes$code <- etiq(diag_groupes$code)
print(diag_groupes, row.names = FALSE)

profondeur.ref <- 2   # niveau de référence des figures et des IndVal (2 = groupes principaux)
part.fin <- setNames(tronquer(table_codes$code, profondeur.ref), table_codes$releve)
grp.ref  <- sort(unique(part.fin))
cols.ref <- setNames(hcl.colors(length(grp.ref), "Dark 3"), grp.ref)

# Partitions réutilisées (niv1 = groupes principaux, niv2 = sous-groupes)
partition <- data.frame(NumRel = table_codes$releve,
                        niv1_code = tronquer(table_codes$code, 2),
                        niv2_code = tronquer(table_codes$code, 3)) %>%
  mutate(niv1 = factor(as.integer(factor(niv1_code))), niv2 = factor(etiq(niv2_code)))
print(table(partition$niv2_code))

# --- 2.3 Ordination dans l'espace floristique (PCA, NMDS) --------------------
etiq.releves <- FALSE   # TRUE : étiquette les relevés sur les ordinations
pca <- rda(spe.hel)
ev  <- pca$CA$eig
pct <- 100 * ev / sum(ev)
bs  <- bstick(length(ev), sum(ev))
r_bs   <- rle(as.logical(ev > bs))   # axes consécutifs au-dessus du bâton brisé
n.axes <- if (isTRUE(r_bs$values[1])) r_bs$lengths[1] else 0
cat(sprintf("Axes informatifs (bâton brisé) : %d / %d\n", n.axes, length(ev)))
print(round(summary(pca)$cont$importance[, 1:6], 4))

nshow <- min(20, length(ev))
barplot(ev[1:nshow], names.arg = 1:nshow, col = "grey80",
        main = "Valeurs propres (PCA) vs bâton brisé", xlab = "Axe", ylab = "Valeur propre")
lines(seq_len(nshow) * 1.2 - 0.5, bs[1:nshow], col = "red", lwd = 2, type = "o", pch = 16, cex = 0.6)

sel.12 <- spe_select_axes(1:2, n_val = 25)
sel.34 <- spe_select_axes(3:4, n_val = 25)

# Biplot PCA en scaling 1 [Borcard et al. 2018 ; Legendre & Legendre 2012, sect. 9.1] :
#   relevés = u * sqrt(n - 1) * sqrt(lambda) ; taxons = vecteurs propres U (comme cleanplot.pca()) ;
#   cercle d'équilibre de rayon sqrt(d / p), d = nombre d'axes représentés, p = dimensions de l'espace PCA (ncol(CA$v)).
# Étirement : flèches et cercle sont multipliés par un même facteur, tel que la plus longue flèche
#   mesure `etirement` x la plus petite étendue du nuage de relevés. Comme dans cleanplot.pca()
#   (Borcard et al. 2018), seules les longueurs relatives des flèches et du cercle sont interprétables.
biplot_pca <- function(ord, axes, sel, groupe, pal, etirement = 0.45, etiq_releves = FALSE,
                       taille_taxons = taille_texte) {
  ev  <- ord$CA$eig
  pct <- 100 * ev / sum(ev)
  sit <- sweep(ord$CA$u[, axes] * sqrt(nrow(ord$CA$u) - 1), 2, sqrt(ev[axes]), "*")
  vec <- ord$CA$v[names(sel), axes, drop = FALSE]
  fact  <- etirement * min(apply(sit, 2, function(x) diff(range(x)))) / max(sqrt(rowSums(vec^2)))
  rayon <- sqrt(length(axes) / ncol(ord$CA$v)) * fact
  th    <- seq(0, 2 * pi, length.out = 200)
  d_sit <- data.frame(Axe1 = sit[, 1], Axe2 = sit[, 2], Groupe = factor(groupe), releve = rownames(sit))
  d_vec <- data.frame(Axe1 = vec[, 1] * fact, Axe2 = vec[, 2] * fact, taxon = rownames(vec))
  d_cer <- data.frame(Axe1 = rayon * cos(th), Axe2 = rayon * sin(th))
  p <- ggplot(d_sit, aes(Axe1, Axe2, colour = Groupe)) +
    geom_hline(yintercept = 0, linetype = 3, colour = "grey60") +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey60") +
    geom_point(size = 2, alpha = 0.85) +
    stat_ellipse(data = d_sit[d_sit$Groupe %in% names(which(table(d_sit$Groupe) >= 4)), ],
                 type = "norm", linewidth = 0.5) +
    geom_path(data = d_cer, inherit.aes = FALSE, aes(Axe1, Axe2), colour = "grey40", linewidth = 0.3) +
    geom_segment(data = d_vec, inherit.aes = FALSE, aes(0, 0, xend = Axe1, yend = Axe2),
                 arrow = arrow(length = unit(0.12, "cm")), colour = "grey25", linewidth = 0.3) +
    geom_text_repel(data = d_vec, inherit.aes = FALSE, aes(Axe1, Axe2, label = taxon),
                    size = taille_taxons, colour = "grey25", max.overlaps = Inf) +
    scale_colour_manual(values = pal) +
    coord_equal() +
    labs(x = sprintf("PC%d (%s %%)", axes[1], num(pct[axes[1]])),
         y = sprintf("PC%d (%s %%)", axes[2], num(pct[axes[2]])), colour = "Groupe") +
    theme_tm("minimal")
  if (etiq_releves) p <- p + geom_text(aes(label = releve), size = 2.2, vjust = -0.7,
                                       show.legend = FALSE, check_overlap = TRUE)
  p
}

# Biplots PCA de premier niveau : axes 1-2 (figure principale), axes 3-4 (annexe ordination)
pal.ref <- setNames(cols.ref, etiq(names(cols.ref)))
fig_gg(biplot_pca(pca, axes = 1:2, sel = sel.12, groupe = etiq(part.fin), pal = pal.ref,
                  etirement = 0.45, etiq_releves = etiq.releves,
                  taille_taxons = (taille_police + 2) / .pt),       # noms des taxons : +2 pt
       "Figure_04", 16, 14)
fig_gg(biplot_pca(pca, axes = 3:4, sel = sel.34, groupe = etiq(part.fin), pal = pal.ref,
                  etirement = 0.45, etiq_releves = etiq.releves),
       "Figure_A12.1", 16, 14)

set.seed(123)
nmds <- monoMDS(spe.ch, y = scores(pca, display = "sites", choices = 1:2, scaling = 1), k = 2)
cat(sprintf("NMDS : stress = %.3f\n", nmds$stress))
vec.nmds <- scores(envfit(nmds$points, spe.hel[, names(sel.12), drop = FALSE],
                          permutations = 0), "vectors")
d_sit <- data.frame(Axe1 = nmds$points[, 1], Axe2 = nmds$points[, 2],
                    Groupe = factor(etiq(part.fin)), releve = rownames(comm))
d_vec <- data.frame(Axe1 = vec.nmds[, 1], Axe2 = vec.nmds[, 2], taxon = rownames(vec.nmds))
d_vec[, 1:2] <- d_vec[, 1:2] * 0.45 * min(diff(range(d_sit$Axe1)), diff(range(d_sit$Axe2))) /
  max(sqrt(rowSums(d_vec[, 1:2]^2)))
p_nmds <- ggplot(d_sit, aes(Axe1, Axe2, colour = Groupe)) +
  geom_hline(yintercept = 0, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey60") +
  geom_point(size = 2, alpha = 0.85) +
  stat_ellipse(data = d_sit[d_sit$Groupe %in% names(which(table(d_sit$Groupe) >= 4)), ],
               type = "norm", linewidth = 0.5) +
  geom_segment(data = d_vec, inherit.aes = FALSE, aes(0, 0, xend = Axe1, yend = Axe2),
               arrow = arrow(length = unit(0.12, "cm")), colour = "grey25", linewidth = 0.3) +
  geom_text_repel(data = d_vec, inherit.aes = FALSE, aes(Axe1, Axe2, label = taxon),
                  size = taille_texte, colour = "grey25", max.overlaps = Inf) +
  scale_colour_manual(values = pal.ref) +
  coord_equal() +
  labs(x = "NMDS 1", y = "NMDS 2", colour = "Groupe") +
  theme_tm("minimal")
if (etiq.releves) p_nmds <- p_nmds + geom_text(aes(label = releve), size = 2.2, vjust = -0.7,
                                               show.legend = FALSE, check_overlap = TRUE)
fig_gg(p_nmds, "Figure_A12.2", 16, 14)

# Deuxième niveau de structure : PCA par groupe principal
for (noeud.ord in grp.ref) {
  relv   <- table_codes$releve[grepl(paste0("^", gsub("\\.", "\\\\.", noeud.ord), "(\\.|$)"),
                                     table_codes$code)]
  comm.o <- comm[relv, , drop = FALSE]
  comm.o <- comm.o[, colSums(comm.o) > 0, drop = FALSE]
  part.o <- setNames(tronquer(table_codes$code[match(relv, table_codes$releve)],
                              length(strsplit(noeud.ord, "\\.")[[1]]) + 1), relv)
  part.o <- etiq(part.o[rownames(comm.o)])
  cols.o <- setNames(degrade(cols.ref[[noeud.ord]], length(unique(part.o))), sort(unique(part.o)))
  pca.o  <- rda(decostand(comm.o, method = "hellinger"))
  r_bs   <- rle(as.logical(pca.o$CA$eig > bstick(length(pca.o$CA$eig), sum(pca.o$CA$eig))))
  n.axes.o <- if (isTRUE(r_bs$values[1])) r_bs$lengths[1] else 0
  cat(sprintf("\n[%s] %d relevés, %d taxons | axes informatifs (bâton brisé) : %d\n",
              etiq(noeud.ord), nrow(comm.o), ncol(comm.o), n.axes.o))
  print(round(summary(pca.o)$cont$importance[, 1:min(6, length(pca.o$CA$eig))], 4))
  if (n.axes.o >= 2) {
    sel.o  <- spe_select_axes(1:2, ord = pca.o, n_val = 15)
    fig_gg(biplot_pca(pca.o, axes = 1:2, sel = sel.o, groupe = part.o, pal = cols.o,
                      etirement = 0.45, etiq_releves = etiq.releves),
           sprintf("Figure_A12.%d", 2 + match(noeud.ord, grp.ref)), 16, 14)
  }
}

# --- 2.4 Co-inertie des variables floristiques et structurales ---------------
set.seed(123)
releves <- intersect(rownames(df2), rownames(comm))
df2  <- df2[releves, , drop = FALSE]
flor <- comm[releves, , drop = FALSE]
flor <- flor[, colSums(flor) > 0, drop = FALSE]
groupes <- partition[match(releves, partition$NumRel), ]
stopifnot(identical(groupes$NumRel, releves))

flor.hel  <- decostand(flor, "hellinger")
dudi.flor <- dudi.pca(flor.hel, center = TRUE, scale = FALSE, scannf = FALSE, nf = 2)
dudi.stru <- dudi.pca(df2,      center = TRUE, scale = TRUE,  scannf = FALSE, nf = 2)
stopifnot(isTRUE(all.equal(dudi.flor$lw, dudi.stru$lw)))

coia <- coinertia(dudi.flor, dudi.stru, scannf = FALSE, nf = 2)
rt   <- randtest(coia, nrepet = 999)
cat(sprintf("CoIA | RV = %.3f | p = %.4f | axes 1-2 = %.1f %%\n",
            coia$RV, rt$pvalue, 100 * sum(coia$eig[1:2]) / sum(coia$eig)))
coia_summary <- summary(coia)
print(coia_summary$EigDec)
print(coia_summary$InerX); print(coia_summary$InerY)

contrib_stru <- cor(df2, coia$mY[, 1:2]) %>% as.data.frame() %>%
  rownames_to_column("variable") %>% setNames(c("variable", "cor_axe1", "cor_axe2")) %>%
  arrange(desc(pmax(abs(cor_axe1), abs(cor_axe2))))
contrib_flor <- cor(flor.hel, coia$mX[, 1:2]) %>% as.data.frame() %>%
  rownames_to_column("genre") %>% setNames(c("genre", "cor_axe1", "cor_axe2")) %>%
  filter(pmax(abs(cor_axe1), abs(cor_axe2)) >= 0.3) %>%
  arrange(desc(pmax(abs(cor_axe1), abs(cor_axe2))))
print(contrib_stru); print(contrib_flor)

coia_sc <- data.frame(releve = releves,
                      x_flor = coia$mX[, 1], y_flor = coia$mX[, 2],
                      x_stru = coia$mY[, 1], y_stru = coia$mY[, 2],
                      niv1 = groupes$niv1)

echelle_vecteurs <- 2.2 * mean(c(sd(coia_sc$x_flor), sd(coia_sc$y_flor))) /
  max(abs(c(contrib_stru$cor_axe1, contrib_stru$cor_axe2)))
top_flor <- head(contrib_flor, 12)   # genres les plus corrélés aux axes (déjà triés)
p_coia <- ggplot(coia_sc) +
  geom_hline(yintercept = 0, linetype = 3, colour = "grey70") +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey70") +
  geom_segment(aes(x_flor, y_flor, xend = x_stru, yend = y_stru, colour = niv1),
               arrow = arrow(length = unit(0.07, "cm")), linewidth = 0.18, alpha = 0.65) +
  stat_ellipse(aes(x_flor, y_flor, colour = niv1), linetype = 1, linewidth = 0.7) +
  stat_ellipse(aes(x_stru, y_stru, colour = niv1), linetype = 2, linewidth = 0.7) +
  geom_point(aes(x_flor, y_flor, colour = niv1), size = 1) +
  geom_segment(data = contrib_stru, inherit.aes = FALSE,
               aes(x = 0, y = 0, xend = cor_axe1 * echelle_vecteurs, yend = cor_axe2 * echelle_vecteurs),
               colour = "black", linewidth = 0.3, arrow = arrow(length = unit(0.2, "cm"))) +
  geom_text_repel(data = contrib_stru, inherit.aes = FALSE,
                  aes(x = cor_axe1 * echelle_vecteurs, y = cor_axe2 * echelle_vecteurs,
                      label = lib_var(variable)),
                  size = taille_texte, segment.size = 0.2, min.segment.length = 0, force = 3,
                  max.overlaps = Inf) +
  geom_segment(data = top_flor, inherit.aes = FALSE,
               aes(x = 0, y = 0, xend = cor_axe1 * echelle_vecteurs, yend = cor_axe2 * echelle_vecteurs),
               colour = "grey40", linewidth = 0.3, arrow = arrow(length = unit(0.15, "cm"))) +
  geom_text_repel(data = top_flor, inherit.aes = FALSE,
                  aes(x = cor_axe1 * echelle_vecteurs, y = cor_axe2 * echelle_vecteurs, label = genre),
                  size = taille_texte, colour = "grey25", segment.size = 0.2,
                  min.segment.length = 0, force = 3, max.overlaps = Inf) +
  scale_colour_manual(values = pal.ref) +
  coord_equal() +
  labs(x = "Axe 1", y = "Axe 2", colour = "Groupe") +
  theme_tm("minimal")
fig_gg(p_coia, "Figure_05", 16, 14)

# --- 2.5 Ordination contrainte dans l'espace environnemental -----------------
set.seed(123)
nperm <- 999   # permutations de toute la section (ordiR2step, anova.cca)
part_env <- partition[match(communs, partition$NumRel), ]
stopifnot(identical(part_env$NumRel, communs))
cols.g1 <- setNames(hcl.colors(nlevels(part_env$niv1), "Dark 3"), levels(part_env$niv1))

# Sélection des variables explicatives
X_cont <- do.call(cbind, lapply(cont_retenus, function(v)        # termes linéaire et quadratique
  setNames(as.data.frame(poly(env[[v]], 2)), paste0(v, c("_1", "_2")))))
rownames(X_cont) <- communs
m0 <- rda(spe.hel.env ~ 1, data = X_cont)
m1 <- rda(spe.hel.env ~ ., data = X_cont)
cat(sprintf("R2adj du modèle complet : %.3f\n", RsquareAdj(m1)$adj.r.squared))
sel <- ordiR2step(m0, scope = formula(m1), direction = "forward",
                  R2scope = TRUE, permutation = how(nperm = nperm))
termes_sel <- attr(terms(sel), "term.labels")
cat("Termes sélectionnés :", paste(termes_sel, collapse = ", "), "\n")
env_sel <- X_cont[, termes_sel, drop = FALSE]

# Ordination contrainte
rda.sel <- rda(spe.hel.env ~ ., data = env_sel)
print(round(vif.cca(rda.sel), 2))
cat(sprintf("RDA : R2 = %.3f | R2adj = %.3f\n",
            RsquareAdj(rda.sel)$r.squared, RsquareAdj(rda.sel)$adj.r.squared))
a_sel <- anova.cca(rda.sel, permutations = nperm)
print(a_sel)
print(anova.cca(rda.sel, by = "axis",  permutations = nperm))

sel.sp <- spe_select_axes(1:2, ord = rda.sel, n_val = 15)
# Triplot RDA en scaling 1, scores des sites "lc" (mêmes éléments que triplot.rda())
ev.rda  <- c(rda.sel$CCA$eig, rda.sel$CA$eig)
sit.rda <- sweep(rda.sel$CCA$u[, 1:2] * sqrt(nrow(rda.sel$CCA$u) - 1), 2, sqrt(ev.rda[1:2]), "*")
spe.rda <- rda.sel$CCA$v[names(sel.sp), 1:2]
bp.rda  <- sweep(rda.sel$CCA$biplot[, 1:2], 2, sqrt(ev.rda[1:2] / rda.sel$tot.chi), "*")
r_sit   <- max(sqrt(rowSums(sit.rda^2)))                      # étirement 'optimum' des flèches
spe.rda <- spe.rda * r_sit / max(sqrt(rowSums(spe.rda^2)))
bp.rda  <- bp.rda  * r_sit / max(sqrt(rowSums(bp.rda^2))) * 1.1
pct.rda  <- 100 * ev.rda[1:2] / rda.sel$tot.chi               # % de la variance totale
pctc.rda <- 100 * ev.rda[1:2] / sum(rda.sel$CCA$eig)          # % de la variance contrainte
d_rda <- data.frame(Axe1 = sit.rda[, 1], Axe2 = sit.rda[, 2], Groupe = factor(etiq(part_env$niv1)))
d_spe <- data.frame(Axe1 = spe.rda[, 1], Axe2 = spe.rda[, 2], nom = rownames(spe.rda))
d_env <- data.frame(Axe1 = bp.rda[, 1],  Axe2 = bp.rda[, 2],  nom = rownames(bp.rda))
p_rda <- ggplot(d_rda, aes(Axe1, Axe2, colour = Groupe)) +
  geom_hline(yintercept = 0, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey60") +
  geom_point(size = 1.6, alpha = 0.85) +
  stat_ellipse(type = "norm", level = 0.95, linewidth = 0.6) +   # ellipses 95 %
  geom_segment(data = d_spe, inherit.aes = FALSE, aes(0, 0, xend = Axe1, yend = Axe2),
               arrow = arrow(length = unit(0.12, "cm")), colour = "grey40", linewidth = 0.3) +
  geom_text_repel(data = d_spe, inherit.aes = FALSE, aes(Axe1, Axe2, label = nom),
                  size = taille_texte, colour = "grey25", segment.size = 0.2,
                  max.overlaps = Inf) +
  geom_segment(data = d_env, inherit.aes = FALSE, aes(0, 0, xend = Axe1, yend = Axe2),
               arrow = arrow(length = unit(0.18, "cm")), colour = "black", linewidth = 0.45) +
  geom_text_repel(data = d_env, inherit.aes = FALSE, aes(Axe1, Axe2, label = nom),
                  size = taille_texte, colour = "black", fontface = "bold", segment.size = 0.2,
                  max.overlaps = Inf) +
  scale_colour_manual(values = setNames(cols.ref, etiq(names(cols.ref)))) +
  coord_equal() +
  labs(x = sprintf("RDA1 (%s %% ; %s %%)", num(pct.rda[1]), num(pctc.rda[1])),   # % var. totale ; % var. contrainte
       y = sprintf("RDA2 (%s %% ; %s %%)", num(pct.rda[2]), num(pctc.rda[2])),
       colour = "Groupe") +
  theme_tm("minimal")
fig_gg(p_rda, "Figure_06", 16, 14)

# Partitionnement de la variance zonale et azonale
base_terme <- function(t) sub("_[12]$", "", t)
Zsel <- env_sel[, base_terme(termes_sel) %in% vars_zonales_cont,  drop = FALSE]
Asel <- env_sel[, base_terme(termes_sel) %in% vars_azonales_cont, drop = FALSE]
cat("Zonal :", paste(colnames(Zsel), collapse = ", "),
    "| Azonal :", paste(colnames(Asel), collapse = ", "), "\n")
vp_za <- varpart(spe.hel.env, Zsel, Asel)
print(vp_za)
rda_zon_pur <- rda(spe.hel.env, Zsel, Asel)
rda_azo_pur <- rda(spe.hel.env, Asel, Zsel)
a_zon <- anova.cca(rda_zon_pur, permutations = nperm)
print(a_zon)
a_azo <- anova.cca(rda_azo_pur, permutations = nperm)
print(a_azo)

# Partitionnement de la variance environnementale et géographique
vp <- varpart(spe.hel.env, env_sel, massif)
print(vp)

dat_vp <- data.frame(env_sel, massif, check.names = FALSE)
form_a <- as.formula(paste("spe.hel.env ~", paste(colnames(env_sel), collapse = " + "),
                           "+ Condition(", var_massif, ")"))
form_c <- as.formula(paste("spe.hel.env ~", var_massif, "+ Condition(",
                           paste(colnames(env_sel), collapse = " + "), ")"))
rda_env_pur    <- rda(form_a, data = dat_vp)
rda_massif_pur <- rda(form_c, data = dat_vp)
print(RsquareAdj(rda_env_pur))
a_env <- anova.cca(rda_env_pur, permutations = nperm)
print(a_env)
ctrl_blocs <- how(within = Within(type = "free"), blocks = massif[[var_massif]], nperm = nperm)
print(anova.cca(rda_env_pur, permutations = ctrl_blocs))
print(RsquareAdj(rda_massif_pur))
a_massif <- anova.cca(rda_massif_pur, permutations = nperm)
print(a_massif)
rda_env_massif <- rda(spe.hel.env ~ ., data = dat_vp)            # modèle complet [a+b+c]
a_env_massif <- anova.cca(rda_env_massif, permutations = nperm)
print(a_env_massif)

# Tableau des fractions (ordre de vegan : [a] = X1|X2, [b] = X2|X1, [c] commun, [d] résidus)
# Modèles testables (complet, purs) : ddl, R2, R2 ajusté, F et p ; [c] et [d] : R2 ajusté seul
ligne <- function(nom, m, a)
  data.frame(fraction = nom, ddl = a$Df[1], ddl_res = a$Df[2],
             R2 = RsquareAdj(m)$r.squared, R2ajuste = RsquareAdj(m)$adj.r.squared,
             F = a$F[1], p = a$`Pr(>F)`[1])
fractions <- function(v, noms, m_tot, a_tot, m_a, a_a, m_b, a_b)
  rbind(ligne("complet [a+b+c]", m_tot, a_tot),
        ligne(paste(noms[1], "pur [a]"), m_a, a_a),
        ligne(paste(noms[2], "pur [b]"), m_b, a_b),
        data.frame(fraction = c("partagée [c]", "résiduelle [d]"), ddl = NA, ddl_res = NA, R2 = NA,
                   R2ajuste = v$part$indfract$Adj.R.square[3:4], F = NA, p = NA))
res_fractions <- rbind(
  cbind(partitionnement = "zonal / azonal",
        fractions(vp_za, c("zonal", "azonal"), rda.sel, a_sel,
                  rda_zon_pur, a_zon, rda_azo_pur, a_azo)),
  cbind(partitionnement = "environnement / massif",
        fractions(vp, c("environnement", "massif"), rda_env_massif, a_env_massif,
                  rda_env_pur, a_env, rda_massif_pur, a_massif)))
res_fractions[, c("R2", "R2ajuste", "F")] <- round(res_fractions[, c("R2", "R2ajuste", "F")], 3)
print(res_fractions, row.names = FALSE)

# =============================================================================
# 3. OBJECTIF 2 — CARACTÉRISATION DES GROUPEMENTS
# =============================================================================

# --- 3.1 Caractérisation taxonomique (IndVal) --------------------------------
set.seed(123)
profondeurs <- 2:max(lengths(strsplit(table_codes$code, "\\.")))
comm_ord    <- comm[table_codes$releve, , drop = FALSE]
partitions_p <- setNames(lapply(profondeurs, function(p) tronquer(table_codes$code, p)),
                         as.character(profondeurs))

res_prof <- list()
for (p in profondeurs) {
  mp <- multipatt(comm_ord, partitions_p[[as.character(p)]], func = "IndVal.g", duleg = TRUE,
                  control = how(nperm = 999))
  mp$sign$p.adj <- p.adjust(mp$sign$p.value, method = "BH")
  res_prof[[as.character(p)]] <- data.frame(
    profondeur = p, taxon = rownames(mp$sign), groupe = colnames(mp$A)[mp$sign$index],
    indval = mp$sign$stat, p_adj = mp$sign$p.adj,
    A_specificite = mp$A[cbind(seq_len(nrow(mp$A)), mp$sign$index)],
    B_fidelite    = mp$B[cbind(seq_len(nrow(mp$B)), mp$sign$index)],
    row.names = NULL)
}
indic_tous <- do.call(rbind, res_prof)
indic_tous$groupe <- etiq(indic_tous$groupe)
indic_tous <- indic_tous[indic_tous$p_adj <= 0.05, ]

indic_tous$lowerCI <- NA_real_; indic_tous$upperCI <- NA_real_
for (p in profondeurs) {
  idx <- which(indic_tous$profondeur == p)
  if (!length(idx)) next
  tx <- unique(indic_tous$taxon[idx])
  sa <- strassoc(comm_ord[, tx, drop = FALSE], cluster = partitions_p[[as.character(p)]],
                 func = "IndVal.g", nboot = 999)
  cle <- cbind(match(indic_tous$taxon[idx], rownames(sa$lowerCI)),
               match(indic_tous$groupe[idx], etiq(colnames(sa$lowerCI))))   # groupes déjà étiquetés
  indic_tous$lowerCI[idx] <- sa$lowerCI[cle]
  indic_tous$upperCI[idx] <- sa$upperCI[cle]
}
indic_tous <- indic_tous[indic_tous$lowerCI > 0, ]

# Un taxon n'est retenu que pour le groupe (tous niveaux confondus) où son IndVal est la plus haute
indic_tous <- indic_tous[order(indic_tous$taxon, -indic_tous$indval), ]
indic_tous <- indic_tous[!duplicated(indic_tous$taxon), ]
indic_tous <- indic_tous[order(indic_tous$profondeur, indic_tous$groupe, -indic_tous$indval), ]
indic_tous$qualif <- cut(indic_tous$indval, breaks = c(-Inf, 0.50, 0.70, Inf),
                         labels = c("faible", "fort", "robuste"))
cat(sprintf("Couples taxon x groupe robustes : %d\n", nrow(indic_tous)))
print(table(indic_tous$profondeur, indic_tous$qualif))

# Effectifs : relevés du groupe, relevés du groupe contenant le taxon (= B x n_groupe), relevés totaux
indic_tous$n_groupe <- mapply(function(p, g) sum(etiq(partitions_p[[as.character(p)]]) == g),
                              indic_tous$profondeur, indic_tous$groupe)
indic_tous$n_pres <- round(indic_tous$B_fidelite * indic_tous$n_groupe)
indic_tous$n_tot  <- colSums(comm_ord > 0)[indic_tous$taxon]
cols_AB <- c("profondeur", "groupe", "taxon", "indval", "A_specificite", "B_fidelite",
             "n_pres", "n_groupe", "n_tot")
cat("\n50 taxons les plus spécifiques (A) :\n")
print(head(indic_tous[order(-indic_tous$A_specificite, -indic_tous$B_fidelite), cols_AB], 50),
      row.names = FALSE, digits = 2)
cat("\n50 taxons les plus fidèles (B) :\n")
print(head(indic_tous[order(-indic_tous$B_fidelite, -indic_tous$A_specificite), cols_AB], 50),
      row.names = FALSE, digits = 2)

# Taxons quasi exclusifs : spécificité (arrondie à 2 décimales, comme dans les tableaux) >= 0,95
# et fidélité > 0,3 (Tableau 8)
indic_tous$quasi_excl <- round(indic_tous$A_specificite, 2) >= 0.95 & indic_tous$B_fidelite > 0.3
cat(sprintf("\nTaxons quasi exclusifs : %d\n", sum(indic_tous$quasi_excl)))
print(indic_tous[indic_tous$quasi_excl, cols_AB], row.names = FALSE, digits = 2)

# Annexe 13 : genres indicateurs par groupement (IndVal [IC 95 %], A, B ; quasi-exclusifs marqués *)
annexe13 <- indic_tous[order(sub("\\..*$", "", indic_tous$groupe), indic_tous$profondeur,
                             indic_tous$groupe, -indic_tous$indval), ]
annexe13 <- data.frame(groupement = ifelse(annexe13$profondeur == 2, paste0("G", annexe13$groupe),
                                           paste0("SG", annexe13$groupe)),
                       genre = paste0(annexe13$taxon, ifelse(annexe13$quasi_excl, " *", "")),
                       IndVal_IC95 = sprintf("%s [%s–%s]", num(annexe13$indval, 2),
                                             num(annexe13$lowerCI, 2), num(annexe13$upperCI, 2)),
                       A = num(annexe13$A_specificite, 2), B = num(annexe13$B_fidelite, 2))
print(annexe13, row.names = FALSE)

top_indic <- indic_tous %>% group_by(profondeur, groupe) %>%
  slice_max(indval, n = 3, with_ties = FALSE) %>% ungroup()
print(as.data.frame(top_indic[, c("profondeur", "groupe", "taxon", "indval", "A_specificite", "B_fidelite")]))


# --- 3.2 Caractérisation structurelle ----------------------------------------
cmp1 <- comparer_groupes(df2, groupes$niv1, "Niveau 1 - groupes principaux")
figure_groupes(cmp1, df2, "Groupe floristique")
for (g in levels(groupes$niv1)) {
  idx <- which(groupes$niv1 == g)
  sg  <- droplevels(groupes$niv2[idx])
  if (nlevels(sg) < 2) next
  cmpg <- comparer_groupes(df2[idx, , drop = FALSE], sg, sprintf("Groupe %s - sous-groupes", g))
  figure_groupes(cmpg, df2[idx, , drop = FALSE], "Sous-groupe", sprintf("Figure_A14.%s", g),
                 pal = setNames(degrade(cols.ref[[paste0("1.", g)]], nlevels(sg)), levels(sg)))
}

vars_strates_rec <- c("strate_0_rec", "strate_0.5_rec", "strate_2_rec", "strate_4_rec",
                      "strate_8_rec", "strate_16_rec", "strate_24_rec")
labels_strates <- c("0–0,5 m", "0,5–2 m", "2–4 m", "4–8 m", "8–16 m", "16–24 m", "24–32 m")
profil_long <- df2[, vars_strates_rec, drop = FALSE] %>%
  rownames_to_column("NumRel") %>%
  mutate(niv1 = groupes$niv1[match(NumRel, releves)]) %>%
  pivot_longer(all_of(vars_strates_rec), names_to = "strate", values_to = "recouvrement") %>%
  mutate(strate = factor(strate, levels = vars_strates_rec, labels = labels_strates),
         recouvrement = recouvrement * 100)
lettres_profil <- cmp1$lettres %>%
  filter(descripteur %in% vars_strates_rec) %>%
  mutate(strate = factor(descripteur, levels = vars_strates_rec, labels = labels_strates),
         niv1 = factor(groupe, levels = levels(groupes$niv1)), x_pos = 108)
p_profil <- ggplot(profil_long, aes(x = strate, y = recouvrement)) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.35, size = 0.8, colour = "grey35") +
  geom_boxplot(outlier.shape = NA, width = 0.55, fill = "grey85", colour = "black",
               linewidth = 0.35, alpha = 0.85) +
  geom_text(data = lettres_profil, aes(x = strate, y = x_pos, label = lettre),
            inherit.aes = FALSE, size = taille_texte, fontface = "bold") +
  coord_flip(clip = "off") +
  facet_wrap(~ niv1, nrow = 1,
             labeller = labeller(niv1 = \(x) sprintf("Groupe %s (n = %d)", x,
                                                     table(groupes$niv1[match(rownames(df2), releves)])[x]))) +
  scale_y_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "Strate de hauteur", y = "Recouvrement (%)") +
  theme_tm() + theme(panel.grid.minor = element_blank())

# Ligne de canopée : panneau séparé (unité et échelle propres), accolé au profil
canop_df <- data.frame(canop_line = df2$canop_line,
                       niv1 = groupes$niv1[match(rownames(df2), releves)])
lettres_canop <- cmp1$lettres %>%
  filter(descripteur == "canop_line") %>%
  mutate(niv1 = factor(groupe, levels = levels(groupes$niv1)),
         y_pos = max(canop_df$canop_line, na.rm = TRUE) * 1.06)
# Bandeaux des facettes et panneau B colorés selon le groupe (mêmes couleurs que les autres figures)
cols_grp <- setNames(cols.g1[levels(groupes$niv1)], levels(groupes$niv1))
p_canop <- ggplot(canop_df, aes(x = niv1, y = canop_line, colour = niv1)) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.6, size = 0.8, show.legend = FALSE) +
  geom_boxplot(outlier.shape = NA, width = 0.55, fill = NA, linewidth = 0.5,
               show.legend = FALSE) +
  geom_text(data = lettres_canop, aes(x = niv1, y = y_pos, label = lettre),
            inherit.aes = FALSE, size = taille_texte, fontface = "bold") +
  scale_colour_manual(values = cols_grp) +
  scale_x_discrete(limits = rev(levels(groupes$niv1))) +   # groupe 1 en haut
  coord_flip(clip = "off") +
  labs(x = "Groupe", y = "Ligne de canopée") +
  theme_tm() + theme(panel.grid.minor = element_blank())
g_profil <- ggplotGrob(p_profil)
for (i in grep("^strip-t", g_profil$layout$name)) {
  lab <- g_profil$grobs[[i]]$grobs[[1]]$children[[2]]$children[[1]]$label
  g_profil$grobs[[i]]$grobs[[1]]$children[[1]]$gp$fill <-
    scales::alpha(cols_grp[sub("^Groupe (\\S+).*$", "\\1", lab)], 0.5)
}
fig_gg(wrap_elements(full = g_profil) / p_canop + plot_layout(heights = c(2.2, 1)) +
         plot_annotation(tag_levels = "A"),
       "Figure_07", 16, 15)

# --- 3.3 Caractérisation écologique ------------------------------------------
set.seed(123)
vars_gam <- c("bio01", "bio02", "bio12", "bio17")   # variables des GAM
print(round(vif.cca(rda(spe.hel.env ~ ., data = env[, vars_gam])), 2))
# GAM binomiaux : appartenance à chaque groupe (1) contre tous les autres relevés (0)
dat_gam <- data.frame(env[, vars_gam, drop = FALSE], niv1 = part_env$niv1)
gam_res <- list(
  "1" = gam(as.integer(niv1 == "1") ~ s(bio01, k = 5) + s(bio02, k = 5) + s(bio12, k = 5) + s(bio17, k = 5),
            data = dat_gam, family = binomial, method = "REML"),
  "2" = gam(as.integer(niv1 == "2") ~ s(bio01, k = 5) + s(bio02, k = 5) + s(bio12, k = 5) + s(bio17, k = 5),
            data = dat_gam, family = binomial, method = "REML"),
  "3" = gam(as.integer(niv1 == "3") ~ s(bio01, k = 5) + s(bio02, k = 5) + s(bio12, k = 5) + s(bio17, k = 5),
            data = dat_gam, family = binomial, method = "REML"))
for (g in names(gam_res)) {
  m <- gam_res[[g]]
  cat(sprintf("\n[groupe %s] présences = %d/%d | dev.expl = %.1f %%\n", g, sum(m$y), length(m$y),
              100 * summary(m)$dev.expl))
  print(round(summary(m)$s.table, 3))
}
# Diagnostics des GAM (annexe) : k-index (k' vs edf) et résidus quantiles simulés (DHARMa)
k_check <- do.call(rbind, lapply(names(gam_res), function(g) {
  kc <- k.check(gam_res[[g]])
  data.frame(groupe = g, terme = rownames(kc), round(kc, 3), row.names = NULL, check.names = FALSE)
}))
print(k_check)
# Concurvité (équivalent non linéaire de la colinéarité) ; 'estimate' ne dépend que des prédicteurs,
# communs à tous les groupes : un seul calcul suffit
print(round(concurvity(gam_res[[1]], full = TRUE), 2))
for (g in names(gam_res)) {
  p_fit <- fitted(gam_res[[g]])
  res_sim <- createDHARMa(simulatedResponse = replicate(1000, rbinom(length(p_fit), 1, p_fit)),
                          observedResponse = gam_res[[g]]$y,
                          fittedPredictedResponse = p_fit, integerResponse = TRUE)
  fig_base(sprintf("Figure_A15.%s", g), 16, 9, plot(res_sim, title = ""))
}
# Effets partiels (échelle logit) : forme de chaque terme, indépendante des autres ; traits : relevés
p_gam <- lapply(names(gam_res), function(g) {
  r <- gam_res[[g]]
  df_curve <- do.call(rbind, lapply(vars_gam, function(v) {
    grid <- data.frame(seq(min(env[[v]]), max(env[[v]]), length = 100)); names(grid) <- v
    for (w in setdiff(vars_gam, v)) grid[[w]] <- median(env[[w]])
    pr <- predict(r, newdata = grid, type = "terms", se.fit = TRUE)
    trm <- sprintf("s(%s)", v)
    data.frame(variable = v, x = grid[[v]], f = pr$fit[, trm], se = pr$se.fit[, trm])
  }))
  df_rug <- do.call(rbind, lapply(vars_gam, function(v)
    data.frame(variable = v, x = env[[v]], pres = part_env$niv1 == g)))
  ggplot(df_curve, aes(x, f)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_ribbon(aes(ymin = f - 1.96 * se, ymax = f + 1.96 * se), fill = cols.g1[[g]], alpha = 0.2) +
    geom_line(colour = cols.g1[[g]], linewidth = 1) +
    geom_rug(data = df_rug[!df_rug$pres, ], aes(x = x), inherit.aes = FALSE, colour = "grey70", sides = "b") +
    geom_rug(data = df_rug[df_rug$pres, ], aes(x = x), inherit.aes = FALSE, colour = cols.g1[[g]], sides = "t") +
    facet_wrap(~ variable, scales = "free", nrow = 1) +
    scale_x_continuous(guide = guide_axis(check.overlap = TRUE)) +
    labs(x = NULL, y = "Effet partiel (logit)", title = sprintf("Groupe %s", g)) +
    theme_tm()
})
fig_gg(wrap_plots(p_gam, ncol = 1), "Figure_08", 16, 16)
# Réponses sur l'échelle des probabilités (annexe) : chaque variable varie sur sa gamme, les trois
# autres sont fixées à leur médiane (tous relevés) ; intervalle à 95 % calculé sur l'échelle logit
# puis transformé, pour rester borné entre 0 et 1
p_gam_prob <- lapply(names(gam_res), function(g) {
  r <- gam_res[[g]]
  df_curve <- do.call(rbind, lapply(vars_gam, function(v) {
    grid <- data.frame(seq(min(env[[v]]), max(env[[v]]), length = 100)); names(grid) <- v
    for (w in setdiff(vars_gam, v)) grid[[w]] <- median(env[[w]])
    pr <- predict(r, newdata = grid, type = "link", se.fit = TRUE)
    data.frame(variable = v, x = grid[[v]], p = plogis(pr$fit),
               lwr = plogis(pr$fit - 1.96 * pr$se.fit), upr = plogis(pr$fit + 1.96 * pr$se.fit))
  }))
  df_rug <- do.call(rbind, lapply(vars_gam, function(v)
    data.frame(variable = v, x = env[[v]], pres = part_env$niv1 == g)))
  ggplot(df_curve, aes(x, p)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = cols.g1[[g]], alpha = 0.2) +
    geom_line(colour = cols.g1[[g]], linewidth = 1) +
    geom_rug(data = df_rug[!df_rug$pres, ], aes(x = x), inherit.aes = FALSE, colour = "grey70", sides = "b") +
    geom_rug(data = df_rug[df_rug$pres, ], aes(x = x), inherit.aes = FALSE, colour = cols.g1[[g]], sides = "t") +
    facet_wrap(~ variable, scales = "free_x", nrow = 1) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_x_continuous(guide = guide_axis(check.overlap = TRUE)) +
    labs(x = NULL, y = "Probabilité d'appartenance", title = sprintf("Groupe %s", g)) +
    theme_tm()
})
fig_gg(wrap_plots(p_gam_prob, ncol = 1), "Figure_A15.4", 16, 16)

# Comparaisons : même procédure que pour la structure (3.2)
# Niveau 1 : variables retenues par la RDA hors variables climatiques des GAM
vars_rda      <- c("bio01","bio02","bio12","bio17","slope","cti","northness")   # variables retenues par la sélection ascendante
vars_cmp_niv1 <- setdiff(vars_rda, vars_gam)
cmp_env1 <- comparer_groupes(env[, vars_cmp_niv1, drop = FALSE], part_env$niv1,
                             "Environnement - niveau 1")
figure_groupes(cmp_env1, env[, vars_cmp_niv1, drop = FALSE], "Groupe floristique", "Figure_A16.1",
               hauteur = 9, pal = pal.ref)
# Niveau 2 : variables retenues par la RDA, sous-groupes comparés au sein de chaque groupe
for (g in levels(part_env$niv1)) {
  idx <- which(part_env$niv1 == g)
  sg  <- droplevels(part_env$niv2[idx])
  if (nlevels(sg) < 2) next
  cmp_envg <- comparer_groupes(env[idx, vars_rda, drop = FALSE], sg,
                               sprintf("Environnement - groupe %s, sous-groupes", g))
  figure_groupes(cmp_envg, env[idx, vars_rda, drop = FALSE], "Sous-groupe",
                 sprintf("Figure_A16.%d", 1 + as.integer(g)),
                 pal = setNames(degrade(cols.ref[[paste0("1.", g)]], nlevels(sg)), levels(sg)))
}

# --- 3.4 Figure de synthèse par groupe ---------------------------------------
# Profil de recouvrement (barres : médiane ; traits : IQR, par strate), climat (variables des GAM)
# et localisation des relevés (autres groupes en gris : plan d'échantillonnage).
# Sous-groupes : dégradé (clair -> foncé) de la couleur du groupe (cols.ref).
# La carte utilise ggplot2::map_data(), qui nécessite le paquet maps.
vars_clim <- c(bio01 = "bio01 (°C)", bio02 = "bio02 (°C)", bio12 = "bio12 (mm)", bio17 = "bio17 (mm)")
bornes_clim <- env[, names(vars_clim)] %>%          # échelles communes à tous les groupes
  pivot_longer(everything(), names_to = "variable", values_to = "valeur") %>%
  group_by(variable) %>% summarise(valeur = range(valeur), .groups = "drop") %>%
  mutate(variable = factor(vars_clim[variable], levels = vars_clim))
reorder_within <- function(x, by, within)            # ordre des taxons propre à chaque facette
  reorder(paste(x, within, sep = "___"), by)

figure_synthese <- function(g) {
  sg  <- sort(unique(part_env$niv2_code[part_env$niv1_code == g]))
  ns  <- table(part_env$niv2_code)[sg]
  lab <- setNames(sprintf("%s (n = %d)", etiq(sg), ns), sg)
  pal <- setNames(degrade(cols.ref[[g]], length(sg)), sg)
  pal_e <- setNames(unname(pal), etiq(sg))

  prof <- df2[groupes$niv1_code == g, vars_strates_rec, drop = FALSE] %>%
    rownames_to_column("NumRel") %>%
    mutate(sg = factor(groupes$niv2_code[match(NumRel, groupes$NumRel)], levels = sg)) %>%
    pivot_longer(all_of(vars_strates_rec), names_to = "strate", values_to = "rec") %>%
    mutate(strate = factor(strate, levels = vars_strates_rec, labels = labels_strates)) %>%
    group_by(sg, strate) %>%
    summarise(med = median(rec), q1 = quantile(rec, 0.25), q3 = quantile(rec, 0.75), .groups = "drop")
  p_prof <- ggplot(prof, aes(strate, 100 * med, fill = sg,
                             group = factor(sg, levels = rev(levels(sg))))) +   # 1er sous-groupe en haut
    geom_col(position = position_dodge(0.8), width = 0.65) +
    geom_errorbar(aes(ymin = 100 * q1, ymax = 100 * q3), position = position_dodge(0.8),
                  width = 0.3, linewidth = 0.3, colour = "grey25") +
    coord_flip() + scale_fill_manual(values = pal, labels = lab) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Strate de hauteur", y = "Recouvrement (%, médiane et IQR)", fill = NULL) +
    theme_tm()

  clim <- env[part_env$niv1_code == g, names(vars_clim)] %>%
    mutate(sg = factor(part_env$niv2_code[part_env$niv1_code == g], levels = sg)) %>%
    pivot_longer(-sg, names_to = "variable", values_to = "valeur") %>%
    mutate(variable = factor(vars_clim[variable], levels = vars_clim))
  p_clim <- ggplot(clim, aes(sg, valeur, fill = sg)) +
    geom_blank(data = bornes_clim, aes(x = 1, y = valeur), inherit.aes = FALSE) +
    geom_boxplot(outlier.size = 0.6, linewidth = 0.3, show.legend = FALSE) +
    facet_wrap(~ variable, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = pal) +
    scale_x_discrete(labels = etiq(sg)) +
    labs(x = NULL, y = NULL) +
    theme_tm()

  pts <- data.frame(x = env$Long_n, y = env$Lat_n, sg = part_env$niv2_code) %>%
    mutate(dans = sg %in% names(pal)) %>% arrange(dans)
  # Échelle (km, unité donnée en légende) et flèche du nord
  xl <- range(env$Long_n) + c(-0.3, 0.3); yl <- range(env$Lat_n) + c(-0.3, 0.3)
  km_deg <- 111.32 * cos(mean(yl) * pi / 180)          # km par degré de longitude
  ech_km <- 50; ech_x <- xl[1] + 0.06 * diff(xl) + c(0, ech_km / 2, ech_km) / km_deg
  ech_y  <- yl[1] + 0.06 * diff(yl); h_tic <- 0.012 * diff(yl)
  n_x <- xl[2] - 0.08 * diff(xl); n_y <- yl[2] - c(0.18, 0.06) * diff(yl)
  p_carte <- ggplot(pts, aes(x, y)) +
    geom_polygon(data = map_data("world", region = "Madagascar"), aes(long, lat, group = group),
                 fill = "grey95", colour = "grey60", linewidth = 0.3) +
    geom_point(data = filter(pts, !dans), colour = "grey70", size = 1.2) +
    geom_point(data = filter(pts, dans), aes(colour = sg), size = 1.8, show.legend = FALSE) +
    scale_colour_manual(values = pal) +
    annotate("segment", x = ech_x[1], xend = ech_x[3], y = ech_y, yend = ech_y, linewidth = 0.5) +
    annotate("segment", x = ech_x, xend = ech_x, y = ech_y, yend = ech_y + h_tic, linewidth = 0.5) +
    annotate("text", x = ech_x[c(1, 3)], y = ech_y + 2.5 * h_tic, label = c(0, ech_km),
             size = taille_texte, vjust = 0) +
    annotate("segment", x = n_x, xend = n_x, y = n_y[1], yend = n_y[2], linewidth = 0.6,
             arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
    annotate("text", x = n_x, y = n_y[2] + 0.015 * diff(yl), label = "N", size = taille_texte,
             fontface = "bold", vjust = 0) +
    coord_quickmap(xlim = xl, ylim = yl) +
    labs(x = NULL, y = NULL) +
    theme_tm()

  ind <- indic_tous %>% filter(groupe %in% etiq(sg)) %>%
    group_by(groupe) %>% slice_max(indval, n = 5, with_ties = FALSE) %>% ungroup() %>%
    mutate(sg = factor(groupe, levels = etiq(sg)),
           taxon = reorder_within(taxon, indval, sg))
  p_ind <- ggplot(ind, aes(y = taxon)) +
    geom_segment(aes(x = 0, xend = indval, yend = taxon, colour = groupe), linewidth = 2.5,
                 show.legend = FALSE) +
    geom_point(aes(x = A_specificite, shape = "A (spécificité)"), size = 2) +
    geom_point(aes(x = B_fidelite, shape = "B (fidélité)"), size = 2) +
    facet_wrap(~ sg, scales = "free_y", nrow = 1) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_colour_manual(values = pal_e) + scale_shape_manual(values = c(17, 15)) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    labs(x = "IndVal (barre), A et B (symboles)", y = NULL, shape = NULL) +
    theme_tm() + theme(axis.text.y = element_text(face = "italic"))

  ((p_prof | p_carte) / p_clim / p_ind) +
    plot_layout(guides = "collect", heights = c(1.3, 1, 0.8)) +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", legend.direction = "vertical",
            panel.grid.minor = element_blank())
}
for (g in grp.ref) fig_gg(figure_synthese(g), sprintf("Figure_%02d", 8 + match(g, grp.ref)), 16, 22)

# --- 3.5 Comparaison avec la littérature -------------------------------------
seuil.indval.confront <- 0.5   # IndVal minimale des taxons comparés aux listes de la littérature
TYPES_GAUTIER <- c("Medium-altitude moist evergreen forest", "Secondary humid forest and  thicket",
                   "Moist semi-deciduous forest", "Dry deciduous forest", "Riparian forest")
LIB_GAUTIER   <- c("Med-humid", "Secon. humid", "Semi-decid.", "Dry", "Riparian")
TYPES_MOATSMITH <- c("Humid forest (5.1)", "Degraded humid forest (5.2)",
                     "Western dry forest (5.8)")
LIB_MOATSMITH   <- c("humid", "degraded humid", "west. dry")

ref <- read.csv(file.path(dir_donnees, "taxons_typologieG_MS/TypeVeg_genres.csv"),
                encoding = "UTF-8", sep = ";", stringsAsFactors = FALSE)
listes_genres <- function(types) {
  r <- unique(ref[ref$type %in% types, c("type", "genre")])
  l <- split(r$genre, r$type)
  setNames(lapply(types, function(t) if (is.null(l[[t]])) character(0) else sort(l[[t]])), types)
}
L_gautier   <- listes_genres(TYPES_GAUTIER)
L_moatsmith <- listes_genres(TYPES_MOATSMITH)

table_brute <- function(profondeur, L, libelles) {
  sub <- indic_tous[indic_tous$profondeur == profondeur & indic_tous$indval > seuil.indval.confront, ]
  grp <- sort(unique(sub$groupe))
  M <- matrix(0L, length(grp), length(L), dimnames = list(grp, names(L)))
  for (g in grp) for (t in names(L)) M[g, t] <- sum(sub$taxon[sub$groupe == g] %in% L[[t]])
  colnames(M) <- sprintf("%s (%d)", libelles, sapply(L, length))
  rownames(M) <- sprintf("%s (%d)", grp, sapply(grp, function(g) sum(sub$groupe == g)))
  M
}
ratio_par_type <- function(M)
  sweep(M, 2, pmax(as.integer(sub(".*\\((\\d+)\\)$", "\\1", colnames(M))), 1), "/")

PROFONDEURS <- sort(unique(indic_tous$profondeur))
brutes <- list()
for (p in PROFONDEURS) {
  brutes[[paste0("gautier_p",   p)]] <- table_brute(p, L_gautier,   LIB_GAUTIER)
  brutes[[paste0("moatsmith_p", p)]] <- table_brute(p, L_moatsmith, LIB_MOATSMITH)
}
ratios <- lapply(brutes, ratio_par_type)
print(brutes)

pan <- function(nm, titre) {
  M <- ratios[[nm]]; B <- brutes[[nm]]
  d <- as.data.frame(as.table(M)); names(d) <- c("groupe", "type", "r")
  d$obs <- as.vector(B)
  d$groupe <- factor(d$groupe, levels = rev(rownames(M)))
  d$type   <- factor(d$type, levels = colnames(M))
  d$etq <- ifelse(d$r == 0, "", sprintf("%.0f%%\n(%d)", 100 * d$r, d$obs))
  ggplot(d, aes(type, groupe, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = etq), size = taille_texte, fontface = "bold", lineheight = 0.85,
              colour = ifelse(d$r > 0.5, "white", "grey15")) +
    scale_fill_gradient(low = "#FFF7BC", high = "#B10026", na.value = "grey96", limits = c(0, 1)) +
    labs(title = titre, x = NULL, y = NULL) +
    theme_tm("minimal") +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          panel.grid = element_blank(), legend.position = "none",
          plot.title = element_text(size = taille_police, face = "bold"))
}
nom_prof <- c("2" = "groupes", "3" = "sous-groupes")
p_confront <- wrap_plots(lapply(PROFONDEURS, function(p) pan(paste0("gautier_p", p),
                                                             paste("Gautier et al. —", nom_prof[as.character(p)]))), nrow = 1) /
  wrap_plots(lapply(PROFONDEURS, function(p) pan(paste0("moatsmith_p", p),
                                                 paste("Moat & Smith —", nom_prof[as.character(p)]))), nrow = 1)
fig_gg(p_confront, "Figure_A18", 16, 18)

# Tableau A18.1 : genres indicateurs (IndVal > 0,50) partagés avec la liste de chaque type
genres_partages <- do.call(rbind, lapply(PROFONDEURS, function(p) {
  sub <- indic_tous[indic_tous$profondeur == p & indic_tous$indval > seuil.indval.confront, ]
  do.call(rbind, lapply(sort(unique(sub$groupe)), function(g) {
    tx <- sub$taxon[sub$groupe == g]
    L  <- c(setNames(L_gautier, paste("GA :", names(L_gautier))),
            setNames(L_moatsmith, paste("MS :", names(L_moatsmith))))
    part <- lapply(L, function(l) sort(intersect(tx, l)))
    part <- part[lengths(part) > 0]
    if (!length(part)) return(NULL)
    data.frame(groupement = g, type = names(part),
               genres = sapply(part, paste, collapse = ", "), row.names = NULL)
  }))
}))
print(genres_partages, row.names = FALSE)

# Récapitulatif par groupe pour la comparaison écologique et structurale aux typologies
# (médiane [Q1-Q3]) ; canopée = strate la plus haute de recouvrement médian > 0.5,
# émergents = strate la plus haute de recouvrement médian > 0
n.indic.recap  <- 10                                    # taxons indicateurs listés par groupe
vars_recap_env <- c("bio01", "bio02", "bio12", "bio17") # variables climatiques comparées
med_iqr <- function(v, d) sprintf(paste0("%.", d, "f [%.", d, "f-%.", d, "f]"),
                                  median(v), quantile(v, 0.25), quantile(v, 0.75))
strate_max <- function(med, s) if (any(med > s)) labels_strates[max(which(med > s))] else "-"
recap_groupe <- function(g, idx_str, idx_env, p) {
  st  <- df2[idx_str, vars_strates_rec, drop = FALSE]
  med <- apply(st, 2, median)
  ind <- indic_tous[indic_tous$profondeur == p & indic_tous$groupe == g, ]
  ind <- head(ind[order(-ind$indval), ], n.indic.recap)
  data.frame(groupe = g, n_structure = length(idx_str),
             canopee = strate_max(med, 0.5), emergents = strate_max(med, 0),
             setNames(as.list(apply(st, 2, med_iqr, d = 2)), labels_strates),
             n_env = length(idx_env),
             setNames(as.list(apply(env[idx_env, vars_recap_env, drop = FALSE], 2, med_iqr, d = 1)),
                      vars_recap_env),
             indicateurs = paste(sprintf("%s (%.2f)", ind$taxon, ind$indval), collapse = ", "),
             check.names = FALSE)
}
recap_typo <- rbind(
  do.call(rbind, lapply(levels(groupes$niv1), function(g)
    recap_groupe(g, which(groupes$niv1 == g), which(part_env$niv1 == g), 2))),
  do.call(rbind, lapply(levels(groupes$niv2), function(g)
    recap_groupe(g, which(groupes$niv2 == g), which(part_env$niv2 == g), 3))))
print(recap_typo, row.names = FALSE)

# Types de végétation attribués aux relevés par les études locales (colonne TypeVeget,
# harmonisée selon la typologie de Gautier), croisés avec les groupes et sous-groupes
type_local <- factor(meta[part_env$NumRel, "TypeVeget"])
tab_types_locaux <- rbind(table(part_env$niv1, type_local), table(part_env$niv2, type_local))
tab_types_locaux <- cbind(n = rowSums(tab_types_locaux), tab_types_locaux)
print(tab_types_locaux)

sessionInfo()
