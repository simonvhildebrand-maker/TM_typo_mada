# =====================================================================
# EXPORT MATRICES : croisement determination x releves, taux de
# resolution, matrices site x taxon / site x genre, table de contacts
# pour la physionomie, extraction environnementale.
# Script sequentiel : chaque etape est un bloc autonome, relançable.
# Entrées : 00.2_donnees/All_compil_exportR.xlsx, correspondance_NumRec_taxon.txt,
# crosswalk_manongarivo.txt, RL_type_veget.csv, geomorph90/ ; CHELSA V2.1 (téléchargé, Rchelsa)
# Sorties (00.2_donnees) : spe.csv, gen.csv, fam.csv, contacts_bruts.csv, meta_releves.csv,
# env.csv, Matrices_export.xlsx
# =====================================================================

# Chemins : racine « Analyses » cherchée en remontant depuis l'emplacement du script.
# Ce script nécessite les données brutes du dossier de travail (non publiées).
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
dir_racine <- trouver_racine("00.2_donnees")

# Rchelsa (hors CRAN), à installer une seule fois :
# remotes::install_gitlab("karger/rchelsa", host = "gitlabext.wsl.ch")

library(readxl); library(dplyr); library(tidyr); library(stringr); library(writexl); library(tibble)
library(ggplot2); library(ggrepel); library(vegan); library(terra); library(Rchelsa)


dir        <- file.path(dir_racine, "00.7_formatage_matrices")
dir_export <- file.path(dir_racine, "00.2_donnees")
dir_data   <- file.path(dir_racine, "00.2_donnees")
setwd(dir)

SEUIL_RESOLUTION <- 0.6

# =====================================================================
# 0. IMPORT
# =====================================================================
fichier_compil <- file.path(dir_data, "All_compil_exportR.xlsx")
DonGen <- read_excel(fichier_compil, sheet = "LIRA-HOPS", col_types = "text")
DonRel <- read_excel(fichier_compil, sheet = "Donnees_releves", col_types = "text")

cat("Nombre de relevés présents dans DonGen: ", length(unique(DonGen$NumRel)))
cat("Nombre de relevés présents dans DonRel: ", length(unique(DonRel$NumRel)))

# extraction des relevés problématiques
DonGen <- DonGen |> filter(!NumRel %in% c("V045","V091", "V029", "V053"))
DonRel <- DonRel |> filter(!NumRel %in% c("V045","V091", "V029", "V053"))

# Manongarivo : reintegration partielle (composition floristique uniquement,
# pas de contacts/DonRel pour ce massif -> pas d'analyse structurale). Ses
# coordonnees/metadonnees (LIRA-HOPS) sont fusionnees ici ; ses individus
# synthetiques sont integres plus loin (etape 2, apres construction de
# "individus"), une fois la table_finale chargee.
fichier_mgv <- file.path(dir_data, "brut_compil/Manongarivo_RelevesLIRA-HOPS_exportR.xlsx")
DonGen_mgv  <- read_excel(fichier_mgv, sheet = "LIRA-HOPS", col_types = "text")
DonGen <- bind_rows(DonGen, DonGen_mgv)
cat("[Manongarivo] Releves ajoutes a DonGen :", nrow(DonGen_mgv), "\n")

table_finale <- read.delim(file.path(dir_data, "correspondance_NumRec_taxon.txt"),
                           stringsAsFactors = FALSE, encoding = "UTF-8")

# Type de vegetation par releve. fileEncoding = "UTF-8-BOM" est indispensable :
# le fichier source contient une marque BOM qui, sans ce parametre, transforme
# le nom de la colonne NumRel en "X.U.FEFF.NumRel" et fait echouer TOUTE
# jointure sur NumRel silencieusement (aucune erreur, juste des NA partout).
Type_veg <- read.delim(file.path(dir_data, "RL_type_veget.csv"),
                       stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM", sep = ";")

# Controle : contacts sans NumRel (releve non identifie). Sans ce
# filtre, pivot_wider() les tolere silencieusement et cree un faux "site"
# NA dans toutes les matrices (aucune erreur visible avant column_to_rownames).
n_sans_numrel <- sum(is.na(DonRel$NumRel) | DonRel$NumRel == "")
if (n_sans_numrel > 0) {
  numrec_concernes <- DonRel %>% filter(is.na(NumRel) | NumRel == "") %>%
    distinct(NumRec) %>% pull(NumRec)
  warning(sprintf(
    "[Import] %d contacts sans NumRel (releve non identifie) retires. NumRec concernes (ex.) : %s%s",
    n_sans_numrel, paste(head(numrec_concernes, 5), collapse = ", "),
    if (length(numrec_concernes) > 5) ", ..." else ""))
  DonRel <- DonRel %>% filter(!is.na(NumRel) & NumRel != "")
}

# =====================================================================
# ETAPE 1 - CROISER LA DETERMINATION AVEC LES RELEVES
# =====================================================================
DonRel_taxon <- DonRel %>%
  left_join(table_finale, by = "NumRec")

cat("[Etape 1] Contacts :", nrow(DonRel_taxon),
    "| avec TAXON :", sum(!is.na(DonRel_taxon$TAXON)),
    "| avec GENRE :", sum(!is.na(DonRel_taxon$GENRE)), "\n")


# =====================================================================
# ETAPE 2 - TAUX DE RESOLUTION PAR RELEVE (au niveau individu)
# =====================================================================
# Le taux se calcule sur les individus (NumPieds distincts).
#
# Un meme NumPieds peut etre rattache a plusieurs NumRec (contacts d'un
# individu qui citent des numeros differents). Deux cas bien distincts :
#   (a) les NumRec resolvent au MEME taxon (redirection, synonymie, ou
#       individu collecte 2 fois) -> pas un vrai conflit, aucune action.
#   (b) les NumRec resolvent a des taxons REELLEMENT differents -> il
#       s'agit tres probablement de 2 individus distincts auxquels le
#       meme numero de pied a ete attribue par erreur sur le terrain
#       (plus probable qu'une erreur de saisie sur le NumRec lui-meme).

# On dedouble alors le NumPieds (45 -> 45, 45bis) plutot que de choisir
# arbitrairement un NumRec : une perte de richesse + surestimation de
# l'abondance retenue est un dommage plus grave et moins detectable
# qu'un dedoublement par exces de prudence.

DonRel_ind <- DonRel %>%
  filter(!is.na(NumPieds) & NumPieds != "") %>%
  left_join(table_finale, by = "NumRec") %>%
  mutate(signature = coalesce(TAXON, GENRE, FAMILLE))

groupes <- DonRel_ind %>%
  distinct(NumRel, Longueur, NumPieds, NumRec, FAMILLE, GENRE, TAXON, signature)

# groupes a determinations reellement divergentes (>1 signature non-NA)
cles_conflit <- groupes %>%
  group_by(NumRel, NumPieds) %>%
  filter(n_distinct(signature, na.rm = TRUE) > 1) %>%
  ungroup() %>%
  distinct(NumRel, NumPieds)

conflits_numpieds <- groupes %>%
  semi_join(cles_conflit, by = c("NumRel", "NumPieds")) %>%
  group_by(NumRel, NumPieds) %>%
  summarise(
    n_determinations = n_distinct(signature, na.rm = TRUE),
    determinations   = paste(unique(na.omit(signature)), collapse = " | "),
    NumRec_associes  = paste(unique(NumRec), collapse = " | "),
    .groups = "drop"
  ) %>%
  arrange(NumRel, NumPieds)

cat("[Etape 2] Individus (NumRel,NumPieds) a determinations reellement divergentes :",
    nrow(conflits_numpieds), "-> dedoubles (bis/ter/...), voir conflits_numpieds\n")

# --- groupes SANS conflit reel : 1 individu, on privilegie la ligne determinee
individus_ok <- groupes %>%
  anti_join(cles_conflit, by = c("NumRel", "NumPieds")) %>%
  group_by(NumRel, NumPieds) %>%
  arrange(is.na(signature), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  select(NumRel, NumPieds, NumRec, FAMILLE, GENRE, TAXON)

# --- groupes AVEC conflit reel : dedoublement, un individu par signature distincte
#     (les contacts sans determination du meme NumPieds sont ignores ici : ils ne
#     permettent pas de trancher a quel individu ils appartiennent)
suffixes_dedoublement <- c("", "bis", "ter", "quater", "quinquies", "sexies")

individus_conflit <- groupes %>%
  semi_join(cles_conflit, by = c("NumRel", "NumPieds")) %>%
  filter(!is.na(signature)) %>%
  distinct(NumRel, NumPieds, signature, .keep_all = TRUE) %>%
  group_by(NumRel, NumPieds) %>%
  mutate(rang = row_number(),
         NumPieds = if_else(rang == 1, NumPieds,
                            paste0(NumPieds, suffixes_dedoublement[pmin(rang, length(suffixes_dedoublement))]))) %>%
  ungroup() %>%
  select(NumRel, NumPieds, NumRec, FAMILLE, GENRE, TAXON)

individus <- bind_rows(individus_ok, individus_conflit)

# =====================================================================
# MANONGARIVO - INTEGRATION (composition floristique uniquement)
# =====================================================================
# Pas de contacts individuels (pas de DonRel) : Nb_ind est deja une
# abondance par (NumRel, taxon). On la "deplie" en individus synthetiques
# (NumPieds = MGV1, MGV2... par releve) pour rejoindre le meme objet
# "individus" et suivre le meme traitement en aval (taux de resolution,
# seuils, matrices). Jamais integre a contacts_propres (pas de Hmin/Hmax).
crosswalk_mgv  <- read.delim(file.path(dir_data, "crosswalk_manongarivo.txt"),
                             stringsAsFactors = FALSE, encoding = "UTF-8")
DonSp_mgv_brut <- read_excel(fichier_mgv, sheet = "Donnees_sp", col_types = "text")

individus_mgv <- DonSp_mgv_brut %>%
  filter(!is.na(NumRel) & NumRel != "", !is.na(TaxProv) & TaxProv != "") %>%
  left_join(crosswalk_mgv, by = c("NumRel", "TaxProv")) %>%
  left_join(table_finale, by = "NumRec") %>%
  mutate(Nb_ind = suppressWarnings(as.integer(Nb_ind))) %>%
  filter(!is.na(Nb_ind) & Nb_ind > 0) %>%
  uncount(Nb_ind) %>%
  group_by(NumRel) %>%
  mutate(NumPieds = paste0("MGV", row_number())) %>%
  ungroup() %>%
  select(NumRel, NumPieds, NumRec, FAMILLE, GENRE, TAXON)

cat("[Manongarivo] Individus synthetiques integres :", nrow(individus_mgv),
    "sur", n_distinct(individus_mgv$NumRel), "releves\n")

individus <- bind_rows(individus, individus_mgv)

resolution <- individus %>%
  group_by(NumRel) %>%
  summarise(
    n_individus  = n(),
    n_espece     = sum(!is.na(TAXON)),
    n_genre      = sum(!is.na(GENRE)),
    n_famille    = sum(!is.na(FAMILLE)),
    taux_espece  = n_espece  / n_individus,
    taux_genre   = n_genre   / n_individus,
    taux_famille = n_famille / n_individus,
    .groups = "drop"
  )

cat("[Etape 2] Releves :", nrow(resolution),
    "| taux_espece median :", round(median(resolution$taux_espece), 2),
    "| taux_genre median :", round(median(resolution$taux_genre), 2),
    "| taux_famille median :", round(median(resolution$taux_famille), 2), "\n")

# =====================================================================
# ETAPE 2bis - DESCRIPTION DES DONNEES (avant filtrage au seuil)
# =====================================================================
# Description du jeu de donnees COMPLET (tous les releves, avant toute
# extraction au seuil) : aide a choisir/valider SEUIL_RESOLUTION et donne
# une vue d'ensemble de la structure de communaute (occurrence, rarete,
# relation abondance-occupation) aux 3 niveaux taxonomiques.

# --- Fonction reutilisee pour les matrices "completes" de description ---
construire_matrice <- function(data, colonne) {
  data %>%
    filter(!is.na(.data[[colonne]])) %>%
    transmute(NumRel, taxon = .data[[colonne]]) %>%
    count(NumRel, taxon, name = "n") %>%
    pivot_wider(names_from = taxon, values_from = n, values_fill = 0)
}

# --- 7. Comptage de releves par type de vegetation, avant/apres seuil ---
tv_join <- DonGen %>% select(NumRel) %>% left_join(Type_veg, by = "NumRel")
n_sans_type <- sum(is.na(tv_join$TypeVeget))
cat("\n[Etape 2bis] Releves sans type de vegetation assigne :",
    n_sans_type, "/", nrow(tv_join), "\n")

tv_defini <- tv_join %>% filter(!is.na(TypeVeget))
sites_par_niveau <- list(
  Espece  = resolution %>% filter(taux_espece  >= SEUIL_RESOLUTION) %>% pull(NumRel),
  Genre   = resolution %>% filter(taux_genre   >= SEUIL_RESOLUTION) %>% pull(NumRel),
  Famille = resolution %>% filter(taux_famille >= SEUIL_RESOLUTION) %>% pull(NumRel)
)

dev.new()
par(mfrow = c(1, 3), mar = c(5, 4, 4, 2))
for (nom in names(sites_par_niveau)) {
  tab_avant <- table(tv_defini$TypeVeget)
  tab_apres <- table(tv_defini$TypeVeget[tv_defini$NumRel %in% sites_par_niveau[[nom]]])
  types <- names(tab_avant)
  mat <- rbind(Apres = as.numeric(tab_apres[types]),
               Avant = as.numeric(tab_avant[types]))
  mat[is.na(mat)] <- 0
  colnames(mat) <- types
  barplot(mat, beside = TRUE, horiz = TRUE, las = 1,
          col = c("forestgreen", "grey70"),
          main = paste("Type de vegetation -", nom),
          xlab = "Nombre de releves", cex.names = 0.7)
  legend("bottomright", legend = c("Apres seuil", "Avant seuil"),
         fill = c("forestgreen", "grey70"), bty = "n", cex = 0.8)
}
par(mfrow = c(1, 1))

dev.new()
par(mfrow = c(1, 1), mar = c(4, 15, 3, 1))
barplot(table(Type_veg$TypeVeget), beside = TRUE, horiz = TRUE, las = 1,
        col = c("forestgreen"),
        main = paste("Type de vegetation"),
        xlab = "Nombre de releves", cex.names = 0.7)

#○ ----------------------------------------------------------------------------
#○ ----------------------------------------------------------------------------
# Extraction des relevés isolés dans leur classes et redéfinition des variables utiles
individus <- individus |> filter(!NumRel %in% c("TLcre1950","CC-74", "LG-15", "Buriv1", "Buriv8", "Buriv11"))
DonRel_taxon <- DonRel_taxon |>  filter(!NumRel %in% c("TLcre1950","CC-74", "LG-15", "Buriv1", "Buriv8", "Buriv11"))
DonGen <- DonGen  |>  filter(!NumRel %in% c("TLcre1950","CC-74", "LG-15", "Buriv1", "Buriv8", "Buriv11"))

resolution <- individus %>%
  group_by(NumRel) %>%
  summarise(
    n_individus  = n(),
    n_espece     = sum(!is.na(TAXON)),
    n_genre      = sum(!is.na(GENRE)),
    n_famille    = sum(!is.na(FAMILLE)),
    taux_espece  = n_espece  / n_individus,
    taux_genre   = n_genre   / n_individus,
    taux_famille = n_famille / n_individus,
    .groups = "drop"
  )

cat("[Etape 2] Releves :", nrow(resolution),
    "| taux_espece median :", round(median(resolution$taux_espece), 2),
    "| taux_genre median :", round(median(resolution$taux_genre), 2),
    "| taux_famille median :", round(median(resolution$taux_famille), 2), "\n")


# Matrices completes (TOUS les releves, avant seuil) pour la description
mat_desc_espece  <- construire_matrice(individus, "TAXON")
mat_desc_genre   <- construire_matrice(individus, "GENRE")
mat_desc_famille <- construire_matrice(individus, "FAMILLE")

# --- 1. Histogrammes occurrence + frequence relative (Numerical Ecology
#        with R, section 2.2.3), aux 3 niveaux cote a cote ---
resume_occurrence <- function(mat, nom_niveau) {
  pres <- as.matrix(mat[, -1, drop = FALSE]) > 0
  occ  <- colSums(pres)               # nb sites d'occurrence par taxon
  relf <- 100 * occ / nrow(mat)       # frequence relative (%)
  list(occ = occ, relf = relf, nom = nom_niveau)
}
res_espece  <- resume_occurrence(mat_desc_espece,  "Espece")
res_genre   <- resume_occurrence(mat_desc_genre,   "Genre")
res_famille <- resume_occurrence(mat_desc_famille, "Famille")

dev.new()
par(mfrow = c(2, 3))
for (r in list(res_espece, res_genre, res_famille)) {
  hist(r$occ, right = FALSE, las = 1, col = "bisque",
       main = paste("Occurrences -", r$nom),
       xlab = "Nombre d'occurrences (sites)", ylab = "Nombre de taxons")
}
for (r in list(res_espece, res_genre, res_famille)) {
  hist(r$relf, right = FALSE, las = 1, col = "bisque",
       main = paste("Frequences relatives -", r$nom),
       xlab = "Frequence d'occurrence (%)", ylab = "Nombre de taxons")
}
par(mfrow = c(1, 1))

# --- 2. Histogrammes des taux de resolution, seuil en rouge, 3 niveaux ---
dev.new()
par(mfrow = c(1, 3))
hist(resolution$taux_espece, breaks = 20, col = "lightblue", xlim = c(0, 1),
     main = "Taux de resolution - Espece", xlab = "Taux", ylab = "Nombre de releves")
abline(v = SEUIL_RESOLUTION, col = "red", lwd = 2)
hist(resolution$taux_genre, breaks = 20, col = "lightblue", xlim = c(0, 1),
     main = "Taux de resolution - Genre", xlab = "Taux", ylab = "Nombre de releves")
abline(v = SEUIL_RESOLUTION, col = "red", lwd = 2)
hist(resolution$taux_famille, breaks = 20, col = "lightblue", xlim = c(0, 1),
     main = "Taux de resolution - Famille", xlab = "Taux", ylab = "Nombre de releves")
abline(v = SEUIL_RESOLUTION, col = "red", lwd = 2)
par(mfrow = c(1, 1))

# --- 3. Tableau console : releves totaux / retenus au seuil, par niveau ---
tab_retenus <- tibble(
  niveau   = c("Espece", "Genre", "Famille"),
  n_total  = nrow(resolution),
  n_retenu = c(sum(resolution$taux_espece  >= SEUIL_RESOLUTION),
               sum(resolution$taux_genre   >= SEUIL_RESOLUTION),
               sum(resolution$taux_famille >= SEUIL_RESOLUTION))
) %>%
  mutate(pct_retenu = round(100 * n_retenu / n_total, 1))

cat("\n[Etape 2bis] Releves retenus par niveau (seuil =", SEUIL_RESOLUTION, ") :\n")
print(as.data.frame(tab_retenus))

# moyenne et écart type des taux de résolution
retenu_sp <- resolution |>  filter(taux_espece >=0.6)
mean(retenu_sp$taux_espece)
sd(retenu_sp$taux_espece)

retenu_genre <- resolution |>  filter(taux_genre >=0.6)
mean(retenu_genre$taux_genre)
sd(retenu_genre$taux_genre)

retenu_fam <- resolution |>  filter(taux_famille >=0.6)
mean(retenu_fam$taux_famille)
sd(retenu_fam$taux_famille)

# --- Identifier les familles et les genres les plus diversifiées ---
count_taxons <- individus |> 
  group_by(FAMILLE) |>
  filter(!is.na(GENRE)) |> 
  mutate(nb_genres = n_distinct(GENRE)) |> 
  group_by(FAMILLE, GENRE) |> 
  mutate(nb_especes = n_distinct(TAXON)) |>
  distinct(FAMILLE, GENRE, nb_genres, nb_especes)
  

# --- 4-5. Relation abondance totale x occurrence, top 20 en rouge, 3 niveaux ---
occ_abond <- function(mat, nom_niveau) {
  m <- as.matrix(mat[, -1, drop = FALSE])
  tibble(taxon = colnames(m), abondance = colSums(m), occurrence = colSums(m > 0),
         niveau = nom_niveau)
}
df_espece  <- occ_abond(mat_desc_espece,  "Espece")
df_genre   <- occ_abond(mat_desc_genre,   "Genre")
df_famille <- occ_abond(mat_desc_famille, "Famille")

df_occ_abond <- bind_rows(df_espece, df_genre, df_famille) %>%
  mutate(niveau = factor(niveau, levels = c("Espece", "Genre", "Famille"))) %>%
  group_by(niveau) %>%
  mutate(top20 = rank(-occurrence, ties.method = "first") <= 60) %>%
  ungroup()

# Echelle log10 sur l'abondance : distribution tres asymetrique (quelques
# taxons tres abondants, beaucoup de rares) - a retirer si non souhaite.
p_occ_abond <- ggplot(df_occ_abond, aes(x = abondance, y = occurrence)) +
  geom_point(aes(color = top20), size = 1.6, alpha = 0.7) +
  geom_text_repel(data = filter(df_occ_abond, top20), aes(label = taxon),
                   size = 2.6, color = "red", max.overlaps = 40, segment.size = 0.2) +
  scale_color_manual(values = c(`FALSE` = "grey40", `TRUE` = "red"), guide = "none") +
  scale_x_log10() +
  facet_wrap(~ niveau, scales = "free", nrow = 1) +
  labs(x = "Abondance totale (log10)", y = "Nombre de sites d'occurrence",
       title = "Relation abondance - occurrence (top 20 en rouge)") +
  theme_bw()

dev.new()
print(p_occ_abond)

# --- Tableaux console : top abondance / top occurrence, par niveau ---
for (df in list(df_espece, df_genre, df_famille)) {
  nom <- unique(df$niveau)
  cat("\n[Etape 2bis] Top 20", nom, "- abondance totale :\n")
  print(as.data.frame(df %>% arrange(desc(abondance)) %>% slice(1:20) %>%
                        select(taxon, abondance, occurrence)))
  cat("\n[Etape 2bis] Top 20", nom, "- nombre de sites (occurrence) :\n")
  print(as.data.frame(df %>% arrange(desc(occurrence)) %>% slice(1:20) %>%
                        select(taxon, occurrence, abondance)))
}

# --- 6. Tableau console : releves retenus par Projet ---
retenus_par_projet <- DonGen %>%
  select(NumRel, Projet) %>%
  left_join(resolution, by = "NumRel") %>%
  mutate(
    retenu_espece  = !is.na(taux_espece)  & taux_espece  >= SEUIL_RESOLUTION,
    retenu_genre   = !is.na(taux_genre)   & taux_genre   >= SEUIL_RESOLUTION,
    retenu_famille = !is.na(taux_famille) & taux_famille >= SEUIL_RESOLUTION
  ) %>%
  group_by(Projet) %>%
  summarise(
    n_releves        = n(),
    n_retenu_espece  = sum(retenu_espece,  na.rm = TRUE),
    n_retenu_genre   = sum(retenu_genre,   na.rm = TRUE),
    n_retenu_famille = sum(retenu_famille, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n[Etape 2bis] Releves retenus par Projet :\n")
print(as.data.frame(retenus_par_projet))


# --- Ajouts proposes : rarete des taxons + chevauchement des seuils ---
# Utiles avant les analyses multivariees (Hellinger etc. sont sensibles
# aux especes rares) et pour visualiser l'ecart entre les 3 listes de
# sites retenus (seuils independants par niveau). A retirer si superflu.
rarete <- function(mat, nom_niveau) {
  occ <- colSums(as.matrix(mat[, -1, drop = FALSE]) > 0)
  tibble(niveau = nom_niveau, n_taxons = length(occ),
         n_singletons = sum(occ == 1), n_doubletons = sum(occ == 2),
         pct_singletons = round(100 * sum(occ == 1) / length(occ), 1),
         pct_doubletons = round(100 * sum(occ == 2) / length(occ), 1))
}
tab_rarete <- bind_rows(rarete(mat_desc_espece, "Espece"),
                        rarete(mat_desc_genre, "Genre"),
                        rarete(mat_desc_famille, "Famille"))
cat("\n[Etape 2bis] Taxons rares (singletons/doubletons) par niveau :\n")
print(as.data.frame(tab_rarete))

chevauchement_seuils <- resolution %>%
  transmute(NumRel,
            retenu_espece  = taux_espece  >= SEUIL_RESOLUTION,
            retenu_genre   = taux_genre   >= SEUIL_RESOLUTION,
            retenu_famille = taux_famille >= SEUIL_RESOLUTION) %>%
  count(retenu_espece, retenu_genre, retenu_famille, name = "n_releves") %>%
  arrange(desc(n_releves))
cat("\n[Etape 2bis] Chevauchement des releves retenus entre niveaux :\n")
print(as.data.frame(chevauchement_seuils))

# =====================================================================
# ETAPE 3 - EXTRAIRE LES RELEVES AU SEUIL (deux listes independantes)
# =====================================================================
sites_espece  <- resolution %>% filter(taux_espece  >= SEUIL_RESOLUTION) %>% pull(NumRel)
sites_genre   <- resolution %>% filter(taux_genre   >= SEUIL_RESOLUTION) %>% pull(NumRel)
sites_famille <- resolution %>% filter(taux_famille >= SEUIL_RESOLUTION) %>% pull(NumRel)

cat("[Etape 3] Releves retenus - espece :", length(sites_espece), "/", nrow(resolution),
    "| genre :", length(sites_genre), "/", nrow(resolution),
    "| famille :", length(sites_famille), "/", nrow(resolution), "\n")


# =====================================================================
# ETAPE 4 - MATRICE SITE x TAXON (abondance = NumPieds distincts)
# =====================================================================
matrice_espece <- individus %>%
  filter(NumRel %in% sites_espece, !is.na(TAXON)) %>%
  count(NumRel, TAXON, name = "n") %>%
  pivot_wider(names_from = TAXON, values_from = n, values_fill = 0)

cat("[Etape 4] Matrice espece :", nrow(matrice_espece), "sites x",
    ncol(matrice_espece) - 1, "taxons\n")


# =====================================================================
# ETAPE 5 - MATRICE SITE x GENRE (abondance = NumPieds distincts)
# =====================================================================
# Inclut tous les individus dont le genre est connu, qu'ils soient
# determines a l'espece ou seulement au genre.
matrice_genre <- individus %>%
  filter(NumRel %in% sites_genre, !is.na(GENRE)) %>%
  count(NumRel, GENRE, name = "n") %>%
  pivot_wider(names_from = GENRE, values_from = n, values_fill = 0)

cat("[Etape 5] Matrice genre :", nrow(matrice_genre), "sites x",
    ncol(matrice_genre) - 1, "genres\n")


# =====================================================================
# ETAPE 5bis - MATRICE SITE x FAMILLE (abondance = NumPieds distincts)
# =====================================================================
# Meme logique de seuil que genre/espece (retenu_famille, sites_famille).
matrice_famille <- individus %>%
  filter(NumRel %in% sites_famille, !is.na(FAMILLE)) %>%
  count(NumRel, FAMILLE, name = "n") %>%
  pivot_wider(names_from = FAMILLE, values_from = n, values_fill = 0)

cat("[Etape 5bis] Matrice famille :", nrow(matrice_famille), "sites x",
    ncol(matrice_famille) - 1, "familles\n")


# =====================================================================
# ETAPE 5ter - DISTRIBUTION DES DISSIMILARITES (Hellinger), 3 niveaux
# =====================================================================
# Anticipe O1 : compare l'etalement des dissimilarites de Hellinger selon
# le niveau taxonomique. Uniquement sur les matrices DEJA FILTREES au
# seuil de resolution (matrice_espece/genre/famille) : integrer des sites
# mal resolus n'aurait pas de sens ici.
col_beta <- "lightsteelblue"

tracer_dissimilarite <- function(mat, nom_niveau) {
  comm <- mat %>% column_to_rownames("NumRel") %>% as.matrix()
  spe.hel <- decostand(comm, method = "hellinger")
  spe.ch  <- dist(spe.hel, method = "euclidean")
  hist(spe.ch, breaks = 60, col = col_beta, border = "white",
       xlim = c(0, sqrt(2) * 1.03),
       main = paste("Distribution des dissimilarites -", nom_niveau),
       xlab = "Distance de Hellinger", ylab = "Frequence")
  abline(v = sqrt(2),        col = "red",        lwd = 2, lty = 2)
  abline(v = median(spe.ch), col = "darkorange", lwd = 2)
  legend("topleft", bty = "n", lwd = 2, lty = c(2, 1),
         col = c("red", "darkorange"),
         legend = c(sprintf("borne sqrt(2) = %.3f", sqrt(2)),
                    sprintf("mediane = %.3f", median(spe.ch))))
  invisible(spe.ch)
}

dev.new()
par(mfrow = c(1, 3))
dist_espece  <- tracer_dissimilarite(matrice_espece,  "Espece")
dist_genre   <- tracer_dissimilarite(matrice_genre,   "Genre")
dist_famille <- tracer_dissimilarite(matrice_famille, "Famille")
par(mfrow = c(1, 1))

# =====================================================================
# ETAPE 6 - TABLE DE CONTACTS NETTOYEE (physionomie)
# =====================================================================
# Retire les lignes ou Hmin est absent, et celles ou Hmax < Hmin.
# Hmax absent seul est tolere (arbre sans sommet mesure).
# Table d'entree brute pour le script d'analyses structurales existant
# (pas d'agregation ici, juste le nettoyage).
DonRel_num <- DonRel_taxon %>%
  mutate(Hmin_n = suppressWarnings(as.numeric(Hmin)),
         Hmax_n = suppressWarnings(as.numeric(Hmax)))

contacts_propres <- DonRel_num %>%
  filter(!is.na(Hmin_n)) %>%
  filter(is.na(Hmax_n) | Hmax_n >= Hmin_n) %>%
  select(NumRel, NumRec, Longueur, Hmin, Hmax, NumPieds,
         FAMILLE, GENRE, TAXON, TAXON_morpho)

n_retires <- nrow(DonRel_taxon) - nrow(contacts_propres)
cat("[Etape 6] Contacts retenus :", nrow(contacts_propres),
    "/", nrow(DonRel_taxon), "(", n_retires, "retires : Hmin absent ou Hmax<Hmin )\n")

# =====================================================================
# ETAPE 7 - EXTRACTION ENVIRONNEMENTALE 
# =====================================================================
EnvSites <- DonGen %>%
  transmute(NumRel, Lat_n = suppressWarnings(as.numeric(Lat)),
            Long_n = suppressWarnings(as.numeric(Long)))

pts_valides <- EnvSites %>% filter(!is.na(Lat_n) & !is.na(Long_n))
pts_vect <- vect(pts_valides, geom = c("Long_n", "Lat_n"), crs = "EPSG:4326")

# Garde-fou signe : Madagascar est dans l'hemisphere Sud, la latitude
# doit etre negative. Alerte si des valeurs positives subsistent.
n_lat_positive <- sum(EnvSites$Lat_n > 0, na.rm = TRUE)
if (n_lat_positive > 0) {
  warning(sprintf(
    "[Etape 7] %d latitude(s) positive(s) detectee(s) - verifier le signe avant extraction (Madagascar = hemisphere Sud).",
    n_lat_positive))
}
cat("[Etape 7] Coordonnees valides :", sum(!is.na(EnvSites$Lat_n) & !is.na(EnvSites$Long_n)),
    "/", nrow(EnvSites), "| latitudes positives suspectes :", n_lat_positive, "\n")



# =====================================================================
# ETAPE 7a - CHELSA V2.1 via Rchelsa (bioclim + climatologies mensuelles)
# ====================================================================

coords <- pts_valides %>% transmute(NumRel, lon = Long_n, lat = Lat_n)
PERIODE_REF <- "1981-2010"

# Noms des couches et format des dates : voir searchMetadata() (Rchelsa), p. ex.
#   searchMetadata("unit", "bio01", dataset = "chelsa-bioclim", date = PERIODE_REF)
#   searchMetadata("unit", "pr", dataset = "chelsa-climatologies", date = as.Date("2000-01-01"))

# --- 1. BIOCLIM : BIO1, BIO2, BIO7, BIO12, BIO17 (periode fixe, testee OK) ---
extraire_bioclim <- function(coords, bio_ids, periode) {
  out <- coords %>% select(NumRel)
  for (id in bio_ids) {
    v <- sprintf("bio%02d", id)
    df <- getChelsa(var = v, date = periode, dataset = "CHELSA-bioclim",
                    coords = coords %>% select(lon, lat))
    out[[v]] <- as.numeric(df[1, -1])
    message("  ", v, " extrait")
  }
  out
}
bioclim_vals <- extraire_bioclim(coords, bio_ids = c(1, 2, 7, 12, 17), periode = PERIODE_REF)

# --- 2. CLIMATOLOGIES MENSUELLES (normales 1981-2010, PAS d'annees individuelles) ---
# dataset = "CHELSA-climatologies" : normales de la periode de reference, un appel
# par mois (date = mois cible ; l'annee de la date sert d'ancrage).
extraire_climatologie_mensuelle <- function(coords, var, annee_ancrage = 2000) {
  mat <- matrix(NA_real_, nrow = nrow(coords), ncol = 12,
                dimnames = list(coords$NumRel, paste0("m", 1:12)))
  for (m in 1:12) {
    d <- as.Date(sprintf("%d-%02d-01", annee_ancrage, m))
    df <- getChelsa(var = var, date = d, dataset = "CHELSA-climatologies",
                    coords = coords %>% select(lon, lat))
    mat[, m] <- as.numeric(df[1, -1])
  }
  mat
}
pr_mensuel  <- extraire_climatologie_mensuelle(coords, "pr")
cmi_mensuel <- extraire_climatologie_mensuelle(coords, "cmi")
clt_mensuel <- extraire_climatologie_mensuelle(coords, "clt")

# --- 3. MOYENNES ANNUELLES clt et cmi (BIOCLIM+, periode fixe) ---
# Couches annuelles CHELSA V2.1 extraites directement ; si une couche n'est pas
# servie par Rchelsa, repli sur la moyenne des 12 climatologies mensuelles.
extraire_annuel <- function(coords, var, periode, repli) {
  tryCatch({
    df <- getChelsa(var = var, date = periode, dataset = "CHELSA-bioclim",
                    coords = coords %>% select(lon, lat))
    message("  ", var, " extrait (BIOCLIM+)")
    as.numeric(df[1, -1])
  }, error = function(e) {
    warning(sprintf("[Etape 7a] %s indisponible (%s) : moyenne des 12 mois utilisee",
                    var, conditionMessage(e)), call. = FALSE)
    rowMeans(repli, na.rm = TRUE)
  })
}
clt_annuel <- extraire_annuel(coords, "clt_mean", PERIODE_REF, clt_mensuel)
cmi_annuel <- extraire_annuel(coords, "cmi_mean", PERIODE_REF, cmi_mensuel)

# --- 4. INDICATEURS DERIVES ---
n_mois_secs <- rowSums(pr_mensuel < 60, na.rm = TRUE)
# clt : seule la moyenne annuelle est conservee (derives saisonniers abandonnes)

indicateurs_derives <- data.frame(
  NumRel = coords$NumRel, n_mois_secs_60mm = n_mois_secs, cmi_annuel = cmi_annuel,
  clt_annuel = clt_annuel
)

EnvSites <- EnvSites %>% left_join(bioclim_vals, by = "NumRel") %>%
  left_join(indicateurs_derives, by = "NumRel")

# =====================================================================
# ETAPE 7b - GEOMORPH90
# =====================================================================
# =====================================================================
# ETAPE 7b - GEOMORPHO90M (fichiers locaux, tuile unique)
# =====================================================================
fichiers_geomorpho <- c(
  cti       = "cti_90M_s15e045.tif",       # compound topographic index = TWI
  eastness  = "eastness_90M_s15e045.tif",
  northness = "northness_90M_s15e045.tif",
  pcurv     = "pcurv_90M_s15e045.tif",
  slope     = "slope_90M_s15e045.tif",
  tpi       = "tpi_90M_s15e045.tif"
)

pts_vect <- vect(pts_valides, geom = c("Long_n", "Lat_n"), crs = "EPSG:4326")

geomorpho_vals <- data.frame(NumRel = pts_valides$NumRel)
hors_tuile_detecte <- FALSE

for (nom in names(fichiers_geomorpho)) {
  chemin <- file.path(dir_data, "geomorph90", fichiers_geomorpho[[nom]])
  r <- rast(chemin)
  val <- terra::extract(r, pts_vect)[, 2]
  geomorpho_vals[[nom]] <- val
  
  # points hors tuile (ou nodata) : NA apres extraction
  hors_tuile <- pts_valides$NumRel[is.na(val)]
  if (length(hors_tuile) > 0) {
    hors_tuile_detecte <- TRUE
    warning(sprintf(
      "[Etape 7b] %d releve(s) hors de la tuile Geomorpho90m pour '%s' : %s",
      length(hors_tuile), nom, paste(hors_tuile, collapse = ", ")),
      call. = FALSE)
  }
}

if (!hors_tuile_detecte) {
  cat("[Etape 7b] Tous les releves sont dans l'emprise de la tuile.\n")
}

cat("[Etape 7b] Geomorpho90m extrait :", ncol(geomorpho_vals) - 1, "variables sur",
    nrow(geomorpho_vals), "sites\n")

# --- Assemblage final ---
EnvSites <- EnvSites %>% left_join(geomorpho_vals, by = "NumRel")


# =====================================================================
# ETAPE 7c - GEOLOGIE SIMPLIFIEE (shapefile local, jointure point-polygone)
# =====================================================================
geologie <- vect(file.path(dir_data, "geol/full.shp"))

# securite : reprojeter seulement si les CRS different (ici WGS84 des 2 cotes,
# mais on le garde generique si le fichier change un jour)
if (crs(geologie) != crs(pts_vect)) {
  geologie <- project(geologie, crs(pts_vect))
}

geol_extrait <- terra::extract(geologie, pts_vect)
GEOL_ID <- geol_extrait$GEOL_ID

hors_polygone <- pts_valides$NumRel[is.na(GEOL_ID)]
if (length(hors_polygone) > 0) {
  warning(sprintf(
    "[Etape 7c] %d releve(s) hors de tout polygone geologique : %s",
    length(hors_polygone), paste(hors_polygone, collapse = ", ")),
    call. = FALSE)
} else {
  cat("[Etape 7c] Tous les releves sont dans un polygone geologique.\n")
}

cat("[Etape 7c] GEOL_ID extrait pour", sum(!is.na(GEOL_ID)), "/", length(GEOL_ID), "sites\n")

# --- Assemblage final ---
EnvSites <- EnvSites %>%
  left_join(data.frame(NumRel = pts_valides$NumRel, GEOL_ID = GEOL_ID), by = "NumRel")


# =====================================================================
# ETAPE 8 - METADONNEES DE SITE (separees des matrices)
# =====================================================================
MetaSites <- DonGen %>%
  left_join(resolution, by = "NumRel") %>%
  left_join(Type_veg, by = "NumRel") %>%
  mutate(retenu_espece  = NumRel %in% sites_espece,
         retenu_genre   = NumRel %in% sites_genre,
         retenu_famille = NumRel %in% sites_famille)

cat("[Etape 8] Metadonnees de site :", nrow(MetaSites), "releves\n")

# =====================================================================
# EXPORT
# =====================================================================
setwd(dir_export)
write_xlsx(list(
  matrice_espece    = matrice_espece,
  matrice_genre     = matrice_genre,
  matrice_famille   = matrice_famille,
  contacts_propres  = contacts_propres,
  meta_sites        = MetaSites,
  env_sites         = EnvSites,
  resolution        = resolution,
  conflits_numpieds = conflits_numpieds
), "Matrices_export.xlsx")
setwd(dir)
cat("\nExport termine.\n")

# =====================================================================
# EXPORT (fichiers individuels, un par usage)
# =====================================================================
setwd(dir_export)

# Matrices : NumRel en noms de lignes -> colonne "X" sans en-tete (write.csv standard)
matrice_espece_df <- matrice_espece %>% column_to_rownames("NumRel")
write.csv(matrice_espece_df, "spe.csv")

matrice_genre_df <- matrice_genre %>% column_to_rownames("NumRel")
write.csv(matrice_genre_df, "gen.csv")

matrice_famille_df <- matrice_famille %>% column_to_rownames("NumRel")
write.csv(matrice_famille_df, "fam.csv")

# Contacts nettoyes
write.csv(contacts_propres, "contacts_bruts.csv", row.names = FALSE)

# Metadonnees de site (fusion meta + resolution, comme meta_releves.csv)
write.csv(MetaSites, "meta_releves.csv", row.names = FALSE)

# Donnees environnementales
write.csv(EnvSites, "env.csv", row.names = FALSE)

setwd(dir)
cat("\nExport termine : spe.csv, gen.csv, fam.csv, contacts_bruts.csv, meta_releves.csv, env.csv\n")
