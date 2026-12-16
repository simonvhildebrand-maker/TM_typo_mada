# =====================================================================
# COMPILATION ET DIAGNOSTIC DE TOUS LES RELEVÉS
# Empile les fichiers de 00.2_donnees/brut_compil (produits par les scripts de 00.1)
# et signale les anomalies sans rien modifier.
# Sorties : 00.2_donnees/All_compil_exportR.xlsx ; check_all.xlsx (ce dossier, rapport d'anomalies)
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
dir <- file.path(dir_racine, "00.4_compilation_releves")
dir_export <- file.path(dir_racine, "00.2_donnees")
dir_data <- file.path(dir_racine, "00.2_donnees/brut_compil")

library(readxl)
library(dplyr)
library(purrr)
library(tools)
library(stringr)
library(writexl)

# --- Dossier contenant les fichiers ---
setwd(dir_data)

# --- Fichiers standards à compiler (Manongarivo exclu : structure différente) ---
fichiers <- list.files()
fichiers <- fichiers[-7]
names(fichiers) <- file_path_sans_ext(fichiers)

# --- Fonction : lire un onglet d'un fichier et y ajouter le nom du projet ---
lire_onglet <- function(nom_projet, fichier, onglet) {
  chemin <- file.path(dir_data, fichier)
  read_excel(chemin, sheet = onglet, col_types = "text") %>%   # tout en texte pour éviter les conflits de type
    mutate(NomFichier = nom_projet)
}

# --- Compilation des trois onglets ---
# imap_dfr : itère sur le vecteur nommé (nom = projet, valeur = fichier) et empile
DonGen <- imap_dfr(fichiers, ~ lire_onglet(.y, .x, "LIRA-HOPS"))
DonSp   <- imap_dfr(fichiers, ~ lire_onglet(.y, .x, "Donnees_sp"))
DonRel  <- imap_dfr(fichiers, ~ lire_onglet(.y, .x, "Donnees_releves"))

# =====================================================================
# DIAGNOSTIC DES DONNÉES COMPILÉES (DonGen, DonSp, DonRel)
# Ne modifie rien : produit uniquement un rapport d'anomalies.
# Prérequis : DonGen, DonSp, DonRel déjà compilés (script 01),
#             lus en col_types = "text" (tout est character).
# =====================================================================

# ---------------------------------------------------------------------
# Fonction générique de signalement.
# data     : le data.frame contrôlé
# cond     : condition logique (TRUE = ligne anormale)
# colonne  : nom de la colonne concernée (pour le rapport)
# probleme : description courte de l'anomalie
# nom_df   : étiquette du df ("DonGen"/"DonSp"/"DonRel")
# ---------------------------------------------------------------------

flag <- function(data, cond, colonne, probleme, nom_df) {
  d <- data %>% filter({{ cond }})
  n <- nrow(d)
  if (n == 0) {
    return(tibble(
      NomFichier = character(), df = character(),
      NumRel = character(), NumRec = character(),
      colonne = character(), valeur = character(), probleme = character()
    ))
  }
  # Vecteurs calculés HORS du tibble() : un if dans tibble() est evalue en
  # contexte data-masking, ou 'colonne' entre en collision -> erreur.
  cn <- names(d)
  v_nomfichier <- if ("NomFichier" %in% cn) as.character(d$NomFichier) else rep(NA_character_, n)
  v_numrel     <- if ("NumRel"     %in% cn) as.character(d$NumRel)     else rep(NA_character_, n)
  v_numrec     <- if ("NumRec"     %in% cn) as.character(d$NumRec)     else rep(NA_character_, n)
  v_valeur     <- if (colonne      %in% cn) as.character(d[[colonne]]) else rep(NA_character_, n)
  tibble(
    NomFichier = v_nomfichier,
    df         = nom_df,
    NumRel     = v_numrel,
    NumRec     = v_numrec,
    colonne    = colonne,
    valeur     = v_valeur,
    probleme   = probleme
  )
}

# Classification fine d'un vecteur de codes récolte -> catégorie
classer_numrec <- function(x) {
  pat_core   <- "^[A-Za-z]{1,3}[0-9]{2,3}[-_ ][0-9]{2,4}$"
  pat_andra2 <- "^ZB[0-9]{1,2}-[0-9]{1,2}$"   # Andrafiamena court : ZB1-05
  pat_maro   <- "_TL[a-z]{3}[0-9]{4}$"
  pat_andra  <- "^[A-Z]{2}[0-9]{4,5}$"
  pat_herb   <- "^[A-Z]{2,3} [0-9]{2,4}$"
  pat_var    <- "^[A-Za-z]{1,3}[0-9]{2,3}[-_ ][0-9]{2,4}[a-zA-Z'()]+.*$"
  pat_num    <- "^[0-9]+$"
  pat_alpha  <- "^[A-Za-z. ]+$"
  dplyr::case_when(
    is.na(x) | x == ""            ~ NA_character_,
    str_detect(x, pat_core)       ~ "standard",
    str_detect(x, pat_andra2)     ~ "ok_andrafiamena",
    str_detect(x, pat_maro)       ~ "ok_marojejy",
    str_detect(x, pat_andra)      ~ "ok_andrafiamena",
    str_detect(x, pat_herb)       ~ "ok_herbier",
    str_detect(x, pat_var)        ~ "variante",
    str_detect(x, pat_num)        ~ "prefixe_manquant",
    str_detect(x, pat_alpha)      ~ "nom_de_plante",
    TRUE                          ~ "illisible"
  )
}
# Catégories considérées comme valides (non signalées)
cat_ok <- c("standard", "ok_marojejy", "ok_andrafiamena", "ok_herbier")

# ---- 1. DonRel ----
DonRel_num <- DonRel %>%
  mutate(
    Longueur_n = suppressWarnings(as.numeric(Longueur)),
    Hmin_n     = suppressWarnings(as.numeric(Hmin)),
    Hmax_n     = suppressWarnings(as.numeric(Hmax)),
    NumPieds_n = suppressWarnings(as.numeric(NumPieds))
  ) %>%
  # Protocole Chatelain (1996) : jalon tous les 2 m sur 100 m -> 50 positions paires.
  group_by(NumRel) %>%
  mutate(
    n_points = n_distinct(Longueur_n, na.rm = TRUE),
    long_max = suppressWarnings(max(Longueur_n, na.rm = TRUE))
  ) %>%
  ungroup()

check_rel <- bind_rows(
  flag(DonRel, is.na(NumRel)   | NumRel   == "", "NumRel",   "NumRel vide",   "DonRel"),
  flag(DonRel, is.na(NumRec)   | NumRec   == "", "NumRec",   "NumRec vide",   "DonRel"),
  flag(DonRel, is.na(Longueur) | Longueur == "", "Longueur", "Longueur vide", "DonRel"),
  flag(DonRel, is.na(Hmin)     | Hmin     == "", "Hmin",     "Hmin vide",     "DonRel"),
  flag(DonRel_num, !is.na(Longueur) & Longueur != "" & is.na(Longueur_n), "Longueur", "Longueur non numerique", "DonRel"),
  flag(DonRel_num, !is.na(Hmin) & Hmin != "" & is.na(Hmin_n), "Hmin", "Hmin non numerique", "DonRel"),
  flag(DonRel_num, !is.na(Hmax) & Hmax != "" & is.na(Hmax_n), "Hmax", "Hmax non numerique", "DonRel"),
  # flag(DonRel_num, !is.na(NumPieds) & NumPieds != "" & is.na(NumPieds_n), "NumPieds", "NumPieds non numerique", "DonRel"),
  flag(DonRel_num, !is.na(Hmin_n) & Hmin_n < 0,  "Hmin", "Hmin negatif", "DonRel"),
  flag(DonRel_num, !is.na(Hmax_n) & Hmax_n < 0,  "Hmax", "Hmax negatif", "DonRel"),
  flag(DonRel_num, !is.na(Hmax_n) & Hmax_n > 40, "Hmax", "Hmax > 40 m (a verifier)", "DonRel"),
  flag(DonRel_num, !is.na(Longueur_n) & Longueur_n < 0, "Longueur", "Longueur negative", "DonRel"),
  flag(DonRel_num, !is.na(Longueur_n) & (Longueur_n < 0 | Longueur_n > 100), "Longueur", "Longueur hors [0,100]", "DonRel"),
  flag(DonRel_num, !is.na(Longueur_n) & Longueur_n %% 2 != 0, "Longueur", "Longueur non paire", "DonRel"),
  flag(DonRel_num, !is.na(Hmin_n) & !is.na(Hmax_n) & Hmax_n < Hmin_n, "Hmax", "Hmax < Hmin", "DonRel")
)

# Controles au niveau du releve : une ligne par NumRel, pas par contact.
DonRel_rel <- DonRel_num %>% distinct(NumRel, .keep_all = TRUE)
check_rel <- bind_rows(
  check_rel,
  flag(DonRel_rel, n_points != 50,                        "n_points", "Nombre de points != 50",        "DonRel"),
  flag(DonRel_rel, is.finite(long_max) & long_max != 100, "long_max", "Longueur de transect != 100 m", "DonRel")
)

# Attributs derives non numeriques : categorie du NumRec, coherence individu/identification,
# lignes strictement dupliquees.
# Un NumPieds = un individu (Chatelain 1996) : plusieurs contacts possibles, un seul NumRec attendu.
# Cle = NumRel + NumPieds, la numerotation des pieds etant interne au releve.
DonRel_cat <- DonRel %>%
  mutate(
    cat_numrec = classer_numrec(NumRec),
    pied    = if_else(is.na(NumPieds) | NumPieds %in% c("", "0"), NA_character_, str_c(NumRel, "|", NumPieds)),
    cle_rec = na_if(str_squish(str_to_lower(NumRec)), "")
  ) %>%
  group_by(pied) %>%
  mutate(n_ident = n_distinct(cle_rec, na.rm = TRUE)) %>%
  ungroup() %>%
  add_count(NumRel, Longueur, NumRec, NumPieds, Hmin, Hmax, name = "n_dup")

check_rel <- bind_rows(
  check_rel,
  # flag(DonRel_cat, !is.na(cat_numrec) & !(cat_numrec %in% cat_ok) & cat_numrec == "variante", "NumRec", "NumRec variante (a/b/bis)", "DonRel"),
  flag(DonRel_cat, cat_numrec == "prefixe_manquant", "NumRec", "NumRec prefixe manquant", "DonRel"),
  flag(DonRel_cat, cat_numrec == "nom_de_plante",    "NumRec", "NumRec = nom de plante",  "DonRel"),
  flag(DonRel_cat, cat_numrec == "illisible",        "NumRec", "NumRec illisible",        "DonRel"),
  flag(DonRel_cat, !is.na(pied) & n_ident > 1,       "NumPieds", "NumPieds identifications multiples", "DonRel"),
  flag(DonRel_cat, n_dup > 1 & !is.na(NumRel) & !is.na(Longueur), "NumRec", "Ligne dupliquee (releve+position+recolte+pied)", "DonRel")
)

# ---- 2. DonGen ----
DonGen_num <- DonGen %>%
  mutate(
    Lat_n  = suppressWarnings(as.numeric(Lat)),
    Long_n = suppressWarnings(as.numeric(Long))
  ) %>%
  add_count(Lat_n, Long_n, name = "n_coord")

check_gen <- bind_rows(
  flag(DonGen, is.na(NumRel)    | NumRel    == "", "NumRel",    "NumRel vide",    "DonGen"),
  flag(DonGen, is.na(NomMassif) | NomMassif == "", "NomMassif", "NomMassif vide", "DonGen"),
  flag(DonGen, is.na(Projet)    | Projet    == "", "Projet",    "Projet vide",    "DonGen"),
  flag(DonGen, is.na(Lat)       | Lat       == "", "Lat",       "Lat vide",       "DonGen"),
  flag(DonGen, is.na(Long)      | Long      == "", "Long",      "Long vide",      "DonGen"),
  flag(DonGen_num, !is.na(Lat)  & Lat  != "" & is.na(Lat_n),  "Lat",  "Lat non numerique",  "DonGen"),
  flag(DonGen_num, !is.na(Long) & Long != "" & is.na(Long_n), "Long", "Long non numerique", "DonGen"),
  # Convention du fichier : latitudes stockees en positif (Sud implicite).
  # On teste donc la plage sur la valeur absolue, et on signale le signe a part.
  flag(DonGen_num, !is.na(Lat_n)  & (abs(Lat_n) > 26 | abs(Lat_n) < 11), "Lat",  "Lat hors plage Madagascar",  "DonGen"),
  flag(DonGen_num, !is.na(Long_n) & (Long_n < 42  | Long_n > 51),        "Long", "Long hors plage Madagascar", "DonGen"),
  flag(DonGen_num, !is.na(Lat_n) & Lat_n > 0, "Lat", "Lat positive (convention signe a verifier)", "DonGen"),
  # Recoupe partiellement "NumRel duplique" : le cas suspect est un NumRel unique a coordonnees partagees.
  flag(DonGen_num, !is.na(Lat_n) & !is.na(Long_n) & n_coord > 1, "Lat", "Coordonnees partagees par plusieurs releves", "DonGen")
)

check_gen <- bind_rows(
  check_gen,
  DonGen %>%
    filter(!is.na(NumRel) & NumRel != "") %>%
    add_count(NumRel, name = "n") %>%
    flag(n > 1, "NumRel", "NumRel duplique dans DonGen", "DonGen")
)

variantes_gen <- imap_dfr(
  DonGen %>% select(any_of(c("Projet", "NomMassif", "Topo", "Année"))),
  ~ tibble(colonne = .y,
           valeur  = sort(unique(.x)),
           cle_norm = valeur %>% str_to_lower() %>% str_trim() %>% str_replace_all("[_\\s]+", "-"))
) %>%
  group_by(colonne, cle_norm) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  arrange(colonne, cle_norm, valeur)

# ---- 3. DonSp ----
DonSp_cat <- DonSp %>%
  mutate(
    cat_numrec = classer_numrec(NumRec),
    cat_ferc   = classer_numrec(NRecFerConf),
    cat_stec   = classer_numrec(NRecSteConf)
  )

check_sp <- bind_rows(
  flag(DonSp, is.na(NumRec) | NumRec == "", "NumRec", "NumRec vide", "DonSp"),
  # NumRec : catégories fines
  # flag(DonSp_cat, cat_numrec == "variante",         "NumRec", "NumRec variante (a/b/bis)", "DonSp"),
  flag(DonSp_cat, cat_numrec == "prefixe_manquant", "NumRec", "NumRec prefixe manquant",   "DonSp"),
  flag(DonSp_cat, cat_numrec == "nom_de_plante",    "NumRec", "NumRec = nom de plante",    "DonSp"),
  flag(DonSp_cat, cat_numrec == "illisible",        "NumRec", "NumRec illisible",          "DonSp"),
  # NRecFerConf / NRecSteConf : même grammaire que NumRec
  flag(DonSp_cat, !is.na(cat_ferc) & !(cat_ferc %in% cat_ok) & cat_ferc != "variante",
       "NRecFerConf", "NRecFerConf format inattendu", "DonSp"),
  flag(DonSp_cat, !is.na(cat_stec) & !(cat_stec %in% cat_ok) & cat_stec != "variante",
       "NRecSteConf", "NRecSteConf format inattendu", "DonSp")
)

check_sp <- bind_rows(
  check_sp,
  DonSp %>%
    filter(!is.na(NumRec) & NumRec != "") %>%
    add_count(NumRec, name = "n") %>%
    flag(n > 1, "NumRec", "NumRec en doublon dans DonSp", "DonSp")
)

# ---- 4. Coherence referentielle ----
numrel_gen <- DonGen %>% pull(NumRel) %>% na.omit() %>% unique()
numrel_rel <- DonRel %>% pull(NumRel) %>% na.omit() %>% unique()
numrec_sp  <- DonSp  %>% pull(NumRec) %>% na.omit() %>% unique()
numrec_rel <- DonRel %>% pull(NumRec) %>% na.omit() %>% unique()

check_ref <- bind_rows(
  tibble(NumRel = setdiff(numrel_rel, numrel_gen)) %>%
    transmute(df = "DonRel", NumRel, colonne = "NumRel", probleme = "NumRel absent de DonGen"),
  tibble(NumRel = setdiff(numrel_gen, numrel_rel)) %>%
    transmute(df = "DonGen", NumRel, colonne = "NumRel", probleme = "NumRel sans releve lineaire"),
  tibble(NumRec = setdiff(numrec_rel, numrec_sp)) %>%
    transmute(df = "DonRel", NumRec, colonne = "NumRec", probleme = "NumRec absent de DonSp"),
  # tibble(NumRec = setdiff(numrec_sp, numrec_rel)) %>%
  #   transmute(df = "DonSp", NumRec, colonne = "NumRec", probleme = "NumRec sans contact dans DonRel")
)

# ---- 5. Rapport ----
check_all <- bind_rows(check_rel, check_gen, check_sp, check_ref)

resume <- check_all %>%
  count(df, probleme, name = "n") %>%
  arrange(df, desc(n))

cat("\n===== RESUME DES ANOMALIES =====\n")
print(as.data.frame(resume))
cat("\nTotal anomalies:", nrow(check_all), "\n")
cat("\n===== VARIANTES ORTHOGRAPHIQUES (extrait) =====\n")
print(as.data.frame(head(variantes_gen, 20)))

setwd(dir)
write_xlsx(list(anomalies = check_all, variantes = variantes_gen), "check_all.xlsx")

# ---- 6. Export des données compilées ----


data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

# export csv dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "All_compil_exportR.xlsx")