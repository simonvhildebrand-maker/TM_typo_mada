# =====================================================================
# COMPILATION — Marojejy
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrées : coord_marojejy.xlsx, converted_xlsx/*.xlsx
# (produits par Conversion_fichiers.R)
# Sortie : 00.2_donnees/brut_compil/Marojejy_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/05_Marojejy"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

# chargement des librairies -------------------------
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)
library(purrr)

# Importer le fichier ----------------------------------
coord <- read_excel("coord_marojejy.xlsx")

setwd(file.path(dir_racine, "00.1_donnees_initiales/05_Marojejy/converted_xlsx"))
fichiers <- list.files(full.names = TRUE)

importer_releve <- function(chemin) {
  
  num_rel <- tools::file_path_sans_ext(basename(chemin))
  
  brut <- read_excel(chemin, sheet = "FREL", col_names = FALSE, col_types = "text")
  ligne_hdr <- which(brut[[5]] == "ESPECES")[1]
  
  don <- brut[(ligne_hdr + 1):nrow(brut), 5:10]
  names(don) <- c("ESPECES", "famille", "frequence", "longeur", "hauteur", "H.")
  
  don <- don %>%
    filter(!(ESPECES %in% "zzz")) %>%
    filter(if_any(everything(), ~ !is.na(.)))
  
  # bloc = individu ; numérotés dans l'ordre du relevé, tous taxons confondus
  don <- don %>%
    mutate(bloc = cumsum(!is.na(ESPECES) & ESPECES != "")) %>%
    group_by(bloc) %>%
    fill(ESPECES, famille, .direction = "down") %>%
    ungroup() %>%
    # NumPieds = identifiant d'individu unique dans le relevé
    mutate(NumPieds = match(bloc, unique(bloc)))
  
  don %>%
    mutate(
      NumRel = num_rel,
      NumRec = paste0(str_replace_all(ESPECES, "\\s+", "_"), "_", num_rel)
    ) %>%
    transmute(
      NumRel, ESPECES, famille, NumRec,
      Longueur = as.numeric(longeur),
      Hmin     = as.numeric(hauteur),
      Hmax     = as.numeric(`H.`),
      NumPieds
    )
}

# --- Import de tous les fichiers ---
fichiers <- list.files(full.names = TRUE, pattern = "\\.xlsx$")
tout <- map_dfr(fichiers, importer_releve)

# --- DonRel ---
DonRel <- tout %>%
  select(NumRel, NumRec, Longueur, Hmin, Hmax, NumPieds)

# --- DonSp : une ligne par espèce-relevé ---
DonSp <- tout %>%
  distinct(NumRec, ESPECES, famille) %>%
  transmute(NumRec, TaxProv = ESPECES, FamProv = famille)

# DonGen
DonGen <- tout %>%
  distinct(NumRel) %>% 
  left_join(coord, by = "NumRel") %>% 
  mutate(Année = 1996, Projet = "Marojejy", NomMassif = "Marojejy", Lat = Latitude, Long = Longitude) %>% 
  select(NumRel, Année, Projet, NomMassif, Lat, Long) 

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

setwd(dir_export)
write_xlsx(data_all_onglets, "Marojejy_RelevesLIRA-HOPS_exportR.xlsx")
