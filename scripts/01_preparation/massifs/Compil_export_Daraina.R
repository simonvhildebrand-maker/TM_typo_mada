# =====================================================================
# COMPILATION — Daraina (Loky Manambato)
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrées (ce dossier) : Daraina_RelevesLIRA-HOPS.xlsx, coord.xlsx
# Sortie : 00.2_donnees/brut_compil/Daraina_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/07_Daraina"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

library(readxl)
library(dplyr)
library(purrr)
library(writexl)

# données
DonGen <- read_excel("Daraina_RelevesLIRA-HOPS.xlsx", sheet = "LIRA-HOPS")
DonSp <- read_excel("Daraina_RelevesLIRA-HOPS.xlsx", sheet = "Donnees_sp")
DonRel <- read_excel("Daraina_RelevesLIRA-HOPS.xlsx", sheet = "Donnees_releves")
coord <- read_excel("coord.xlsx")

# formatage des données pour compilation
DonGen <- DonGen %>% 
  left_join(coord, by = "NumRel") %>% 
  mutate( Projet = "Daraina", Lat = Latitude, Long = Longitude, Année = 2008) %>% 
  select(NumRel, Projet, NomMassif, Année, Lat, Long)

DonSp <- DonSp %>% 
  select(NRecFerConf, NRecSteConf, NumRec, FamProv, TaxProv)

DonRel <- DonRel %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

# export csv dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "Daraina_RelevesLIRA-HOPS_exportR.xlsx")
