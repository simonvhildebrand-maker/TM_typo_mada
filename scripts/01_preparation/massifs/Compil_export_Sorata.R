# =====================================================================
# COMPILATION — Sorata
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrée (ce dossier) : Données relevé lineaire_2022.xlsx
# Sortie : 00.2_donnees/brut_compil/Sorata_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/03_Sorata"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

library(readxl)
library(dplyr)
library(purrr)
library(writexl)

# données
DonGen <- read_excel("Données relevé lineaire_2022.xlsx", sheet = "DonGen")
DonSp <- read_excel("Données relevé lineaire_2022.xlsx", sheet = "DonSp")
DonRel <- read_excel("Données relevé lineaire_2022.xlsx", sheet = "DonRel")

# formatage des données pour compilation
DonGen <- DonGen %>% 
  mutate(Lat = lat_6Chiffres, Long = Lon_6Chiffres, Année = 2025) %>% 
  select(NumRel, Projet, NomMassif, Année, Lat, Long)

DonSp <- DonSp %>% 
  mutate(NumRec = NumRecSterileIn) %>% 
  select(NRecFerConf, NRecSteConf, NumRec, FamProv, TaxProv)

DonRel <- DonRel %>% 
  mutate(NumRel = `Numéro relevé`, Hmin = `Hauteur min`, Hmax = `Hauteur max`, NumRec = `Numéro de récolte`, NumPieds = `Numéro Pieds`,
         Hmin = ifelse(is.na(Hmin) & !is.na(Hmax), Hmax, Hmin),
         NumRec = str_replace_all(NumRec, "-(?=\\d{1,3}$)", "_") %>%
               str_replace_all("(\\D)(\\d{1,2})([_-])", "\\10\\2\\3") %>%
               str_replace_all("(\\D)(\\d{1,2})$", "\\10\\2")
           ) %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

# export csv dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "Sorata_RelevesLIRA-HOPS_exportR.xlsx")
