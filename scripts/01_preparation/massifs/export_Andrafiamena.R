# =====================================================================
# COMPILATION — Andrafiamena
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrée (ce dossier) : Andrafiamena_RelevésLira-HOPS.xls
# Sortie : 00.2_donnees/brut_compil/Andrafiamena_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/06_Andrafiamena"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

library(readxl)
library(dplyr)
library(purrr)
library(writexl)

# données
DonGen <- read_excel("Andrafiamena_RelevésLira-HOPS.xls", sheet = "general_info")
DonSp <- read_excel("Andrafiamena_RelevésLira-HOPS.xls", sheet = "species data")
DonRel <- read_excel("Andrafiamena_RelevésLira-HOPS.xls", sheet = "Releve data")

# formatage des données pour compilation
DonGen <- DonGen %>% 
  mutate(NumRel = `Releve number`, Lat = `Latitude décimale`, Long = `Longitude décimale`, NomMassif = Location, Projet = "Andrafiamena", Année = 2010 ) %>% 
  select(NumRel, Projet, NomMassif, Année, Lat, Long)

DonSp <- DonSp %>% 
  mutate(NRecFerConf = `N° confirmed fertile`, NRecSteConf = `N° confirmed sterile identical`, NumRec = `N° sterile`, 
         NumRec = str_replace(NumRec, "^([A-Za-z]{2,3})([0-9]{1,4})$", "\\1 \\2"),
         NRecFerConf = str_replace(NRecFerConf, "^([A-Za-z]{2,3})([0-9]{1,4})$", "\\1 \\2"),
         FamProv = Family, TaxProv = case_when(
           is.na(Genus) & is.na(Species) ~ NA_character_,
           is.na(Species) ~ Genus,
           is.na(Genus)   ~ NA_character_,
           TRUE ~ paste(Genus, Species))) %>% 
  select(NRecFerConf, NRecSteConf, NumRec, FamProv, TaxProv)

DonRel <- DonRel %>% 
  mutate(NumRel = `Releve number`, Longueur = Distance, NumRec = `Species number`
         ,Hmin = `Hauteurs min contacts (m)`, Hmax = `Hauteurs max contacts (m)`, NumPieds = `Tree number`,
         NumRec = str_replace(NumRec, "^([A-Za-z]{2,3})([0-9]{1,4})$", "\\1 \\2")) %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

# export csv dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "Andrafiamena_RelevesLIRA-HOPS_exportR.xlsx")
