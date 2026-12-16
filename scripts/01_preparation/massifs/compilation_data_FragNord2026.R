# =====================================================================
# COMPILATION — Fragments du nord, mission 2026
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrées (ce dossier) : SF001.xlsx à SF012.xlsx,
# Correspondance_identif_numrecFNord26.xlsx
# Sortie : 00.2_donnees/brut_compil/FragNord2026_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/09_FragNord26"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

# chargement des librairies -------------------------
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)

# IMPORTATION DONNEES -----------------------------------------------------
identif <- read_excel("Correspondance_identif_numrecFNord26.xlsx")
# import des données de tous les relevés
files <- sprintf("SF%03d.xlsx", 1:12)

lire_onglet <- function(fichiers, onglet) {
  bind_rows(lapply(fichiers, function(f) {
    read_excel(f, sheet = onglet, col_types = "text") %>% 
      mutate(Fichier = f)
  }))
}

DonGen <- lire_onglet(files, "Donnees_Generales")
DonSp  <- lire_onglet(files, "Donnees_sp")
DonRel <- lire_onglet(files, "Donnees_releves lineaires")

# COMPILATION DES DONNEES -------------------------------------------------

# formatage données relevés
DonRel <- DonRel %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds) %>% 
  mutate(Hmin = round(as.numeric(Hmin), 1), Hmax = round(as.numeric(Hmax),1), Longueur = as.integer(Longueur),
         NumRec = str_replace(NumRec, "_", "-"))

# formatage données générales¨
DonGen <- DonGen %>%
  filter(str_detect(NumRel, "SF")) %>% 
  mutate(Année = 2026, Lat = Latitude_debut, Long = Longitude_debut, Projet = Projet) %>% 
  select(NumRel, Année, Projet, NomMassif, Lat, Long) 

# nettoyage données espèces
identif <- identif %>% 
  mutate(NumRec = `Code brut`,
         TaxProv_id = `Noms scientifiques après rapprochement et identification`,
         FamProv_id = `Familles après rapprochement et identification`,
         .keep = "unused")

DonSp <- DonSp %>% 
  mutate(NumRec = str_replace(NumRec, "_", "-")) %>% 
  left_join(identif, by = "NumRec") %>%
  mutate(FamProv = case_when(FamProv_id == "indet" ~ FamProv,
                             T ~ FamProv_id),
         TaxProv = case_when(str_detect(TaxProv_id, "indet") ~ TaxProv,
                                        T ~ TaxProv_id),
         NRecFerConf = case_when(str_detect(NRecFerProb, "\\?") ~ NRecFerConf,
                                 !is.na(NRecFerConf) ~ NRecFerConf,
                                 T ~ NRecFerProb),
         NRecSteConf = case_when(str_detect(NRecSteProb, "\\?") ~ NRecSteConf,
                                 !is.na(NRecSteConf) ~ NRecSteConf,
                                T ~ NRecSteProb),
         NRecFerConf = str_replace(NRecFerConf, "^([A-Za-z]{2,3})([0-9]{1,4})$", "\\1 \\2")) %>% 
  select(NRecFerConf, NRecSteConf, NumRec, FamProv, TaxProv)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

setwd(dir_export)
write_xlsx(data_all_onglets, "FragNord2026_RelevesLIRA-HOPS_exportR.xlsx")

