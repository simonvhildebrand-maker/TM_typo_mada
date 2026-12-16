# =====================================================================
# COMPILATION — Fragments du nord, mission 2024-2025
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrées (ce dossier) : RELEVE Albert & Elinah Mission 2024-2025.xlsx,
# Lira_nordmada2025.xlsx, Numrec_taxon_valide.txt
# Sortie : 00.2_donnees/brut_compil/FragNord2025_RelevesLIRA-HOPS_exportR.xlsx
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
dir <- file.path(dir_racine, "00.1_donnees_initiales/08_FragNord25")
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

setwd(dir)

library(readxl)
library(dplyr)
library(purrr)
library(writexl)
library(stringr)

# données
DonGen <- read_excel("RELEVE Albert & Elinah Mission 2024-2025.xlsx", sheet = "LIRA-HOPS")
DonRel_A <- read_excel("RELEVE Albert & Elinah Mission 2024-2025.xlsx", sheet = "Releve linéaire Albert&Elinah")

DonRel_E <- read_excel("Lira_nordmada2025.xlsx", sheet = "Lira_relevelineaireAE011-15")
DonSp <- read_excel("Lira_nordmada2025.xlsx", sheet = "Lira-hops-frgmforest")

# nettoyage données générales¨
DonGen <- DonGen %>% 
  mutate(Année = 2025, Lat = y, Long = x, NumRel = Numero, .keep = "unused") %>% 
  select(NumRel, Année, Projet, NomMassif, Lat, Long) 

# nettoyage données relevés
DonRel_A <- DonRel_A %>% 
  mutate(NumRel = Numéro, Longueur = longueur, Hmin = as.numeric(Hmin), NumPieds = as.numeric(NumPieds), 
         NumRec = if_else (str_detect(NumRec, "AEO"), str_replace(NumRec, "AEO", "AE0"), NumRec)) %>% 
  select(NumRel, Longueur, NumRec,Hmin, Hmax, NumPieds)

DonRel_E <- DonRel_E %>% 
  mutate(NumRel = `NumOrdr0-4000m`, Longueur = Hmin, NumRec = NumPieds, Hmin = Hmax, Hmax = round(as.numeric(DonRel_E$frq), 1), NumPieds = longueur,
         NumRec = if_else (str_detect(NumRec, "AEO"), str_replace(NumRec, "AEO", "AE0"), NumRec)) %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds)

DonRel <- bind_rows(DonRel_A, DonRel_E) 

# formater les NumRec sous forme de taxon en XX_FN25
DonRel <- DonRel %>% 
  mutate(NumRec = if_else(!str_detect(NumRec, "[0-9]"), paste0(NumRec, "_FN25"), NumRec))


# nettoyage données espèces
DonSp <- DonSp %>% 
  select(NRecFerConf, NRecSteConf, familleprov, TaxProv, `N° réc- stérile`) %>% 
  mutate(NumRec = `N° réc- stérile`, FamProv = familleprov ,.keep = "unused")

# importer les NumRec non conformes mais avec taxon valide
NumRec_taxon <- file.path(dir, "Numrec_taxon_valide.txt")
Numrec_import <- read.delim(NumRec_taxon, stringsAsFactors = FALSE, encoding = "UTF-8")

Numrec_import <- Numrec_import %>% 
  mutate(TaxProv = NumRec,
         NumRec = paste0(NumRec, "_FN25"))

DonSp <- merge(DonSp, Numrec_import, all = T)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp,
                         "Donnees_releves" = DonRel)

# export csv dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "FragNord2025_RelevesLIRA-HOPS_exportR.xlsx")
