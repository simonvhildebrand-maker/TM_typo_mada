# =====================================================================
# COMPILATION — Montagne d'Ambre
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrées (ce dossier) : Ambre_RelevesLIRA-HOPS.xlsx, NomMassif_Ambre.xlsx
# Sortie : 00.2_donnees/brut_compil/Ambre_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/01_Ambre_compilation"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

library(readxl)
library(dplyr)
library(purrr)
library(writexl)

# données
Ambre_gen <- read_excel("Ambre_RelevesLIRA-HOPS.xlsx", sheet = 1)
Ambre_spe <- read_excel("Ambre_RelevesLIRA-HOPS.xlsx", sheet = 2)
Ambre_rel <- read_excel("Ambre_RelevesLIRA-HOPS.xlsx", sheet = 3)
mass <- read_excel("NomMassif_Ambre.xlsx")

# nettoyage données générales¨
mass <- mass %>% 
  select(NumRel, Projet, NomMassif)

Ambre_gen <- Ambre_gen %>% 
  select(NumRel, Année, X, Y) %>% 
  left_join(mass, by="NumRel") %>%
  mutate(Long = X, Lat = Y, Projet = "Ambre", .keep = "unused")

# nettoyage données relevés
Ambre_rel <- Ambre_rel %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds)

# nettoyage données espèces
Ambre_spe <- Ambre_spe %>% 
  select(NRecFerConf, NRecSteConf, NumRec, FamProv, TaxProv)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = Ambre_gen, 
                         "Donnees_sp" = Ambre_spe,
                         "Donnees_releves" = Ambre_rel)

# export csv dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "Ambre_RelevesLIRA-HOPS_exportR.xlsx")

