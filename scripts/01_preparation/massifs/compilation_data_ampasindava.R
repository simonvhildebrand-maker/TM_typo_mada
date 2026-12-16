# le script permet de formater un fichier unique pour les données d'Ampasandivaavec une mise
# en forme similaire aux autres missions: 1 fichier avec 3 onglets (général, sp et données brutes de relevés)
# la première étape consiste à réunir toutes les données des relevés réalisés à Ampasindava. Intitiallement, 
# ces données sont stockées dans des fichiers excel séparés. Il s'agira ensuite de regarder et nettoyer les données.
# La seconde étape permet de fusionner ce nouveau fichier avec les données générales et d'espèces en 3 onglet
# Entrées (ce dossier) : Ampasindava_LIRA-HOPS.xlsx, LIRA-RELEVE-V001.xls à V092.xls
# Sortie : 00.2_donnees/brut_compil/Ampasindava_RelevesLIRA-HOPS_exportR.xlsx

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


# préparation espce de travail -----------------------
setwd(file.path(dir_racine, "00.1_donnees_initiales/02_Ampasindava_compilation"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

# chargement des librairies -------------------------
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)

# IMPORTATION DONNEES -----------------------------------------------------
ampas.gen <- read_excel("Ampasindava_LIRA-HOPS.xlsx", sheet = "donnes_general" )
ampas.sp <- read_excel("Ampasindava_LIRA-HOPS.xlsx", sheet = "releve_sp")

# import des données de tous les relevés
files <- sprintf("LIRA-RELEVE-V%03d.xls", 1:92)
# déterminer le type de données dans les colonnes pour l'import
type_col <- c("numeric", "text", "text", "text", "text", "text", "text", "text","text","numeric","numeric", "numeric", "numeric", "numeric")

list_data <- lapply(files, function(f) {
  sheets <- excel_sheets(f)
  # Vérifier si l’onglet cible est présent
  if ("LIRA-RELEVE-que NR val" %in% sheets) {
    read_excel(f, sheet = "LIRA-RELEVE-que NR val", col_types = type_col) %>%
      mutate(source_file = f)
  } else {
    # Retourner NULL si l’onglet n’existe pas
    NULL
  }
})

# COMPILATION DES DONNEES -------------------------------------------------
# compiler les données de tous les relevés
ampas_r_all_data <- bind_rows(list_data)
sort(unique(ampas_r_all_data$NumRel))

# formatage données relevés
ampas_r_all_data <- ampas_r_all_data %>%
  mutate(Longueur = longueur, .keep = "unused") %>% 
  select(NumRel, Longueur, NumRec, Hmin, Hmax, NumPieds)

# formatage données générales¨
ampas.gen <- ampas.gen %>%
  mutate(Lat = Latitude, Long = Longitude, NumRel = `Num relevé` , NomMassif = Massif, Projet = "Ampasindava", .keep = "unused") %>% 
  select(NumRel, Année, Projet, NomMassif, Lat, Long) 

# nettoyage données espèces
ampas.sp <- ampas.sp %>% 
  mutate(NumRec = `N° réc- stérile`, .keep = "unused") %>% 
  select(NRecFerConf, NRecSteConf, NumRec, FamProv, TaxProv)

# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = ampas.gen, 
                         "Donnees_sp" = ampas.sp,
                         "Donnees_releves" = ampas_r_all_data)

setwd(dir_export)
write_xlsx(data_all_onglets, "Ampasindava_RelevesLIRA-HOPS_exportR.xlsx")

