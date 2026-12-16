# =====================================================================
# COMPILATION — Manongarivo
# Met les relevés au format commun (un fichier, trois onglets : données générales,
# espèces, relevés). Entrées (ce dossier) : manongarivo_donnees_generales.xlsx,
# Fiche_CC-70 à 76, Fiche_LG-13 à 16, Fiche_MGV-1 à 6 (.XLS)
# Sortie : 00.2_donnees/brut_compil/Manongarivo_RelevesLIRA-HOPS_exportR.xlsx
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
setwd(file.path(dir_racine, "00.1_donnees_initiales/04_Manongarivo_compilation"))
dir_export <- file.path(dir_racine, "00.2_donnees/brut_compil")

library(readxl)
library(dplyr)
library(purrr)
library(writexl)
library(stringr)
library(stringi)

# Importer les fichiers (partie relevés) ----------------------------------
files_CC <- sprintf("Fiche_CC-%02d.XLS", 70:76)
files_LG <- sprintf("Fiche_LG-%02d.XLS", 13:16)
files_MGV <- sprintf("Fiche_MGV-%1d.XLS", 1:6)
files <- c(files_CC, files_LG, files_MGV)
DonGen <- read_excel("manongarivo_donnees_generales.xlsx")

# formater les données de relevés
nom_col <-nom_col <- c("Taxon", "recouv_tot", "Nb_ind", "0-2", "2-4", "4-8", "8-16", "16-32", "32>", "Fichier")

list_data <- lapply(files, function(f) {
  if (file.exists(f)) {
      read_excel(f, sheet = 2) %>% 
      mutate(Fichier = f)
  } else {
    NULL  # si le fichier n'existe pas
  }
})

all_data <- bind_rows(list_data)
colnames(all_data) <- nom_col


DonSp <- all_data %>% 
  transmute(
    NumRel   = str_extract(Fichier, "(?<=Fiche_)[^.]+"),
    TaxProv  = stri_trans_general(Taxon, id = "Latin-ASCII"),
    Nb_ind = str_remove_all(Nb_ind, "[()]")
  )

# formater données générales
# fonction de conversion des coord degrés-minute en décimal
dms_to_dd <- function(x) {
  deg  <- as.numeric(str_extract(x, "\\d+(?=°)"))
  min  <- as.numeric(str_extract(x, "(?<=°)\\s*\\d+(?=')"))
  hemi <- str_extract(x, "[NSEW]")
  dd   <- deg + min / 60
  ifelse(hemi %in% c("S", "W"), -dd, dd)
}
  
DonGen <- DonGen %>% 
  mutate(Lat = dms_to_dd(GPS_x),
         Long = dms_to_dd(GPS_y),
         Année = 1998,
         NomMassif = Projet,
         Longueur_transect = Longueur) %>% 
  select(NumRel, Projet, NomMassif, Année, Lat, Long, Longueur_transect, dist_points)


# preparation export d'un fichier excel avec 3 onglets
data_all_onglets <- list("LIRA-HOPS" = DonGen, 
                         "Donnees_sp" = DonSp)


# export dans dossier des données compilées
setwd(dir_export)
write_xlsx(data_all_onglets, "Manongarivo_RelevesLIRA-HOPS_exportR.xlsx")


