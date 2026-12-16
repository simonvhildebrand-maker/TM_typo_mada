# =====================================================================
# DETERMINATION TAXONOMIQUE : table de correspondance NumRec -> taxon
# Script sequentiel, chaque etape autonome et relançable.
# Objet central : corr (une ligne par NumRec distinct de DonSp).
# DonRel n'intervient PAS ici (matrice sites x especes = script suivant).
# Priorite : SIB > Sorata > provisoire (source). Herbier fait foi.
# Entrées : 00.2_donnees/All_compil_exportR.xlsx, brut_compil/Manongarivo_..._exportR.xlsx,
# bd_croisement/ (bases du CJBG), corrections_taxons.xlsx et arbitrages Tropicos (ce dossier)
# Sorties : 00.2_donnees/correspondance_NumRec_taxon.txt, crosswalk_manongarivo.txt ;
# Correspondance_NumRec_Taxon.xlsx (ce dossier, contrôles)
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

library(readxl); library(dplyr); library(tidyr); library(stringr)
library(writexl)

dir        <- file.path(dir_racine, "00.5_croisementBD_CJB")
dir_export <- file.path(dir_racine, "00.2_donnees")
dir_data   <- file.path(dir_racine, "00.2_donnees")
dir_bd     <- file.path(dir_racine, "00.2_donnees/bd_croisement")
setwd(dir)

# =====================================================================
# 0. IMPORT
# =====================================================================
fichier_compil <- file.path(dir_data, "All_compil_exportR.xlsx")
DonSp  <- read_excel(fichier_compil, sheet = "Donnees_sp", col_types = "text")
DonRel <- read_excel(fichier_compil, sheet = "Donnees_releves", col_types = "text")

acr     <- read_excel(file.path(dir_bd, "acronyme_famille.xls"), col_names = FALSE)
extSIB1 <- read_excel(file.path(dir_bd, "REC_LOC_MDG_20251008.xlsx"), sheet = 1)
Sor_raw <- read_excel(file.path(dir_bd, "BdSorata.xls"), sheet = "SorataBd")

# Preparation SIB : clef NUMERO_COLLECTEUR
SIB <- extSIB1 %>%
  transmute(
    NUMERO_COLLECTEUR = as.character(NUMERO_COLLECTEUR),
    SIB_FAMILLE = NOM_FAMILLE, SIB_GENRE = NOM_GENRE, SIB_ESPECE = NOM_ESPECE
  ) %>%
  filter(!is.na(NUMERO_COLLECTEUR)) %>%
  distinct(NUMERO_COLLECTEUR, .keep_all = TRUE)

# Preparation Sorata : clef N_Collecteur, Espece = "Genre espece"
SOR <- Sor_raw %>%
  transmute(
    SOR_COLL = str_squish(as.character(N_Collecteur)),
    SOR_FAMILLE = Famille, SOR_TAXON = Espece
  ) %>%
  filter(!is.na(SOR_COLL) & SOR_COLL != "") %>%
  separate_wider_delim(SOR_TAXON, " ", names = c("SOR_GENRE", "SOR_ESPECE"),
                       too_few = "align_start", too_many = "merge", cols_remove = FALSE) %>%
  distinct(SOR_COLL, .keep_all = TRUE)

# =====================================================================
# MANONGARIVO - CLE SYNTHETIQUE (pas de NumRec : donnees deja agregees
# au niveau communaute, TaxProv est la seule determination disponible,
# rien a aller chercher via SIB/Sorata). On lui fabrique un NumRec
# synthetique pour qu'il traverse la MEME chaine de nettoyage (8a/8b/9,
# 12a-12d) que tout le reste, sans jamais tenter de redirection ou de
# croisement herbier (NRecFerConf/NRecSteConf/FamProv = NA, intentionnel).
# Reintegration partielle assumee : composition floristique seulement,
# pas d'analyse structurale (pas de donnees Hmin/Hmax pour ce massif).
fichier_mgv <- file.path(dir_data, "brut_compil/Manongarivo_RelevesLIRA-HOPS_exportR.xlsx")
DonSp_mgv <- read_excel(fichier_mgv, sheet = "Donnees_sp", col_types = "text") %>%
  filter(!is.na(NumRel) & NumRel != "", !is.na(TaxProv) & TaxProv != "") %>%
  group_by(NumRel) %>%
  mutate(NumRec = sprintf("MGV_%s_%02d", NumRel, row_number())) %>%
  ungroup() %>%
  mutate(NRecFerConf = NA_character_, NRecSteConf = NA_character_, FamProv = NA_character_)

# Crosswalk (NumRel, TaxProv) -> NumRec synthetique, pour re-jointure
# fiable dans Export_matrices.R (pas de recalcul independant de la cle).
crosswalk_mgv <- DonSp_mgv %>% select(NumRel, TaxProv, NumRec)
write.table(crosswalk_mgv, file.path(dir_export, "crosswalk_manongarivo.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")

DonSp <- bind_rows(DonSp, DonSp_mgv %>% select(NumRec, NRecFerConf, NRecSteConf, FamProv, TaxProv))
cat("[Manongarivo] NumRec synthetiques ajoutes a DonSp :", nrow(DonSp_mgv), "\n")

# =====================================================================
# ETAPE 1 - TABLE DES NumRec DISTINCTS (limites a ceux cites dans DonRel)
# =====================================================================
# corr = objet central, mais on se limite aux NumRec REELLEMENT cites en
# contact dans DonRel. Les NumRec presents dans DonSp mais jamais cites
# dans un relevé (echantillons non retenus, doublons de saisie, etc.)
# n'alimentent aucune matrice finale : les garder ne ferait que produire
# des alertes (conflits, divergences, clusters, arbitrage Tropicos) sans
# aucune incidence reelle sur les donnees.
numrec_donrel <- DonRel %>%
  filter(!is.na(NumRec) & NumRec != "") %>%
  mutate(NumRec = str_squish(NumRec)) %>%
  distinct(NumRec) %>%
  pull(NumRec)

corr_sp_tout <- DonSp %>%
  filter(!is.na(NumRec) & NumRec != "") %>%
  mutate(NumRec = str_squish(NumRec)) %>%
  distinct(NumRec, .keep_all = TRUE) %>%
  select(NumRec, NRecFerConf, NRecSteConf, FamProv, TaxProv)

corr_sp <- corr_sp_tout %>% filter(NumRec %in% numrec_donrel | str_starts(NumRec, "MGV_"))

cat("[Etape 1] NumRec de DonSp jamais cites dans DonRel (exclus de corr) :",
    nrow(corr_sp_tout) - nrow(corr_sp), "/", nrow(corr_sp_tout),
    "(Manongarivo exempte de ce filtre : pas de DonRel possible)\n")

# NumRec cites directement dans DonRel (ex. numeros d'herbier type "LN 2056")
# mais absents de DonSp : identifies "a part" dans la pratique de terrain,
# ils n'ont jamais de ligne provisoire propre. Sans cet ajout, la jointure
# DonRel -> table_finale (script 04) echoue pour ces contacts alors meme
# qu'ils sont determines dans SIB/Sorata. Comparaison normalisee
# (str_squish) pour eviter les faux orphelins dus a un espacement variable.
numrec_donrel_orphelins <- tibble(NumRec = numrec_donrel) %>%
  anti_join(corr_sp, by = "NumRec")

cat("[Etape 1] NumRec cites dans DonRel mais absents de DonSp :",
    nrow(numrec_donrel_orphelins), "(ajoutes a corr, sans provisoire propre)\n")

corr <- bind_rows(
  corr_sp,
  numrec_donrel_orphelins %>%
    mutate(NRecFerConf = NA_character_, NRecSteConf = NA_character_,
           FamProv = NA_character_, TaxProv = NA_character_)
)
# =====================================================================
# ETAPE 2 - DETECTER LES CONFLITS
# =====================================================================
conflits_taxprov <- DonSp %>%
  filter(!is.na(NumRec) & NumRec != "", !is.na(TaxProv) & TaxProv != "") %>%
  distinct(NumRec, TaxProv) %>%
  group_by(NumRec) %>% filter(n() > 1) %>% ungroup() %>% arrange(NumRec)
cat("[Etape 2] Conflits TaxProv :", n_distinct(conflits_taxprov$NumRec), "\n")


# =====================================================================
# ETAPE 3 - NEUTRALISER LES PROVISOIRES CONFLICTUELLES
# =====================================================================
# On vide TaxProv/FamProv des NumRec a TaxProv conflictuel, mais on garde
# le NumRec dans le flux (il pourra etre sauve par redirection herbier).
numrec_conflit <- unique(conflits_taxprov$NumRec)
corr <- corr %>%
  mutate(
    TaxProv = if_else(NumRec %in% numrec_conflit, NA_character_, TaxProv),
    FamProv = if_else(NumRec %in% numrec_conflit, NA_character_, FamProv)
  )
cat("[Etape 3] Provisoires neutralisees :", length(numrec_conflit), "\n")


# =====================================================================
# ETAPE 4 - BOUCLE DE CONVERGENCE (NumRec -> NumRec_final)
# =====================================================================
# Correspondance NumRec -> cible (priorite Fer > Ste), conflits de cible ecartes
corresp <- DonSp %>%
  filter(!is.na(NumRec) & NumRec != "") %>%
  mutate(cible = case_when(
    !is.na(NRecFerConf) & NRecFerConf != "" ~ NRecFerConf,
    !is.na(NRecSteConf) & NRecSteConf != "" ~ NRecSteConf,
    TRUE ~ NA_character_)) %>%
  filter(!is.na(cible)) %>%
  distinct(NumRec, .keep_all = TRUE) %>%
  select(NumRec, cible)

# suivi : une colonne par passe
suivi_passes <- corr %>% transmute(NumRec, NumRec_initial = NumRec)
current <- corr$NumRec
max_iter <- 100
for (i in seq_len(max_iter)) {
  cible <- corresp$cible[match(current, corresp$NumRec)]
  nxt <- if_else(!is.na(cible), cible, current)
  changed <- !((is.na(current) & is.na(nxt)) | (!is.na(current) & !is.na(nxt) & current == nxt))
  suivi_passes[[sprintf("it%02d", i)]] <- if_else(changed, nxt, NA_character_)
  current <- nxt
  if (!any(changed, na.rm = TRUE)) { message(sprintf("Convergence apres %d passe(s)", i)); break }
  if (i == max_iter) warning("Convergence NON atteinte")
}
corr$NumRec_final <- current
suivi_passes$NumRec_final <- current

cat("[Etape 4] NumRec rediriges :", sum(corr$NumRec != corr$NumRec_final), "\n")


# =====================================================================
# ETAPE 5 - CROISER SIB PUIS SORATA (sur NumRec_final)
# =====================================================================
corr <- corr %>%
  left_join(SIB, by = c("NumRec_final" = "NUMERO_COLLECTEUR")) %>%
  left_join(SOR, by = c("NumRec_final" = "SOR_COLL"))

cat("[Etape 5] Noms SIB :", sum(!is.na(corr$SIB_GENRE)),
    "| Noms Sorata :", sum(!is.na(corr$SOR_GENRE)), "\n")


# =====================================================================
# ETAPE 6 - PROVISOIRES : source (NumRec initial) ET cible (NumRec_final)
# =====================================================================
corr <- corr %>%
  separate_wider_delim(TaxProv, " ", names = c("PROV_GENRE", "PROV_ESPECE"),
                       too_few = "align_start", too_many = "merge", cols_remove = FALSE) %>%
  rename(PROV_FAMILLE = FamProv)
prov_cible <- DonSp %>%
  filter(!is.na(NumRec) & NumRec != "") %>%
  distinct(NumRec, .keep_all = TRUE) %>%
  separate_wider_delim(TaxProv, " ", names = c("CIB_GENRE", "CIB_ESPECE"),
                       too_few = "align_start", too_many = "merge", cols_remove = FALSE) %>%
  transmute(NumRec_cible = NumRec, CIB_FAMILLE = FamProv, CIB_GENRE, CIB_ESPECE)
corr <- corr %>% left_join(prov_cible, by = c("NumRec_final" = "NumRec_cible"))
cat("[Etape 6] Provisoire source :", sum(!is.na(corr$PROV_GENRE)),
    "| provisoire cible :", sum(!is.na(corr$CIB_GENRE)), "\n")


# =====================================================================
# ETAPE 7 - CONSOLIDER + DIVERGENCES
# =====================================================================
corr <- corr %>%
  mutate(
    FAMILLE = coalesce(na_if(SIB_FAMILLE,""), na_if(SOR_FAMILLE,""), na_if(CIB_FAMILLE,""), na_if(PROV_FAMILLE,"")),
    GENRE   = coalesce(na_if(SIB_GENRE,""),   na_if(SOR_GENRE,""),   na_if(CIB_GENRE,""),   na_if(PROV_GENRE,"")),
    ESPECE  = coalesce(na_if(SIB_ESPECE,""),  na_if(SOR_ESPECE,""),  na_if(CIB_ESPECE,""),  na_if(PROV_ESPECE,"")),
    source_retenue = case_when(
      !is.na(SIB_GENRE)  ~ "SIB",
      !is.na(SOR_GENRE)  ~ "Sorata",
      !is.na(CIB_GENRE)  ~ "provisoire_cible",
      !is.na(PROV_GENRE) ~ "provisoire_source",
      TRUE ~ NA_character_)
  )

# determination herbier retenue (SIB puis Sorata) pour comparer a la provisoire
corr <- corr %>%
  mutate(
    herb_genre   = coalesce(na_if(SIB_GENRE, ""),   na_if(SOR_GENRE, "")),
    herb_famille = coalesce(na_if(SIB_FAMILLE, ""), na_if(SOR_FAMILLE, "")),
    divergence_genre = !is.na(herb_genre) & !is.na(PROV_GENRE) &
      str_to_lower(str_squish(herb_genre)) != str_to_lower(str_squish(PROV_GENRE)),
    divergence_famille = !is.na(herb_famille) & !is.na(PROV_FAMILLE) &
      str_to_upper(str_squish(herb_famille)) != str_to_upper(str_squish(PROV_FAMILLE))
  )

divergences_det <- corr %>%
  filter(divergence_genre | divergence_famille) %>%
  select(NumRec, NumRec_final, source_retenue,
         PROV_GENRE, herb_genre, divergence_genre,
         PROV_FAMILLE, herb_famille, divergence_famille)

cat("[Etape 7] Divergences genre :", sum(corr$divergence_genre, na.rm = TRUE),
    "| famille :", sum(corr$divergence_famille, na.rm = TRUE), "\n")

# ETAPE 7b - cibles divergentes (post-consolidation)
taxon_par_final <- corr %>%
  distinct(NumRec_final, GENRE, ESPECE) %>%
  mutate(taxon_resolu = str_squish(paste(GENRE, coalesce(ESPECE, "")))) %>%
  select(NumRec_final, taxon_resolu)
cibles_candidates <- DonSp %>%
  filter(!is.na(NumRec) & NumRec != "") %>%
  mutate(cible = case_when(
    !is.na(NRecFerConf) & NRecFerConf != "" ~ NRecFerConf,
    !is.na(NRecSteConf) & NRecSteConf != "" ~ NRecSteConf,
    TRUE ~ NA_character_)) %>%
  filter(!is.na(cible)) %>% distinct(NumRec, cible)
resoudre <- function(x, corresp, max_iter = 100) {
  for (i in seq_len(max_iter)) {
    c2 <- corresp$cible[match(x, corresp$NumRec)]
    nxt <- if_else(!is.na(c2), c2, x)
    if (all((is.na(x) & is.na(nxt)) | (x == nxt), na.rm = TRUE)) break
    x <- nxt
  }
  x
}
conflits_cibles <- cibles_candidates %>%
  group_by(NumRec) %>% filter(n() > 1) %>% ungroup() %>%
  mutate(cible_finale = resoudre(cible, corresp)) %>%
  left_join(taxon_par_final, by = c("cible_finale" = "NumRec_final")) %>%
  group_by(NumRec) %>%
  summarise(n_cibles = n(),
            n_taxons_distincts = n_distinct(taxon_resolu[!is.na(taxon_resolu) & taxon_resolu != ""]),
            taxons = paste(unique(taxon_resolu), collapse = " | "), .groups = "drop") %>%
  filter(n_taxons_distincts > 1)
cat("[Etape 7b] Cibles multiples -> taxons differents :", nrow(conflits_cibles), "\n")

# =====================================================================
# ETAPE 8a - NETTOYAGE SYNTAXIQUE (purement mecanique, sans exception codee)
# =====================================================================
# Casse, espaces, ponctuation, acronymes de familles. Rien de decisionnel :
# ce bloc est reexecutable sans risque et ne depend d'aucune inspection.
indet <- c("Ind", "Indet", "Indét.", "Indéterminé", "Indetermine", "Indeterminee", "Lichen", "Leguminosae", "Pteridophyta", "Bryophyta")
# comparaison insensible a la casse et aux espaces (les tabulations dans le
# vecteur empechaient la neutralisation de "Indetermine")
est_indet <- function(x) str_to_lower(str_squish(x)) %in% str_to_lower(c(indet, "indet"))
names(acr)[1:2] <- c("fam_complet", "fam_acr")

corr <- corr %>%
  # FAMILLE : casse + remplacement des acronymes
  mutate(FAMILLE = str_squish(str_to_upper(FAMILLE))) %>%
  left_join(acr %>% select(fam_complet, fam_acr), by = c("FAMILLE" = "fam_acr")) %>%
  mutate(FAMILLE = if_else(!is.na(fam_complet), fam_complet, FAMILLE),
         FAMILLE = if_else(est_indet(FAMILLE), NA_character_, FAMILLE)) %>%
  select(-fam_complet) %>%
  mutate(
    FAMILLE = str_to_upper(str_squish(FAMILLE)),
    GENRE   = str_to_title(str_squish(GENRE)),
    ESPECE  = str_to_lower(str_squish(ESPECE))
  ) %>%
  # GENRE : nettoyage syntaxique
  mutate(
    GENRE = str_replace_all(GENRE, "\\?", ""),
    GENRE = if_else(GENRE %in% c("Cf", "Cf."), str_extract(ESPECE, "^[^ ]+"), GENRE),
    ESPECE = if_else(
      !is.na(GENRE) & str_detect(ESPECE, regex(paste0("^", GENRE, "\\b\\.?\\s*"))),
      str_replace(ESPECE, regex(paste0("^", GENRE, "\\b\\.?\\s*")), ""), ESPECE),
    GENRE = str_to_title(GENRE),
    GENRE = if_else(est_indet(GENRE), NA_character_, GENRE),
    GENRE = str_replace(GENRE, "_.*$", ""),               # retire suffixe _xxx
    GENRE = if_else(str_detect(GENRE, "aceae"), NA_character_, GENRE)  # valeur = famille
  ) %>%
  # ESPECE : nettoyage syntaxique
  mutate(
    ESPECE = if_else(is.na(GENRE), NA_character_, ESPECE),
    ESPECE = str_remove(ESPECE, regex("^\\s*(?:cf|aff)\\b[[:punct:]]*\\s*", ignore_case = TRUE))
  ) %>%
  separate_wider_delim(ESPECE, " ", names = c("ESPECE", "reste"),
                       too_few = "align_start", too_many = "merge") %>%
  mutate(
    ESPECE = str_replace_all(ESPECE, "^[[:punct:]\\s]+|[[:punct:]\\s]+$", ""),
    ESPECE = if_else(str_detect(ESPECE, "sp_"), NA_character_, ESPECE),
    ESPECE = str_replace(ESPECE, "^sp$", ""),
    ESPECE = if_else(str_detect(ESPECE, "[0-9]"), NA_character_, ESPECE),
    ESPECE = na_if(ESPECE, "")
  )

cat("[Etape 8a] Apres nettoyage - Genres :", n_distinct(corr$GENRE, na.rm = TRUE),
    "| Especes :", n_distinct(corr$ESPECE, na.rm = TRUE), "\n")


# =====================================================================
# ETAPE 8b - CORRECTIONS EXTERNALISEES (fichier de regles editable)
# =====================================================================
# Les exceptions issues d'inspections visuelles vivent dans un .xlsx, pas
# dans le code. Onglets attendus :
#   - corrections_genre     : avant | apres | type | motif
#         type "neutraliser" -> GENRE devient NA
#         type "remplacer"   -> GENRE 'avant' devient 'apres'
#   - genres_courts_valides : colonne genre (exceptions a la regle <=3 lettres)
fichier_corr <- file.path(dir, "corrections_taxons.xlsx")
corrections_genre     <- read_excel(fichier_corr, sheet = "corrections_genre")
genres_courts_valides <- read_excel(fichier_corr, sheet = "genres_courts_valides")

# Regle systematique : genre <=3 lettres -> NA, SAUF exceptions listees
corr <- corr %>%
  mutate(GENRE = if_else(
    str_detect(GENRE, "^[A-Za-z]{0,3}$") & !(GENRE %in% genres_courts_valides$genre),
    NA_character_, GENRE))

# Corrections explicites (neutraliser / remplacer)
a_neutraliser <- corrections_genre %>% filter(type == "neutraliser") %>% pull(avant)
map_remplacer <- corrections_genre %>% filter(type == "remplacer") %>% select(avant, apres)

corr <- corr %>%
  mutate(GENRE = if_else(GENRE %in% a_neutraliser, NA_character_, GENRE)) %>%
  left_join(map_remplacer, by = c("GENRE" = "avant")) %>%
  mutate(GENRE = if_else(!is.na(apres), apres, GENRE)) %>%
  select(-apres)

cat("[Etape 8b] Apres corrections externes - Genres :", n_distinct(corr$GENRE, na.rm = TRUE), "\n")


# =====================================================================
# ETAPE 9 - CONSTRUIRE TAXON
# =====================================================================
# TAXON : nom determine a l'espece (binome), NA si indet.
# (TAXON_morpho est construit une seule fois en fin de pipeline, apres
#  stabilisation de GENRE/ESPECE/TAXON par les etapes de nettoyage.)
corr <- corr %>%
  mutate(ESPECE = str_squish(ESPECE),
         GENRE = str_squish(GENRE),
         FAMILLE = str_squish(FAMILLE),
    TAXON = if_else(!is.na(ESPECE), str_squish(paste(GENRE, ESPECE)), NA_character_))
cat("[Etape 9] Taxons determines :", n_distinct(corr$TAXON, na.rm = TRUE), "\n")


# =====================================================================
# ETAPE 12 - NETTOYAGE EXHAUSTIF DES 3 NIVEAUX (arbitrage Tropicos complet)
# =====================================================================
# Meme principe pour FAMILLE, GENRE, TAXON : (1) export au format Tropicos,
# (2) import du fichier arbitre, (3) controle des doublons, (4) remplacement
# + neutralisation des "indet". Les 3 niveaux sont traites independamment.
#   - lien GENRE -> ESPECE : maintenu (re-scission du TAXON corrige)
#   - lien FAMILLE -> GENRE : laisse libre (pas de verification de coherence)
# Les matrices d'analyse ne porteront pas sur la famille, mais on nettoie
# quand meme ce niveau pour la coherence de la base.

# --- Fonction utilitaire : applique un arbitrage a 1 niveau ---------------
# Ecrit l'export Tropicos, lit le fichier arbitre, controle les doublons,
# et renvoie le mapping (col_obs -> col_val) a appliquer.
preparer_arbitrage <- function(valeurs, fichier_export, fichier_arb,
                               col_obs, col_val) {
  # 1) export au format Tropicos
  tibble(SourceID = seq_along(valeurs), FullNameNoAuthors = valeurs) %>%
    write.table(fichier_export, sep = "\t", quote = FALSE,
                row.names = FALSE, fileEncoding = "UTF-8")
  # 2) import de l'arbitrage
  arb <- read.delim(fichier_arb, stringsAsFactors = FALSE, encoding = "UTF-8")
  # cles et valeurs nettoyees (une espace finale, ex. "Chionanthus ", rendait la regle inoperante)
  arb[[col_obs]] <- str_squish(arb[[col_obs]])
  arb[[col_val]] <- str_squish(arb[[col_val]])
  # 3) mapping obs != val, non vide
  map <- arb %>%
    filter(!is.na(.data[[col_val]]) & .data[[col_val]] != "" &
             .data[[col_obs]] != .data[[col_val]]) %>%
    distinct(.data[[col_obs]], .data[[col_val]])
  names(map) <- c(col_obs, col_val)
  # 4) re-export au format Tropicos pour considérer les changements
  tibble(SourceID = seq_along(valeurs), FullNameNoAuthors = valeurs) %>%
    write.table(fichier_export, sep = "\t", quote = FALSE,
                row.names = FALSE, fileEncoding = "UTF-8")
  # 5) controle doublons : une valeur observee -> plusieurs formes valides
  conflits <- map %>% group_by(.data[[col_obs]]) %>%
    filter(n_distinct(.data[[col_val]]) > 1) %>% ungroup()
  if (nrow(conflits) > 0) {
    warning("Doublons d'arbitrage (", col_obs, ") : ",
            paste(unique(conflits[[col_obs]]), collapse = ", "))
    print(conflits)
  }
  map
}

# --- Application d'un arbitrage jusqu'a convergence -----------------------
# Les regles peuvent s'enchainer (A -> B, puis B -> C) : un seul passage
# laissait le resultat dependre de la forme d'entree. On reapplique la table
# tant qu'une valeur change ; un cycle (A -> B -> A) est signale.
appliquer_arbitrage <- function(x, map, max_iter = 20) {
  obs <- map[[1]]; val <- map[[2]]
  for (i in seq_len(max_iter)) {
    v   <- val[match(x, obs)]
    nxt <- if_else(!is.na(v), v, x)
    if (identical(nxt, x)) return(x)
    x <- nxt
  }
  warning("Arbitrage ", names(map)[1], " : pas de convergence apres ", max_iter, " passes (cycle ?)")
  x
}

# --- 12a. FAMILLE --------------------------------------------------------
map_famille <- preparer_arbitrage(
  valeurs        = corr %>% distinct(FAMILLE) %>% filter(!is.na(FAMILLE)) %>% pull(FAMILLE),
  fichier_export = file.path(dir, "tropicos_famille_all.txt"),
  fichier_arb    = file.path(dir, "tropicos_famille_all_arbitrage_complete.txt"),
  col_obs = "FAMILLE", col_val = "famille_valide")

corr <- corr %>%
  mutate(
    FAMILLE = appliquer_arbitrage(FAMILLE, map_famille),
    FAMILLE = if_else(est_indet(FAMILLE), NA_character_, FAMILLE)
  )

cat("[Etape 12a] Familles corrigees :", nrow(map_famille),
    "| Familles distinctes apres :", n_distinct(corr$FAMILLE, na.rm = TRUE), "\n")

# --- 12b. GENRE ----------------------------------------------------------
map_genre2 <- preparer_arbitrage(
  valeurs        = corr %>% distinct(GENRE) %>% filter(!is.na(GENRE)) %>% pull(GENRE),
  fichier_export = file.path(dir, "tropicos_genre_all.txt"),
  fichier_arb    = file.path(dir, "tropicos_genre_all_arbitrage_complete.txt"),
  col_obs = "GENRE", col_val = "genre_valide")

corr <- corr %>%
  mutate(
    GENRE = appliquer_arbitrage(GENRE, map_genre2),
    GENRE = if_else(est_indet(GENRE), NA_character_, GENRE)
  )

# reconstruction de TAXON (depend du GENRE) avant le nettoyage au niveau taxon
corr <- corr %>%
  mutate(TAXON = if_else(!is.na(ESPECE) & !is.na(GENRE),
                         str_squish(paste(GENRE, ESPECE)), NA_character_))

cat("[Etape 12b] Genres corriges :", nrow(map_genre2),
    "| Genres distincts apres :", n_distinct(corr$GENRE, na.rm = TRUE), "\n")

# --- 12c. TAXON (espece) -------------------------------------------------
map_taxon <- preparer_arbitrage(
  valeurs        = corr %>% distinct(TAXON) %>% filter(!is.na(TAXON)) %>% pull(TAXON),
  fichier_export = file.path(dir, "tropicos_taxon_all.txt"),
  fichier_arb    = file.path(dir, "tropicos_taxon_all_arbitrage_complete.txt"),
  col_obs = "TAXON", col_val = "taxon_valide")

corr <- corr %>%
  mutate(
    TAXON = appliquer_arbitrage(TAXON, map_taxon),
    TAXON = if_else(est_indet(TAXON), NA_character_, TAXON)
  )

# re-scission GENRE / ESPECE depuis le TAXON corrige, UNIQUEMENT la ou TAXON
# existe (ne pas ecraser les determinations au genre seul, dont TAXON est NA)
corr <- corr %>%
  mutate(
    GENRE  = if_else(!is.na(TAXON), str_extract(TAXON, "^[^ ]+"), GENRE),
    ESPECE = if_else(!is.na(TAXON) & str_detect(TAXON, " "),
                     str_squish(str_remove(TAXON, "^[^ ]+\\s")), ESPECE)
  )

cat("[Etape 12c] Taxons corriges :", nrow(map_taxon),
    "| Taxons determines apres :", n_distinct(corr$TAXON, na.rm = TRUE),
    "| Genres distincts apres :", n_distinct(corr$GENRE, na.rm = TRUE), "\n")

# --- 12d. FAMILLE --------------------------------------------------------
# dernière vérification + complément avec World Flora pour le lien genre - famille
# Referentiel genre -> famille : WFO backbone (classification.csv de _DwC_backbone_R.zip)
wfo <- read.delim(file.path(dir, "classification.csv"), sep = "\t", quote = "",
                  stringsAsFactors = FALSE, encoding = "UTF-8")
ref_gf <- wfo %>%
  filter(tolower(taxonRank) == "genus", tolower(taxonomicStatus) == "accepted",
         genus != "", family != "") %>%
  distinct(GENRE = genus, FAMILLE_ref = family) |> 
  mutate(FAMILLE_ref=toupper(FAMILLE_ref))

# Un genre ne doit pointer qu'une famille (homonymes bryophytes / angiospermes)
amb <- ref_gf %>% add_count(GENRE) %>% filter(n > 1)
if (nrow(amb) > 0) { warning("Genres ambigus dans le referentiel : ", nrow(amb)); print(amb) }

diag_gf <- corr %>%
  distinct(GENRE, FAMILLE) %>% filter(!is.na(GENRE)) %>%
  left_join(ref_gf, by = "GENRE") %>%
  mutate(statut = case_when(
    is.na(FAMILLE_ref)     ~ "genre absent du referentiel",
    is.na(FAMILLE)         ~ "famille a reconstituer",
    FAMILLE == FAMILLE_ref ~ "coherent",
    TRUE                   ~ "discordance"))
print(count(diag_gf, statut))
print(diag_gf %>% filter(statut == "discordance") %>% arrange(FAMILLE))

map_famille_manuelle <- preparer_arbitrage(
  valeurs        = diag_gf %>% filter(statut == "genre absent du referentiel") %>% pull(GENRE),
  fichier_export = file.path(dir, "genre_absent_referentiel.txt"),
  fichier_arb    = file.path(dir, "genre_absent_referentiel_arbitrage_complete.txt"),
  col_obs = "GENRE", col_val = "famille_manuelle")

corr <- corr %>%
  left_join(map_famille_manuelle, by = "GENRE") %>%
  mutate(FAMILLE = if_else(!is.na(famille_manuelle), famille_manuelle, FAMILLE)) %>%
  left_join(ref_gf, by = "GENRE") %>%
  mutate(FAMILLE = if_else(!is.na(FAMILLE_ref), FAMILLE_ref, FAMILLE),
         FAMILLE = toupper(FAMILLE)) %>%
  select(-famille_manuelle, -FAMILLE_ref)

# =====================================================================
# CONSTRUCTION FINALE DE TAXON_morpho (colonne de sortie)
# =====================================================================
# Morphospecies pour les non-determines a l'espece. 1 morpho par echantillon
# -> gonfle la richesse : reserver aux mesures de diversite, pas aux
# analyses de communaute (utiliser TAXON pour ces dernieres).
corr <- corr %>%
  mutate(TAXON_morpho = if_else(is.na(TAXON) & !is.na(GENRE),
                                paste0(GENRE, " sp_", NumRec_final), TAXON))

# =====================================================================
# EXPORT
# =====================================================================
table_correspondance <- corr %>%
  select(NumRec, NumRec_final, FAMILLE, GENRE, ESPECE, TAXON, TAXON_morpho, source_retenue)

setwd(dir)
write_xlsx(list(
  correspondance   = table_correspondance,
  divergences_det  = divergences_det,
  conflits_taxprov = conflits_taxprov,
  conflits_cibles  = conflits_cibles,
  suivi_passes     = suivi_passes
), "Correspondance_NumRec_Taxon.xlsx")


# --- Table finale de correspondance : NumRec -> taxon, pour croisement avec DonRel ---
table_finale <- corr %>%
  select(NumRec, FAMILLE, GENRE, TAXON, TAXON_morpho)

write.table(table_finale, file.path(dir_export, "correspondance_NumRec_taxon.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")