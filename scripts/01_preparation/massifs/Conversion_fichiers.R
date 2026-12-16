# conversion des relevés de Marojejy du format BIFF5(MacOs 1990) en .xls
# À lancer avant Marojejy_compil.R (nécessite LibreOffice).
# Entrée : fichiers BIFF5 de ce dossier ; sortie : ce dossier/converted_xlsx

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

convertir_biff5 <- function(dossier_src, dossier_out = file.path(dossier_src, "converted_xlsx")) {
  dir.create(dossier_out, showWarnings = FALSE)
  fichiers <- list.files(dossier_src, full.names = TRUE)
  fichiers <- fichiers[file.info(fichiers)$isdir == FALSE]
  
  # localiser soffice.exe
  soffice <- if (.Platform$OS.type == "windows") {
    candidats <- c(
      "C:/Program Files/LibreOffice/program/soffice.exe",
      "C:/Program Files (x86)/LibreOffice/program/soffice.exe"
    )
    trouve <- candidats[file.exists(candidats)]
    if (length(trouve) == 0)
      stop("soffice.exe introuvable. Vérifie le chemin d'installation de LibreOffice.")
    trouve[1]
  } else "libreoffice"
  message("Exécutable : ", soffice)
  
  tmp <- tempdir()
  for (f in fichiers) {
    sig <- readBin(f, "raw", 4)
    if (!identical(sig, as.raw(c(0xd0, 0xcf, 0x11, 0xe0)))) {
      message("ignoré (pas OLE2) : ", basename(f)); next
    }
    tmp_xls <- file.path(tmp, paste0(basename(f), ".xls"))
    file.copy(f, tmp_xls, overwrite = TRUE)
    message("conversion : ", basename(f))
    
    res <- system2(soffice,
                   c("--headless", "--calc",
                     "--convert-to", shQuote("xlsx:Calc MS Excel 2007 XML"),
                     "--outdir", shQuote(dossier_out), shQuote(tmp_xls)),
                   stdout = TRUE, stderr = TRUE)  # capturer la sortie
    
    attendu <- file.path(dossier_out, paste0(basename(f), ".xlsx"))
    if (!file.exists(attendu)) {
      message("  ÉCHEC — message LibreOffice :")
      message("  ", paste(res, collapse = "\n  "))
    }
  }
  message("Terminé. Fichiers dans : ", dossier_out)
}

 convertir_biff5(file.path(dir_racine, "00.1_donnees_initiales/05_Marojejy"))