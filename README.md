# TM_typo_Nmada

Code R du mémoire de master **« Typologie floristique et structurale des forêts du nord de Madagascar »**
(Université de Neuchâtel / Université de Lausanne / Conservatoire et Jardin botaniques de Genève, projet IFFP, 2026).

- Auteur : Hildebrand Simon
- Direction : L. Nusbaumer (CJBG / UNIGE), A. Guisan (UNIL), A.Havinga (CJBG / UNIGE)
- DOI (archive Zenodo) : https://doi.org/10.5281/zenodo.25297624
- 
Les analyses reposent sur 327 relevés linéaires (protocole de Chatelain, 1996) réalisés dans les massifs forestiers du nord de Madagascar.
Le mémoire décrit la méthode en détail ; ce dépôt fournit le code
qui produit tous les résultats, figures et tableaux.

## Organisation

```
scripts/
  01_preparation/          mise en forme et compilation des données brutes (documentation)
    massifs/               un script par massif ou mission : format commun à trois onglets
    compilation_nettoyage.R  empile les fichiers des massifs et signale les anomalies
    Croisement_taxons.R      détermination taxonomique (bases du CJBG, Tropicos)
    Export_matrices.R        matrices sites × taxons, table de contacts, variables environnementales
  02_analyses/
    TM_script_complet.R    toutes les analyses du mémoire (O1 et O2), figures et tableaux
fonctions/                 fonctions de Borcard, Gillet & Legendre (2018) utilisées par le script d'analyse
donnees/                   données publiées (voir ci-dessous)
```

### Ordre d'exécution

1. `scripts/01_preparation/massifs/*.R` (pour Marojejy : `Conversion_fichiers.R` avant `Marojejy_compil.R`)
2. `scripts/01_preparation/compilation_nettoyage.R`
3. `scripts/01_preparation/Croisement_taxons.R`
4. `scripts/01_preparation/Export_matrices.R`
5. `scripts/02_analyses/TM_script_complet.R`

Les scripts de préparation (étapes 1 à 4) nécessitent les fichiers de terrain bruts et les bases de
données du CJBG, qui ne sont pas publiés : ils sont fournis pour documenter la chaîne de traitement.

## Données

| Fichier | Contenu | Publié |
|---|---|---|
| `donnees/env.csv` | variables climatiques (CHELSA V2.1), topographiques (Geomorpho90m) et géologiques par relevé | oui |
| `donnees/meta_releves.csv` | métadonnées des relevés (massif, année, coordonnées, taux de résolution taxonomique) | oui |
| `donnees/taxons_typologieG_MS/TypeVeg_genres.csv` | genres caractéristiques des types de végétation de Gautier et al. et Moat & Smith (2007) | oui |
| `gen.csv` | matrice relevés × genres | non |
| `contacts_bruts.csv` | contacts végétation–jalon (hauteurs) par relevé | non |

Les données de relevés (`gen.csv`, `contacts_bruts.csv`) ne sont pas diffusées ici. 
Placées dans `donnees/`, elles permettent d'exécuter `TM_script_complet.R` en entier.

## Exécution

Ouvrir `scripts/02_analyses/TM_script_complet.R` dans RStudio et l'exécuter. Le script trouve
automatiquement la racine du dépôt (dossier contenant `donnees/`). Les figures sont exportées en PNG
(600 dpi) dans `figures/`, créé à la racine.

Paquets R : ade4, car, cluster, DHARMa, dplyr, fpc, FSA, ggplot2, ggrepel, indicspecies, mclust, mgcv,
multcompView, patchwork, tibble, tidyr, vegan (et rstudioapi, facultatif). Les versions utilisées sont
affichées par `sessionInfo()` à la fin du script.

## Licence

Code : licence MIT (voir `LICENSE`). Les fonctions du dossier `fonctions/` (F. Gillet, D. Borcard &
P. Legendre) restent sous licence GPL-2, comme indiqué dans leur en-tête.

## Référence méthodologique

Borcard, D., Gillet, F. & Legendre, P. (2018). *Numerical Ecology with R* (2nd ed.). Springer.
