# MN2 - TP 03 : Différences finies 1D (Poisson, Chaleur et Ondes) — Groupe 21

## Environnement et exécution
- **Logiciel** : Scilab 2025.1.0
- **Commande de relance** (après avoir défini le dossier comme répertoire courant) :
  `exec("TP_03_Differences_finies_depart.sce", -1);`

## Contenu du dépôt
- `TP_03_Differences_finies_depart.sce` : code complété (`poisson1d`, `chaleurFTCS`, `ondes1d`) et scripts de tests et de tracés.
- `poisson_convergence.csv`, `ondes_convergence.csv`, `ondes_transfert_Q13.csv` : tableaux numériques exportés.
- `fig1_poisson_convergence.png` à `fig6_ondes_stabilite.png` : les 6 figures du TP.

## Membres du groupe et contributions (Groupe 21)
- **ABDOURAHMAN Djabir (20241054)** : Programmation et tests de `poisson1d` (Q1–Q4), vérification du module Ondes et mise en forme du dépôt.
- **BOUDA Abdoul Halim Anass (20240154)** : Programmation et tests de `chaleurFTCS` (Q5–Q9), export des tableaux CSV et analyse de stabilité.
- **DIALLO Abdallah Alwawi (20240163)** : Programmation et tests de `ondes1d` (Q11–Q14), vérification des calculs à la main et rédaction de la conclusion.

## Vérifications indépendantes
Tous les résultats ont été exécutés et vérifiés dans Scilab 2025.1.0 :
- Calculs à la main sur `N = 4` pour Poisson (`[0; 0.4375; 0.75; 0.9375; 1]`), FTCS (`0.765685...` et `0.36`) et Ondes (`0.8125483`).
- Vérification de l'erreur sur le test affine (`4.441D-16`), du transfert Poisson (`0.0082654`), des ordres de convergence proches de `2` et des contre-exemples instables (`r_cible = 0.6` et `nu_cible = 1.1`).