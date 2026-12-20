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
## Membres du groupe et contributions (Groupe 21)
- **ABDOURAHMAN Djabir (20241054)** : Programmation et validation de `poisson1d` (tests affine, quadratique et transfert), tracé de la convergence spatiale en log-log (Figure 1), rédaction de la partie Poisson et relecture du rapport PDF.
- **BOUDA Abdoul Halim Anass (20240154)** : Programmation de `chaleurFTCS` (mise à jour à tableaux séparés), analyse de stabilité ('r_cible = 0.4 vs '0.6', Figures 2 et 3), exportation des fichiers CSV, création du dépôt GitHub et rédaction du `README.md`.
- **DIALLO Abdallah Alwawi (20240163)** : Programmation de `ondes1d` (initialisation avec facteur '1/2' et récurrence centrée), étude de convergence, transfert de d'Alembert ($t \le 0{,}28$) et contre-exemple CFL (Figures 4 à 6), et rédaction de la conclusion.

## Vérifications indépendantes et aide reçue
Ce travail s'appuie sur le squelette et les codes de références du CM03 (Dr Babacar LEYE), ainsi sur une aide assistance par IA pour la structurations des scripts Scilab. Tous les résultats ont été exécutés et vérifiés dans Scilab 2025.1.0 :
- Calculs à la main sur `N = 4` pour Poisson (`[0; 0.4375; 0.75; 0.9375; 1]`), FTCS (`0.0010625...`  d'erreur maximale à `N=20, T=0.1, r_cible=0.4`) et Ondes (`0.8125483` au centre pour `N=4, T=0.2, nu_cible=0.8`).
- Vérification de l'erreur sur le test affine (`4.441D-16`), du transfert Poisson (`0.0082654`), des ordres de convergence proches de `2` et des contre-exemples instables (`r_cible = 0.6` et `nu_cible = 1.1`).
