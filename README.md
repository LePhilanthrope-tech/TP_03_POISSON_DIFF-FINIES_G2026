# TP 03 — Différences finies en 1D (Poisson, Chaleur FTCS, Ondes 1D)

**Institut 2iE — Méthodes numériques 2 (S4 — 2026-2027)**  
**Enseignant :** Dr Babacar LEYE  
**Dépôt GitHub :** [https://github.com/LePhilanthrophe-tech/TP_03_POISSON_DIFF-FINIES_G2026.git](https://github.com/LePhilanthrophe-tech/TP_03_POISSON_DIFF-FINIES_G2026.git)  
**Commit final :** `a86a922`

---

## Contenu du dépôt
- `TP03_fonctions_etudiant.sci` : implémentation des fonctions `poisson1d`, `chaleurFTCS` et `ondes1d`.
- `TP03_execution_etudiant.sce` : script de tests indépendants, transferts (Q2 et Q13), exports CSV et génération des 6 figures.
- `resultats_TP03/` : fichiers `.csv` des résultats numériques (`tp03_poisson_convergence.csv`, `poisson_profil.csv`, `FTCS_stable.csv`, `FTCS_instable.csv` et historiques de convergence/stabilité).
- `figures/` : les 6 figures légendées (`fig1_poisson_convergence.png`, `fig2_chaleur_normes.png`, `fig3_chaleur_profils.png`, `fig4_ondes_convergence_mode.png`, `fig5_ondes_impulsion.png`, `fig6_ondes_cfl.png`).
- `rapport_TP03_differences_finies.tex` / `.pdf` : rapport complet incluant les tableaux, analyses et la conclusion ($\le 1$ page).

## Environnement et commande de relance
- **Logiciels testés :** Scilab 2025.1.0 et Scilab 2024.0.0 (mêmes erreurs, ordres et résidus observés).
- **Exécution :** placer `TP03_fonctions_etudiant.sci`, `TP03_execution_etudiant.sce` et les scripts de transfert dans un même dossier, le définir comme répertoire courant dans Scilab, puis exécuter :
  ```scilab
  GRAPHIQUES=%t;
  exec("TP03_execution_etudiant.sce", -1);
  ```
  *(Utiliser `GRAPHIQUES=%f` en mode sans interface graphique.)*

## Membres du groupe et contributions
Conformément à la rotation demandée par le TP 03 entre programmation, vérification numérique et analyse critique :

- **BAYALA Grace Deinyini Orlane** (`20230225`, GitHub : `bayalaorlane-sudo`) : implémentation Scilab (`TP03_fonctions_etudiant.sci`, `TP03_execution_etudiant.sce`), vérification de l'assemblage des conditions de Dirichlet, tests indépendants et scripts des transferts Q2 ($u_*(x) = 1 + 2x + \sin(2\pi x)$) et Q13 (impulsion décentrée en $x_0 = 0{,}4$).
- **DAMIBA Yemboini Ismaël** (`20220384`, GitHub : `LePhilanthrophe-tech`) : contrôle des calculs à la main, audit des tableaux de convergence ($E_\infty$, $E_{2,h}$, $p_N$, $\rho_\infty$), distinction erreur de discrétisation / résidu algébrique et rédaction de la conclusion ($\le 1$ page).
- **YOUMBI TABUE Miguel Jonathan** (`20240142`, GitHub : `youmbimigueljo-rgb`) : structuration des exports `.csv`, légendage et cohérence des 6 figures, analyse des contre-exemples FTCS ($r > 0{,}5$) et CFL ($\nu > 1$), organisation du dépôt GitHub et mise à jour du `README.md`.

## Déclaration d'aide extérieure et vérifications indépendantes
Des outils d'intelligence artificielle (Claude, Anthropic et Gemini) ont été utilisés pour structurer les scripts Scilab, vérifier le format des exports `.csv` et mettre en forme le rapport et ce `README.md`.

**Vérifications indépendantes effectuées par le groupe :**
- Calculs à la main du système $3\times 3$ de Poisson ($N=4$), du premier pas FTCS ($U_2^1 \simeq 0{,}765685425$), du deuxième pas pour l'impulsion $(0,0,1,0,0)$ ($0{,}36$) et du premier pas des ondes ($U_2^1 \simeq 0{,}81254834$).
- Contrôle de cohérence des tableaux de convergence et des historiques de stabilité.
- Justification analytique de la borne temporelle $T_{\max} = 0{,}28$ pour le transfert Q13 (impulsion centrée en $x_0 = 0{,}4$).
