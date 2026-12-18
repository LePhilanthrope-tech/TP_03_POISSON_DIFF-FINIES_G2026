# TP_03_POISSON_DIFF-FINIES_G2026TP 03 — Différences finies en 1D (FTCS Poisson, Chaleur, Ondes 1D)
Institut 2iE — Méthodes numériques 2 (S4 — 2026-2027)
Enseignant : Dr Babacar LEYE
Dépôt GitHub : https://github.com/LePhilanthrope-tech/TP_03_POISSON_DIFF-FINIES_G2026.git
Commit final : a86a922

Contenu du dépôt
TP03_fonctions_etudiant.sci: implémentation complète des fonctions poisson1d, chaleurFTCSet ondes1d.
TP03_execution_etudiant.sce: script de tests indépendants, transferts (Q2 et Q13), exports CSV et génération des 6 figures.
resultats_TP03/: fichiers .csvdes résultats numériques (profils, convergences, historiques de stabilité).
figures/: les 6 chiffres explicitent légendées du TP (convergence Poisson, normes FTCS, profils de convergence et mode des ondes, impulsion compacte, diagnostic CFL).
rapport_TP03_differences_finies.tex/ .pdf: rapport complet incluant les tableaux, analyses et la conclusion (
≤
1
page).
Environnement et commande de relance
Logiciel testé : Scilab 2025.1.0 et Scilab 2024.0.0 (mêmes erreurs et ordres obtenus).
Exécution : placer TP03_fonctions_etudiant.sci, TP03_execution_etudiant.sceet les fichiers de transfert dans un même dossier, choisir ce dossier comme répertoire courant dans Scilab, puis lancer :
GRAPHIQUES=%t;
exec("TP03_execution_etudiant.sce", -1);
(Utiliser GRAPHIQUES=%fen mode sans interface graphique.)
Membres du groupe et contributions
Conformément aux consignes du TP 03, le groupe a fonctionné avec une rotation des responsabilités entre programmation, vérification numérique et analyse critique :

BAYALA Grace Deinyini Orlane ( 20230225, GitHub : bayalaorlane-sudo) : complétion des fonctions Scilab ( poisson1d, chaleurFTCS, ondes1d), vérification de l'assemblage des conditions de Dirichlet, mise en œuvre du transfert Q2 ($u_*(x) = 1 + 2x + \sin(2\pi x)$) et du transfert Q13 (décentrée en
x
0
=
0
,
4
).
DAMIBA Yemboini Ismaël ( 20220384, GitHub : LePhilanthrophe-tech) : contrôle des calculs à la main, audit des tableaux de convergence (
E
infini
,
E
2
,
h
,
p
N
,
ρ
infini
), distinction stricte entre erreur de discrétisation et résidu algébrique, et rédaction de la conclusion argumentée.
YOUMBI TABUE Miguel Jonathan ( 20240142, GitHub : youmbimigueljo-rgb) : structuration des exports .csv, légende et cohérence des six chiffres (convergence, profils et contre-exemples d'instabilité), préparation du dépôt GitHub et du README.md.
Déclaration d'aide extérieure et vérifications indépendantes
Des outils d'intelligence artificielle (Claude, Anthropic et Gemini) ont été utilisés pour structurer les scripts Scilab à partir du squelette de départ, vérifier le format des fichiers .csvet mettre en forme le rapport et ce README.md.

Vérifications effectuées par le groupe :

Calculs à la main du système
3
f
o
je
s
3
de Poisson (
N
=
4
), du premier pas FTCS (
U
2
1
≃
0,765
685425
), du deuxième pas pour l'impulsion
(
0
,
0
,
1
,
0
,
0
)
(
0
,
36
) et du premier pas des ondes (
U
2
1
≃
0,812
54834
).
Contrôle de cohérence des tableaux de convergence ( tp03_poisson_convergence.csv, FTCS_stable.csv, FTCS_instable.csv).
Justification analytique de la borne temporelle
T
max
=
0
,
28
pour le transfert Q13 (impulsion décentrée en
x
0
=
0
,
4
).
