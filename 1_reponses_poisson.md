# TP 03, partie 1 : Poisson (Q1 à Q4)

## Q1 : cas N = 4, f = 2, α = 0, β = 1
h = 1/4, donc h² = 1/16 et h²f = 1/8. Le système après multiplication par h² est :

    [ 2 -1  0 ] [U1]   [1/8]
    [-1  2 -1 ] [U2] = [1/8]
    [ 0 -1  2 ] [U3]   [1/8 + β = 9/8]

Le vecteur (7/16, 3/4, 15/16) le vérifie, par exemple −7/16 + 2·(3/4) − 15/16 = 1/8. La solution exacte est u(x) = 2x − x², car −u'' = 2, u(0) = 0 et u(1) = 1. Ses valeurs aux nœuds x = 1/4, 1/2, 3/4 sont 7/16, 3/4 et 15/16.

## Q2 : assemblage et tests (N = 4, 10, 20)
Erreurs maximales : au plus 8,9·10⁻¹⁶ (affine) et 3,3·10⁻¹⁶ (quadratique), donc inférieures à 10⁻¹⁰. Les tailles (N+1, 1) et les valeurs aux bords sont vérifiées.

Diagnostic : la version fautive `b(1)=alpha` donne une erreur de 1,25·10⁻¹ (N = 4), 2,0·10⁻² (N = 10) et 5,0·10⁻³ (N = 20) au test quadratique. Elle passe pourtant le test affine, car f = 0 : le test affine seul ne détecte pas ce bogue.

Transfert : u⋆ = 1 + 2x + sin(2πx) donne −u⋆'' = 4π² sin(2πx), u⋆(0) = 1 et u⋆(1) = 3. L'erreur n'est pas nulle (8,27·10⁻³, 2,06·10⁻³, 5,14·10⁻⁴ pour N = 20, 40, 80), car la dérivée seconde centrée n'est exacte que pour les polynômes de degré ≤ 3. Pour sin(2πx), le défaut vaut environ h²u⁗/12 ≠ 0. Les rapports d'erreurs sont 4,015 et 4,004.

## Q3 : tableau
| N | h | E∞ | E2,h | pN | ρ∞ |
|---|---|----|------|----|----|
| 20 | 0,05 | 2,0587e-3 | 1,4557e-3 | 2,0013 | 9,99e-14 |
| 40 | 0,025 | 5,1420e-4 | 3,6359e-4 | 2,0003 | 2,78e-13 |
| 80 | 0,0125 | 1,2852e-4 | 9,0878e-5 | – | 1,85e-12 |

Prévision : E∞(40) ≈ E∞(20)/4 = 5,147e-4 ; mesure 5,142e-4. Ces valeurs concordent avec le contrôle indépendant de l'énoncé (E∞ ≈ 2,06e-3 pour N = 20).

## Q4 : réponses
- **Pente 2 :** sur la figure en échelles logarithmiques, les points sont alignés sur la droite de pente 2 : E ≈ C·h².
- **Résidu et erreur :** le résidu A_hU − F mesure la qualité de la résolution du système assemblé et est de l'ordre de 10⁻¹³. L'erreur de discrétisation (≈ 2·10⁻³ pour N = 20) mesure l'écart entre la solution du système et la solution continue. Un système peut être très bien résolu alors qu'il représente mal le problème (mauvais bord, maillage grossier).
- **Test quadratique :** la dérivée seconde centrée est exacte pour un polynôme de degré ≤ 3, donc l'erreur est nulle aux arrondis près, quel que soit h. Elle ne permet donc pas d'observer l'ordre 2, et il faut une solution non polynomiale comme sin(πx).
