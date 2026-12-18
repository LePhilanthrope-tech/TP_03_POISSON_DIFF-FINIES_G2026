// TP03 S4 -- Fonctions completes de l'etudiant (sans TODO)
// Institut 2iE - Methodes numeriques 2 - 2026-2027
// Ne pas charger simultanement avec CM03_fonctions_Scilab.sci (memes noms).

function [x, U, rho] = poisson1d(N, f, alpha, beta)
    if size(N, "*") <> 1 | ~isreal(N) | N < 3 | N <> floor(N) | isnan(N) | isinf(N) then
        error("N doit etre un entier fini >= 3");
    end
    if size(alpha, "*") <> 1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then
        error("alpha doit etre reel fini");
    end
    if size(beta, "*") <> 1 | ~isreal(beta) | isnan(beta) | isinf(beta) then
        error("beta doit etre reel fini");
    end
    h = 1 / N;
    x = (0:N)' * h;
    n = N - 1;
    // Matrice A = tridiag(-1, 2, -1) sans facteur 1/h^2 (A_h = A / h^2)
    A = diag(2 * ones(n, 1)) - diag(ones(n - 1, 1), 1) - diag(ones(n - 1, 1), -1);
    fx = f(x(2:N));
    if or(size(fx) <> [n 1]) | ~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then
        error("f doit renvoyer un vecteur colonne reel fini de N-1 valeurs");
    end
    b = h^2 * fx;
    b(1) = b(1) + alpha;
    b($) = b($) + beta;
    Uint = A \ b;
    U = [alpha; Uint; beta];
    rho = norm((A * Uint - b) / h^2, %inf);
endfunction

function [x, U, r, histoire, dt] = chaleurFTCS(N, T, rcible, epsilon)
    if size(N, "*") <> 1 | ~isreal(N) | N < 3 | N <> floor(N) | isnan(N) | isinf(N) then
        error("N doit etre un entier fini >= 3");
    end
    if size(T, "*") <> 1 | ~isreal(T) | T <= 0 | isnan(T) | isinf(T) then
        error("T doit etre fini et strictement positif");
    end
    if size(rcible, "*") <> 1 | ~isreal(rcible) | rcible <= 0 | isnan(rcible) | isinf(rcible) then
        error("rcible doit etre fini et strictement positif");
    end
    if size(epsilon, "*") <> 1 | ~isreal(epsilon) | isnan(epsilon) | isinf(epsilon) then
        error("epsilon doit etre un scalaire fini");
    end
    h = 1 / N;
    x = (0:N)' * h;
    m = ceil(T / (rcible * h^2));
    dt = T / m;
    r = dt / h^2;
    U = sin(%pi * x) + epsilon * sin((N - 1) * %pi * x);
    U(1) = 0;
    U($) = 0;
    histoire = zeros(m + 1, 2);
    histoire(1, :) = [0, norm(U, %inf)];
    for j = 1:m
        // Mise a jour simultanee des N-1 valeurs interieures
        Unouveau = U;
        Unouveau(2:N) = U(2:N) + r * (U(1:N - 1) - 2 * U(2:N) + U(3:N + 1));
        Unouveau(1) = 0;
        Unouveau($) = 0;
        U = Unouveau;
        histoire(j + 1, :) = [j * dt, norm(U, %inf)];
    end
endfunction

function [x, U, nu, H, dt, W] = ondes1d(N, T, nucible, g)
    // Q11-Q14 : c=1, vitesse initiale nulle, bords fixes.
    if size(N, "*") <> 1 | ~isreal(N) | isnan(N) | isinf(N) | N < 3 | N <> floor(N) then
        error("N entier fini >= 3 requis");
    end
    if size(T, "*") <> 1 | ~isreal(T) | isnan(T) | isinf(T) | T <= 0 then
        error("T reel fini positif requis");
    end
    if size(nucible, "*") <> 1 | ~isreal(nucible) | isnan(nucible) | isinf(nucible) | nucible <= 0 then
        error("Courant cible reel fini positif requis");
    end
    h = 1 / N;
    x = (0:N)' * h;
    m = ceil(T / (nucible * h));
    dt = T / m;
    nu = dt / h;
    U0 = g(x);
    if or(size(U0) <> [N + 1, 1]) | ~isreal(U0) | or(isnan(U0)) | or(isinf(U0)) then
        error("g doit renvoyer N+1 valeurs reelles finies en colonne");
    end
    if max(abs(U0([1, $]))) > 1d-12 then
        error("g doit respecter les deux bords nuls");
    end
    U0(1) = 0;
    U0($) = 0;
    W = zeros(N + 1, m + 1);
    W(:, 1) = U0;
    H = zeros(m + 1, 2);
    H(1, :) = [0, norm(U0, %inf)];
    // Premier pas de Taylor avec facteur 1/2 (vitesse initiale v = 0)
    U = U0;
    U(2:N) = U0(2:N) + 0.5 * nu^2 * (U0(1:N - 1) - 2 * U0(2:N) + U0(3:N + 1));
    W(:, 2) = U;
    H(2, :) = [dt, norm(U, %inf)];
    ancien = U0;
    for j = 2:m
        // Recurrence centree a 3 niveaux avec tableaux distincts
        suivant = 2 * U - ancien;
        suivant(2:N) = suivant(2:N) + nu^2 * (U(1:N - 1) - 2 * U(2:N) + U(3:N + 1));
        suivant(1) = 0;
        suivant($) = 0;
        ancien = U;
        U = suivant;
        W(:, j + 1) = U;
        H(j + 1, :) = [j * dt, norm(U, %inf)];
    end
endfunction
