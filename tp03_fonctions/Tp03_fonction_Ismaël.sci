// TP03 S4 - fonctions du groupe (version etudiante, independante de celle du CM)
// Convention : N intervalles sur [0,1], h=1/N, N-1 inconnues interieures.

function [x,U,rho]=poisson1d(N,f,alpha,beta)
    // Resout -u''=f sur [0,1], u(0)=alpha, u(1)=beta, par differences finies centrees.
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    // A = tridiag(-1,2,-1), sans le facteur 1/h^2 (A_h = A/h^2)
    A=diag(2*ones(n,1))-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
    fx=f(x(2:N));
    if or(size(fx)<>[n 1]) | ~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then error("f doit renvoyer un vecteur colonne reel fini de N-1 valeurs"); end
    b=h^2*fx;
    b(1)=b(1)+alpha;      // le bord s'AJOUTE a la source (pas d'ecrasement)
    b($)=b($)+beta;       // alpha et beta ne sont pas multiplies par h^2
    Uint=A\b;             // resolution sans calculer l'inverse
    U=[alpha;Uint;beta];
    rho=norm((A*Uint-b)/h^2,%inf);   // residu de A_h U = F
endfunction

function [x,U]=poisson1d_faux(N,f,alpha,beta)
    // VERSION VOLONTAIREMENT ERRONEE, pour le diagnostic uniquement :
    // b(1)=alpha ecrase la source au premier noeud.
    h=1/N; x=(0:N)'*h; n=N-1;
    A=diag(2*ones(n,1))-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
    b=h^2*f(x(2:N));
    b(1)=alpha; b($)=beta;
    U=[alpha;A\b;beta];
endfunction
