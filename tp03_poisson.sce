// TP03 S4 - Partie 1 : Poisson 1D (Q1 a Q4)
// Lancer : exec("tp03_poisson.sce", -1)   (le dossier courant contient tp03_fonctions.sci)
clear;
try, ici=get_absolute_file_path("tp03_poisson.sce"); catch, ici=pwd()+filesep(); end
exec(ici+"tp03_fonctions.sci",-1);

// ---------------- Q1 : petit cas a la main (N=4, f=2, alpha=0, beta=1)
N=4; h=1/N; n=N-1;
A=diag(2*ones(n,1))-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
b=h^2*2*ones(n,1); b(1)=b(1)+0; b($)=b($)+1;
mprintf("\n--- Q1 : N=4 ---\nA =\n"); disp(A);
mprintf("b = h^2 f + bords = [1/8; 1/8; 9/8] ?  ->"); disp(b');
Uq1=[7/16;3/4;15/16];
assert_checkalmostequal(A*Uq1,b,1d-14);
assert_checkalmostequal(b,[1/8;1/8;9/8],1d-14);
xx=(0:N)'*h; assert_checkalmostequal([0;Uq1;1],2*xx-xx.^2,1d-14);
mprintf("Q1 OK : (7/16,3/4,15/16) verifie le systeme et vaut 2x-x^2 aux noeuds.\n");

// ---------------- Q2 : tests affine et quadratique
deff("y=f0(x)","y=zeros(x)");
deff("y=f2(x)","y=2*ones(x)");
mprintf("\n--- Q2 : tests de validation (N=4,10,20) ---\n");
tests=[];
for N=[4 10 20]
    [x,U,rho]=poisson1d(N,f0,1,3);
    assert_checkequal(size(U),[N+1,1]);
    assert_checkalmostequal([U(1),U($)],[1,3],1d-14);
    ea=norm(U-(1+2*x),%inf);
    [x,U,rho]=poisson1d(N,f2,0,1);
    assert_checkequal(size(U),[N+1,1]);
    assert_checkalmostequal([U(1),U($)],[0,1],1d-14);
    eq=norm(U-(2*x-x.^2),%inf);
    mprintf("N=%3d  erreur affine=%9.2e  erreur quadratique=%9.2e\n",N,ea,eq);
    assert_checktrue(ea<1d-10 & eq<1d-10);
    tests=[tests;N,ea,eq];
end
mprintf("Q2 OK : erreurs < 1e-10.\n");

// Diagnostic : bogue b(1)=alpha (ecrase la source)
mprintf("\nDiagnostic : version fautive b(1)=alpha, test quadratique\n");
for N=[4 10 20]
    [x,U]=poisson1d_faux(N,f2,0,1);
    mprintf("N=%3d  erreur (version fautive) = %9.2e\n",N,norm(U-(2*x-x.^2),%inf));
end
[x,U]=poisson1d_faux(10,f0,1,3);
mprintf("Test affine, version fautive (f=0) : erreur = %9.2e  -> ne detecte pas le bogue\n",norm(U-(1+2*x),%inf));

// ---------------- Transfert Q2 : u*(x)=1+2x+sin(2 pi x)
// -u*'' = 4 pi^2 sin(2 pi x) ; u*(0)=1 ; u*(1)=3
deff("y=fs(x)","y=4*%pi^2*sin(2*%pi*x)");
mprintf("\n--- Transfert : u*=1+2x+sin(2 pi x), f=4 pi^2 sin(2 pi x), alpha=1, beta=3 ---\n");
Et=[];
for N=[20 40 80]
    [x,U,rho]=poisson1d(N,fs,1,3);
    Et=[Et;norm(U-(1+2*x+sin(2*%pi*x)),%inf)];
    mprintf("N=%3d  E_inf=%11.4e\n",N,Et($));
end
mprintf("rapports d erreurs : %.4f  %.4f (attendu ~4)\n",Et(1)/Et(2),Et(2)/Et(3));
assert_checktrue(min(Et)>1d-8);

// ---------------- Q3 : tableau de convergence, f=pi^2 sin(pi x), alpha=beta=0
deff("y=source(x)","y=%pi^2*sin(%pi*x)");
Ns=[20;40;80]; nb=3;
h=1 ./Ns; Einf=zeros(nb,1); E2=zeros(nb,1); rho=zeros(nb,1);
for k=1:nb
    [x,U,rho(k)]=poisson1d(Ns(k),source,0,0);
    e=U-sin(%pi*x);
    Einf(k)=norm(e,%inf);
    E2(k)=sqrt(h(k)*sum(e(2:$-1).^2));
end
p=[log(Einf(1:2)./Einf(2:3))/log(2);%nan];
mprintf("\n--- Q3 : convergence ---\n   N         h        E_inf         E_2,h       p_N      rho_inf\n");
lignes="N;h;E_inf;E_2h;p_N;rho_inf";
for k=1:nb
    mprintf("%4d  %9.6f  %11.4e  %11.4e  %7.4f  %10.3e\n",Ns(k),h(k),Einf(k),E2(k),p(k),rho(k));
    lignes=[lignes;msprintf("%d;%.6f;%.6e;%.6e;%.4f;%.4e",Ns(k),h(k),Einf(k),E2(k),p(k),rho(k))];
end
mputl(lignes,ici+"tp03_poisson_convergence.csv");
mprintf("Prevision : E_inf(40) ~ E_inf(20)/4 = %.4e ; mesure = %.4e\n",Einf(1)/4,Einf(2));
assert_checktrue(and(abs(p(1:2)-2)<0.05));
assert_checktrue(max(rho)<1d-7);
mprintf("Q3 OK : ordre voisin de 2, residu < 1e-7.\n");

// ---------------- Q4 : figure 1 (erreur en fonction de h, echelles log, pente 2)
if getscilabmode()<>"NWNI" then
    f=scf(1); clf();
    r=plot(h,Einf,"ko-");                         // mesure
    r2=plot(h,Einf(1)*(h/h(1)).^2,"r--");         // pente 2
    a=gca(); a.log_flags="ll"; a.grid=[1 1];
    hm=r(1); hr=r2(1);
    legend([hm,hr],["erreur maximale mesuree","droite de pente 2 (reference)"],"in_upper_left");
    xtitle("Figure 1 - Poisson : erreur en fonction du pas","h = 1/N","erreur maximale E_inf");
    xs2png(f,ici+"fig1_poisson_convergence.png");
end
mprintf("\nPOISSON_TP03_OK\n");
