// TP03 S4 - Partie 2 : diffusion FTCS et stabilite (Q5 a Q9)
// Lancer : exec("tp03_chaleur.sce", -1)   (le dossier contient tp03_fonctions.sci)
clear;
try, ici=get_absolute_file_path("tp03_chaleur.sce"); catch, ici=pwd()+filesep(); end
exec(ici+"tp03_fonctions.sci",-1);

// ---------------- Q5 : un pas a la main (N=4, r=0.4)
x4=(0:4)'/4; U0=sin(%pi*x4);
U1=ftcs_pas(U0,0.4);
mprintf("\n--- Q5 : N=4, r=0.4 ---\nU(centre) apres un pas = %.10f  (a la main : 1+0.4(sqrt(2)-2))\n",U1(3));
assert_checkalmostequal(U1(3),1+0.4*(sqrt(2)-2),1d-14);
assert_checkalmostequal(U1(3),0.7656854249,1d-9);
mprintf("Reference continue exp(-pi^2/40) = %.6f ; ecart = %.2e\n",exp(-%pi^2/40),abs(exp(-%pi^2/40)-U1(3)));
mprintf("Q5 OK.\n");

// ---------------- Q6 : donnee (0,0,1,0,0), r=0.4, mise a jour simultanee ou en place
mprintf("\n--- Q6 : donnee (0,0,1,0,0), r=0.4 ---\n");
V0=[0;0;1;0;0];
V1=ftcs_pas(V0,0.4); V2=ftcs_pas(V1,0.4);
mprintf("FTCS correct   pas 1 : "); disp(V1'); mprintf("FTCS correct   pas 2 : "); disp(V2');
assert_checkalmostequal(V1,[0;0.4;0.2;0.4;0],1d-14);
assert_checkalmostequal(V2,[0;0.16;0.36;0.16;0],1d-14);
W1=ftcs_pas_faux(V0,0.4); W2=ftcs_pas_faux(W1,0.4);
mprintf("En place (faux) pas 1 : "); disp(W1'); mprintf("En place (faux) pas 2 : "); disp(W2');
mprintf("Le schema en place n est plus symetrique : le noeud i utilise le noeud i-1 deja modifie.\n");
assert_checktrue(norm(W2-V2,%inf)>0.05);
// verification de la fonction : T atteint, bords nuls, taille
[x,U,r,H,dt]=chaleurFTCS(20,0.1,0.4,0);
assert_checkalmostequal(H($,1),0.1,1d-12);
assert_checkequal(size(U),[21,1]);
assert_checkequal(U([1,$]),[0;0]);
mprintf("chaleurFTCS(20,0.1,0.4,0) : m=%d pas, dt=%.4e, r reel=%.6f, temps final=%.12f\n",size(H,1)-1,dt,r,H($,1));
mprintf("Q6 OK.\n");

// ---------------- Q7 : N=20, T=0.1, rcible=0.4
Uex=exp(-%pi^2*0.1)*sin(%pi*x);
E7=norm(U-Uex,%inf);
mprintf("\n--- Q7 : N=20, T=0.1, r=0.4 ---\nE_inf(T) = %.4e ; max U = %.6f ; min U = %.2e\n",E7,max(U),min(U));
assert_checktrue(min(U)>=-1d-12 & max(U)<=1+1d-12);
temps=[0.025;0.05;0.1]; profils=sin(%pi*x);
for t=temps'
    [xx,Ut,rt]=chaleurFTCS(20,t,0.4,0);
    assert_checktrue(min(Ut)>=-1d-12 & max(Ut)<=1+1d-12);
    profils=[profils,Ut];
    mprintf("t=%.3f : r reel=%.6f, max U=%.6f (exacte %.6f)\n",t,rt,max(Ut),exp(-%pi^2*t));
end
mprintf("Q7 OK : 0 <= U <= 1 (controle physique, pas une preuve de convergence).\n");

// ---------------- Q8 : instabilite, N=20, perturbation 1e-6 sin(19 pi x), T=0.1
mprintf("\n--- Q8 : stabilite, epsilon=1e-6 ---\n");
rc=[0.4;0.6]; Hs=list(); rr=zeros(2,1);
lignes="rcible;m;r_reel;t;norme_max";
for k=1:2
    [xx,Uk,rk,Hk,dtk]=chaleurFTCS(20,0.1,rc(k),1d-6);
    rr(k)=rk; Hs(k)=Hk; m=size(Hk,1)-1;
    G=1-4*rk*sin(19*%pi/40)^2;
    mprintf("rcible=%.1f : m=%d, r reel=%.6f, G19=%.6f, |G19|=%.4f, norme finale=%.4e\n",rc(k),m,rk,G,abs(G),Hk($,2));
    for j=1:size(Hk,1)
        lignes=[lignes;msprintf("%.1f;%d;%.6f;%.6f;%.8e",rc(k),m,rk,Hk(j,1),Hk(j,2))];
    end
end
mputl(lignes,ici+"tp03_chaleur_normes.csv");
G19=1-4*rr*sin(19*%pi/40)^2;
assert_checktrue(abs(G19(1))<1 & abs(G19(2))>1);
assert_checktrue(Hs(1)($,2)<1 & Hs(2)($,2)>100);
mprintf("Q8 OK : r=0.4 amorti, r=0.597 amplifie (contre-exemple instable, non physique).\n");

// ---------------- Q9 : convergence stable, epsilon=0, rcible=0.4, T=0.1
mprintf("\n--- Q9 : convergence FTCS (r=0.4, T=0.1) ---\n");
Ns=[20;40;80]; Ef=zeros(3,1); dts=zeros(3,1); rs=zeros(3,1);
for k=1:3
    [xx,Uk,rk,Hk,dtk]=chaleurFTCS(Ns(k),0.1,0.4,0);
    Ef(k)=norm(Uk-exp(-%pi^2*0.1)*sin(%pi*xx),%inf); dts(k)=dtk; rs(k)=rk;
end
p=[log(Ef(1:2)./Ef(2:3))/log(2);%nan];
lignes="N;h;dt;r_reel;E_inf;p_N";
mprintf("   N         h          dt        r reel      E_inf       p_N\n");
for k=1:3
    mprintf("%4d  %9.6f  %.4e  %.6f  %.4e  %7.4f\n",Ns(k),1/Ns(k),dts(k),rs(k),Ef(k),p(k));
    lignes=[lignes;msprintf("%d;%.6f;%.6e;%.6f;%.6e;%.4f",Ns(k),1/Ns(k),dts(k),rs(k),Ef(k),p(k))];
end
mputl(lignes,ici+"tp03_chaleur_convergence.csv");
assert_checktrue(and(abs(p(1:2)-2)<0.05));
mprintf("Q9 OK : ordre voisin de 2 (Delta t proportionnel a h^2 : erreurs spatiale et temporelle non separees).\n");

// ---------------- Figures 2 et 3
if getscilabmode()<>"NWNI" then
    // Figure 2 : normes maximales FTCS stable et instable
    f=scf(2); clf();
    a1=plot(Hs(1)(:,1),Hs(1)(:,2),"b-");
    a2=plot(Hs(2)(:,1),Hs(2)(:,2),"r-");
    a=gca(); a.log_flags="nl"; a.grid=[1 1];
    legend([a1(1),a2(1)],["r = 0,4 (stable)","r = 0,597 (instable, contre-exemple)"],"in_upper_left");
    xtitle("Figure 2 - FTCS : norme maximale en fonction du temps (N=20, perturbation 1e-6)","t","norme maximale (echelle log)");
    xs2png(f,ici+"fig2_chaleur_normes.png");
    // Figure 3 : profils de diffusion
    f=scf(3); clf();
    cols=["k","b","g","m"]; leg=["t=0","t=0,025","t=0,05","t=0,1 (FTCS)"]; hh=[];
    for j=1:4
        q=plot(x,profils(:,j),cols(j)+"o-"); hh=[hh,q(1)];
    end
    q=plot(x,Uex,"r--"); hh=[hh,q(1)];
    a=gca(); a.grid=[1 1];
    legend(hh,[leg,"reference exacte a t=0,1"],"in_upper_right");
    xtitle("Figure 3 - Diffusion : profils a plusieurs temps (N=20, r=0,4)","x","u");
    xs2png(f,ici+"fig3_chaleur_profils.png");
end
mprintf("\nCHALEUR_TP03_OK\n");
