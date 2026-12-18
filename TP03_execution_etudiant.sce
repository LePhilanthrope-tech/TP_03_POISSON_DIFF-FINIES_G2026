// TP03 S4 -- Script d'execution et de validation complet de l'etudiant
// Executer dans Scilab : exec("TP03_execution_etudiant.sce", -1);
clear; clc;

ici = get_absolute_file_path("TP03_execution_etudiant.sce");
exec(ici + "TP03_fonctions_etudiant.sci", -1);

if exists("GRAPHIQUES") == 0 then GRAPHIQUES = %t; end
sortie = ici + "resultats_TP03" + filesep();
if ~isdir(sortie) then mkdir(sortie); end

// ============================================================
// 1. POISSON : Tests independants (Q1, Q2)
// ============================================================
deff("y=zero(x)", "y = zeros(x)");
deff("y=deux(x)", "y = 2 * ones(x)");
deff("y=sinus(x)", "y = %pi^2 * sin(%pi * x)");
deff("y=f_transfert(x)", "y = 4 * %pi^2 * sin(2 * %pi * x)");

for N = [4 10 20]
    [x, U, rho] = poisson1d(N, zero, 1, 3);
    assert_checktrue(norm(U - (1 + 2 * x), %inf) < 1d-10);
    [x, U, rho] = poisson1d(N, deux, 0, 1);
    assert_checktrue(norm(U - (2 * x - x.^2), %inf) < 1d-10);
end

// Convergence Poisson sinusoidal (Q3, Q4)
Ns = [20 40 80];
tab_p = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, rho] = poisson1d(N, sinus, 0, 0);
    er = U - sin(%pi * x);
    tab_p(j, 1:4) = [N, 1/N, norm(er, %inf), sqrt(sum(er(2:N).^2) / N)];
    tab_p(j, 6) = rho;
    if N == 20 then
        csvWrite([x, U, sin(%pi * x), er], sortie + "poisson_profil.csv");
    end
end
tab_p(1:2, 5) = log(tab_p(1:2, 3) ./ tab_p(2:3, 3)) / log(2);
tab_p(3, 5) = %nan;
assert_checktrue(and(abs(tab_p(1:2, 5) - 2) < 0.01));
csvWrite(tab_p, sortie + "poisson_convergence.csv");

// Transfert Q2 : u*(x) = 1 + 2*x + sin(2*pi*x)
tab_t = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, rho] = poisson1d(N, f_transfert, 1, 3);
    er = U - (1 + 2 * x + sin(2 * %pi * x));
    tab_t(j, 1:4) = [N, 1/N, norm(er, %inf), sqrt(sum(er(2:N).^2) / N)];
    tab_t(j, 6) = rho;
end
tab_t(1:2, 5) = log(tab_t(1:2, 3) ./ tab_t(2:3, 3)) / log(2);
tab_t(3, 5) = %nan;
csvWrite(tab_t, sortie + "poisson_transfert_convergence.csv");

// ============================================================
// 2. CHALEUR FTCS (Q5-Q9)
// ============================================================
// Verification a la main (Q5)
[x4, U4, r4, H4, dt4] = chaleurFTCS(4, 0.4/16, 0.4, 0);
assert_checktrue(abs(U4(3) - 0.765685424949238) < 1d-12);

// Profils aux temps 0, 0.025, 0.05, 0.1
x20 = (0:20)' / 20;
profils_ch = [x20, sin(%pi * x20)];
for T = [0.025 0.05 0.1]
    [x, U, r, H, dt] = chaleurFTCS(20, T, 0.4, 0);
    profils_ch = [profils_ch, U];
end
csvWrite(profils_ch, sortie + "chaleur_profils.csv");

// Convergence stable a T=0.1
tab_ch = zeros(3, 5);
for j = 1:3
    N = Ns(j);
    [x, U, r, H, dt] = chaleurFTCS(N, 0.1, 0.4, 0);
    er = norm(U - exp(-%pi^2 * 0.1) * sin(%pi * x), %inf);
    assert_checktrue(min(U) > -1d-12 & max(U) <= 1 + 1d-12 & r <= 0.5);
    tab_ch(j, 1:4) = [N, r, dt, er];
end
tab_ch(1:2, 5) = log(tab_ch(1:2, 4) ./ tab_ch(2:3, 4)) / log(2);
tab_ch(3, 5) = %nan;
csvWrite(tab_ch, sortie + "chaleur_convergence.csv");

// Contre-exemple haute frequence (Q8, Q9)
[xs, Us, rs, Hs, dts] = chaleurFTCS(20, 0.1, 0.4, 1d-6);
[xi, Ui, ri, Hi, dti] = chaleurFTCS(20, 0.1, 0.6, 1d-6);
csvWrite(Hs, sortie + "FTCS_stable.csv");
csvWrite(Hi, sortie + "FTCS_instable.csv");
csvWrite([rs, dts, size(Hs, 1) - 1; ri, dti, size(Hi, 1) - 1], sortie + "pas_de_temps.csv");
csvWrite([xi, Ui, Us], sortie + "contre_exemple_profil.csv");

// ============================================================
// 3. ONDES 1D (Q11-Q14)
// ============================================================
deff("y=mode1(x)", "y = sin(%pi * x)");
deff("y=pulse(x)", "y = max(1 - ((x - 0.5) / 0.12).^2, 0).^3");
deff("y=pulse_04(x)", "y = max(1 - ((x - 0.4) / 0.12).^2, 0).^3");
deff("y=modeperturbe(x)", "y = sin(%pi * x) + 1d-6 * sin(39 * %pi * x)");

// Test premier pas (Q11)
[x_t, U_t, nu_t, H_t, dt_t, W_t] = ondes1d(4, 0.2, 0.8, mode1);
assert_checktrue(abs(U_t(3) - (1 + 0.32 * (sqrt(2) - 2))) < 1d-12 & size(W_t, 2) == 2);

// Convergence mode propre (Q12)
tab_o = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, nu, H, dt, W] = ondes1d(N, 0.4, 0.8, mode1);
    er = norm(U - cos(%pi * 0.4) * sin(%pi * x), %inf);
    tab_o(j, 1:5) = [N, 1/N, dt, nu, er];
end
tab_o(1:2, 6) = log(tab_o(1:2, 5) ./ tab_o(2:3, 5)) / log(2);
tab_o(3, 6) = %nan;
csvWrite(tab_o, sortie + "ondes_convergence.csv");

// Profils du mode propre
x80 = (0:80)' / 80;
prof_mode = [x80, mode1(x80)];
for T = [0.25 0.5 0.75]
    [x, U, nu, H, dt, W] = ondes1d(80, T, 0.8, mode1);
    prof_mode = [prof_mode, U];
end
csvWrite(prof_mode, sortie + "ondes_mode.csv");

// Impulsion centree en 0.5 (Q13)
x200 = (0:200)' / 200;
prof_p = [x200, pulse(x200)];
err_p = [];
for T = [0.05 0.1 0.15 0.2]
    [x, U, nu, H, dt, W] = ondes1d(200, T, 0.8, pulse);
    exact = 0.5 * (pulse(x - T) + pulse(x + T));
    prof_p = [prof_p, U];
    err_p = [err_p; T, norm(U - exact, %inf)];
end
csvWrite(prof_p, sortie + "ondes_impulsion.csv");
csvWrite(err_p, sortie + "ondes_impulsion_erreur.csv");

// Transfert Q13 : impulsion centree en x0 = 0.4 (T_max = 0.28)
prof_04 = [x200, pulse_04(x200)];
err_04 = [];
for T = [0.05 0.1 0.15 0.2 0.25 0.28]
    [x, U, nu, H, dt, W] = ondes1d(200, T, 0.8, pulse_04);
    exact = 0.5 * (pulse_04(x - T) + pulse_04(x + T));
    prof_04 = [prof_04, U];
    err_04 = [err_04; T, norm(U - exact, %inf)];
end
csvWrite(prof_04, sortie + "ondes_impulsion_x0_04_profils.csv");
csvWrite(err_04, sortie + "ondes_impulsion_x0_04_erreur.csv");

// Contre-exemple CFL (Q14)
[x, U, ns, Hs_o, dts_o, W] = ondes1d(40, 1, 0.8, modeperturbe);
[x, U, ni, Hi_o, dti_o, W] = ondes1d(40, 1, 1.1, modeperturbe);
csvWrite(Hs_o, sortie + "ondes_stable.csv");
csvWrite(Hi_o, sortie + "ondes_instable.csv");
csvWrite([ns, dts_o, size(Hs_o, 1) - 1; ni, dti_o, size(Hi_o, 1) - 1], sortie + "ondes_courant.csv");

mprintf("TP03_EXECUTION_OK\n");

// ============================================================
// 4. FIGURES (6 figures demandees)
// ============================================================
if GRAPHIQUES then
    scf(1); clf();
    plot2d("ll", tab_p(:, 2), [tab_p(:, 3), tab_p(1, 3) * (tab_p(:, 2) / tab_p(1, 2)).^2]);
    xtitle("Poisson : convergence spatiale", "h", "Erreur maximale");
    legend("Erreur mesuree", "Pente 2"); xgrid();

    scf(2); clf();
    plot2d("nl", Hs(:, 1), Hs(:, 2), 2);
    plot2d("nl", Hi(:, 1), Hi(:, 2), 5);
    xtitle("FTCS : normes maximales stable et instable", "t", "Norme max");
    legend("Stable (r=0.4)", "Instable (r proche de 0.6)"); xgrid();

    scf(3); clf();
    plot(profils_ch(:, 1), profils_ch(:, 2:5));
    plot(x20, exp(-%pi^2 * 0.1) * sin(%pi * x20), "k--");
    xtitle("Chaleur : profils de diffusion (N=20, r=0.4)", "x", "u");
    legend("t=0", "t=0.025", "t=0.05", "t=0.1", "Exact t=0.1"); xgrid();

    scf(4); clf();
    subplot(1, 2, 1);
    plot2d("ll", tab_o(:, 2), [tab_o(:, 5), tab_o(1, 5) * (tab_o(:, 2) / tab_o(1, 2)).^2]);
    xtitle("Ondes : convergence (T=0.4, nu=0.8)", "h", "Erreur max");
    legend("Erreur", "Pente 2"); xgrid();
    subplot(1, 2, 2);
    plot(prof_mode(:, 1), prof_mode(:, 2:5));
    xtitle("Ondes : oscillation du mode propre", "x", "Deplacement");
    legend("t=0", "t=0.25", "t=0.5", "t=0.75"); xgrid();

    scf(5); clf();
    plot(prof_p(:, 1), prof_p(:, 2:6));
    xtitle("Ondes : separation de l impulsion (x0=0.5)", "x", "Deplacement");
    legend("t=0", "t=0.05", "t=0.1", "t=0.15", "t=0.2"); xgrid();

    scf(6); clf();
    plot2d("nl", Hs_o(:, 1), Hs_o(:, 2), 2);
    plot2d("nl", Hi_o(:, 1), Hi_o(:, 2), 5);
    xtitle("Ondes : diagnostic CFL (nu=0.8 vs nu=1.081)", "t", "Norme max");
    legend("Courant stable", "Courant instable"); xgrid();
end
