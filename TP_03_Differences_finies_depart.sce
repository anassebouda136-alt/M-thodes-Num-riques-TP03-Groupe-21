// TP03 S4 -- squelette étudiant, à compléter. Scilab 6.x.
// Aucun résultat n'est fabriqué : les blocs incomplets échouent explicitement.
clear; clc;
function [x,U,rho]=poisson1d(N,f,alpha,beta)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    // TODO 1 : construire A=tridiag(-1,2,-1) et b=h^2*f(x intérieurs).
    // A est ici la matrice sans facteur 1/h^2 ; A_h=A/h^2.
    // Ajouter alpha et beta au bon endroit ; résoudre A\b.
    // Verifier que f(x(2:N)) est un vecteur reel fini de taille (N-1,1).
    A = diag(2*ones(n,1)) - diag(ones(n-1,1), 1) - diag(ones(n-1,1), -1);
    fx = f(x(2:N));
    if or(size(fx) <> [n 1]) | ~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then
        error("f doit renvoyer un vecteur colonne reel fini de N-1 valeurs");
    end
    b = h^2 * fx;
    b(1) = b(1) + alpha;
    b($) = b($) + beta;
    Uint = A\b;
    U = [alpha; Uint; beta];
    rho = norm((A*Uint - b)/h^2, %inf);
endfunction
function [x,U,r,histoire,dt]=chaleurFTCS(N,T,rcible,epsilon)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier >=3"); end
    if size(T,"*")<>1 | ~isreal(T) | T<=0 | isnan(T) | isinf(T) then error("T doit etre fini et strictement positif"); end
    if size(rcible,"*")<>1 | ~isreal(rcible) | rcible<=0 | isnan(rcible) | isinf(rcible) then error("rcible doit etre fini et strictement positif"); end
    if size(epsilon,"*")<>1 | ~isreal(epsilon) | isnan(epsilon) | isinf(epsilon) then error("epsilon doit etre un scalaire fini"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(rcible*h^2)); dt=T/m; r=dt/h^2;
    U=sin(%pi*x)+epsilon*sin((N-1)*%pi*x); U(1)=0; U($)=0;
    histoire=zeros(m+1,2); histoire(1,:)=[0,norm(U,%inf)];
        for j=1:m
        // TODO 2 : mise à jour simultanée des N-1 valeurs intérieures.
        Unouveau = U;
        Unouveau(2:N) = U(2:N) + r*(U(1:N-1) - 2*U(2:N) + U(3:N+1));
        Unouveau(1) = 0;
        Unouveau($) = 0;
        U = Unouveau;
        histoire(j+1,:) = [j*dt, norm(U,%inf)];
    end
endfunction
// --- Q7 : Profils de diffusion (N=20, rcible=0.4, epsilon=0) ---
N = 20;
[x0, U0, r0, H0, dt0] = chaleurFTCS(N, 0.025, 0.4, 0);
[x1, U1, r1, H1, dt1] = chaleurFTCS(N, 0.05,  0.4, 0);
[x2, U2, r2, H2, dt2] = chaleurFTCS(N, 0.1,   0.4, 0);
U_init = sin(%pi * x2);
U_ex   = exp(-%pi^2 * 0.1) * sin(%pi * x2);

scf(2); clf();
plot(x2, U_init, "k--", x0, U0, "b-", x1, U1, "g-", x2, U2, "r-", x2, U_ex, "m.");
legend(["t = 0", "t = 0.025", "t = 0.05", "t = 0.1 (FTCS)", "t = 0.1 (exact)"], "in_upper_right");
xlabel("x"); ylabel("U(x,t)");
title("Diffusion de la chaleur (FTCS stable, r <= 0.5)");

// --- Q8 : Stable (r=0.4) vs Instable (r=0.6) avec perturbation epsilon=1e-6 ---
[xs, Us, rs, Hs, dts] = chaleurFTCS(20, 0.1, 0.4, 1e-6);
[xi, Ui, ri, Hi, dti] = chaleurFTCS(20, 0.1, 0.6, 1e-6);

scf(3); clf();
plot2d("nl", Hs(:,1), Hs(:,2), style=2);
plot2d("nl", Hi(:,1), Hi(:,2), style=5);
legend(["Stable (rcible = 0.4)", "Instable (rcible = 0.6)"], "in_upper_left");
xlabel("Temps t"); ylabel("Norme max ||U||_inf (echelle log)");
title("Comparaison FTCS stable vs instable (N=20, epsilon=1e-6)");
// Les fonctions completes du CM sont dans CM03_fonctions_Scilab.sci.
// Les charger dans une session distincte pour comparer a votre propre code.
// Ne pas remplacer les sorties par les valeurs de reference.
// Transfert Q2 : u=1+2*x+sin(2*%pi*x), determiner source et bords.
// Ajouter les profils de chaleur aux temps 0,0.025,0.05,0.1.
// Commencer par les tests affine et quadratique du sujet.
// Puis construire le tableau N,h,Einf,E2h,p,rho pour N=[20 40 80].
// Ne pas effacer les tests de validation une fois qu'ils passent.

function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
if size(N,"*")<>1 | ~isreal(N) | isnan(N) | isinf(N) | N<3 | N<>floor(N) then error("N entier fini >=3 requis"); end
    if size(T,"*")<>1 | ~isreal(T) | isnan(T) | isinf(T) | T<=0 then error("T reel fini positif requis"); end
    if size(nucible,"*")<>1 | ~isreal(nucible) | isnan(nucible) | isinf(nucible) | nucible<=0 then error("Courant cible reel fini positif requis"); end
    h = 1/N; x = (0:N)'*h;
    m = ceil(T/(nucible*h)); dt = T/m; nu = dt/h;

    U0 = g(x);
    if or(size(U0)<>[N+1,1]) | ~isreal(U0) | or(isnan(U0)) | or(isinf(U0)) then
        error("g doit renvoyer N+1 valeurs reelles finies en colonne");
    end
    if max(abs(U0([1,$]))) > 1d-12 then
        error("g doit respecter les deux bords nuls");
    end
    U0(1) = 0; U0($) = 0;

    W = zeros(N+1, m+1); W(:,1) = U0;
    H = zeros(m+1, 2);   H(1,:) = [0, norm(U0,%inf)];

    // Premier pas avec le facteur 1/2 (vitesse initiale nulle)
    U = U0;
    U(2:N) = U0(2:N) + 0.5*nu^2*(U0(1:N-1) - 2*U0(2:N) + U0(3:N+1));
    W(:,2) = U;
    H(2,:) = [dt, norm(U,%inf)];
    ancien = U0;

    // Pas suivants : recurrence centree
    for j = 2:m
        suivant = 2*U - ancien;
        suivant(2:N) = suivant(2:N) + nu^2*(U(1:N-1) - 2*U(2:N) + U(3:N+1));
        suivant(1) = 0; suivant($) = 0;
        ancien = U; U = suivant;
        W(:,j+1) = U;
        H(j+1,:) = [j*dt, norm(U,%inf)];
    end
endfunction
// --- Q3 & Q4 : Convergence Poisson 1D ---
deff("y=source_sin(x)", "y=%pi^2*sin(%pi*x)");
N_vec = [20; 40; 80];
h_vec = 1 ./ N_vec;
Einf = zeros(3,1);
E2h  = zeros(3,1);
rho_vec = zeros(3,1);

for k = 1:3
    Nk = N_vec(k);
    [xk, Uk, rhok] = poisson1d(Nk, source_sin, 0, 0);
    uex = sin(%pi * xk);
    Einf(k) = max(abs(Uk - uex));
    E2h(k)  = sqrt(h_vec(k) * sum((Uk(2:Nk) - uex(2:Nk)).^2));
    rho_vec(k) = rhok;
end

p = [log(Einf(1)/Einf(2))/log(2); log(Einf(2)/Einf(3))/log(2); %nan];
disp("  N        h         Einf       E2h        p         rho");
disp([N_vec, h_vec, Einf, E2h, p, rho_vec]);

// Figure 1 : erreur en fonction de h en log-log + pente 2
scf(1); clf();
ref_pente2 = Einf(1) * (h_vec / h_vec(1)).^2;
plot2d("ll", h_vec, [Einf, E2h, ref_pente2], style=[2, 5, 1]);
legend(["E_inf", "E_2,h", "Pente 2 (ref)"], "in_lower_right");
xlabel("h"); ylabel("Erreur");
title("Convergence spatiale de Poisson 1D");
// --- Q12 : Convergence des ondes (T=0.4, nucible=0.8) ---
deff("y=g_sin(x)", "y=sin(%pi*x)");
N_o = [20; 40; 80];
h_o = 1 ./ N_o; dt_o = zeros(3,1); nu_o = zeros(3,1); Einf_o = zeros(3,1);
for k = 1:3
    [xk, Uk, nuk, Hk, dtk, Wk] = ondes1d(N_o(k), 0.4, 0.8, g_sin);
    dt_o(k) = dtk; nu_o(k) = nuk;
    Einf_o(k) = max(abs(Uk - cos(%pi*0.4)*sin(%pi*xk)));
end
p_o = [log(Einf_o(1)/Einf_o(2))/log(2); log(Einf_o(2)/Einf_o(3))/log(2); %nan];
disp("  N        h         dt        nu        Einf       p");
disp([N_o, h_o, dt_o, nu_o, Einf_o, p_o]);

// Figure 4 : convergence + profils du mode aux temps 0, 0.25, 0.5, 0.75
scf(4); clf();
subplot(1,2,1);
ref2_o = Einf_o(1) * (h_o / h_o(1)).^2;
plot2d("ll", h_o, [Einf_o, ref2_o], style=[2, 1]);
legend(["E_inf ondes", "Pente 2 (ref)"], "in_lower_right");
xlabel("h"); ylabel("Erreur"); title("Convergence ondes (T=0.4)");

subplot(1,2,2);
[x25, U25] = ondes1d(40, 0.25, 0.8, g_sin);
[x50, U50] = ondes1d(40, 0.50, 0.8, g_sin);
[x75, U75] = ondes1d(40, 0.75, 0.8, g_sin);
plot(x25, sin(%pi*x25), "k--", x25, U25, "b-", x50, U50, "g-", x75, U75, "r-");
legend(["t=0", "t=0.25", "t=0.5", "t=0.75"], "in_upper_right");
xlabel("x"); ylabel("U(x,t)"); title("Oscillation du mode (N=40)");

// --- Q13 : Impulsion compacte et d'Alembert (N=200, nucible=0.8) ---
deff("y=g_imp(x)", "y=max(1 - ((x-0.5)/0.12).^2, 0).^3");
[xi, U05] = ondes1d(200, 0.05, 0.8, g_imp);
[xi, U10] = ondes1d(200, 0.10, 0.8, g_imp);
[xi, U15] = ondes1d(200, 0.15, 0.8, g_imp);
[xi, U20] = ondes1d(200, 0.20, 0.8, g_imp);
u_dal = 0.5 * (g_imp(xi - 0.20) + g_imp(xi + 0.20));
disp("Erreur d''Alembert a t=0.20 (centre 0.5) :");
disp(max(abs(U20 - u_dal)));

scf(5); clf();
plot(xi, g_imp(xi), "k--", xi, U05, "b-", xi, U10, "c-", xi, U15, "g-", xi, U20, "r-", xi, u_dal, "m.");
legend(["t=0", "t=0.05", "t=0.1", "t=0.15", "t=0.2 (num)", "t=0.2 (d''Alembert)"], "in_upper_right");
xlabel("x"); ylabel("U(x,t)"); title("Separation d''une impulsion (N=200)");

// --- Q14 : Contre-exemple CFL (N=40, T=1, nucible=0.8 vs 1.1) ---
deff("y=g_pert(x)", "y=sin(%pi*x) + 1e-6*sin(39*%pi*x)");
[xs_o, Us_o, nus_o, Hs_o] = ondes1d(40, 1, 0.8, g_pert);
[xi_o, Ui_o, nui_o, Hi_o] = ondes1d(40, 1, 1.1, g_pert);

scf(6); clf();
plot2d("nl", Hs_o(:,1), Hs_o(:,2), style=2);
plot2d("nl", Hi_o(:,1), Hi_o(:,2), style=5);
legend(["Stable (nu <= 1)", "Instable (nu > 1)"], "in_upper_left");
xlabel("Temps t"); ylabel("Norme max ||U||_inf (log)"); title("Stabilite CFL des ondes (N=40)");
