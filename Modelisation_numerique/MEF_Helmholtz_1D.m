
clc;
clear;
close all;

%% 1. Saisie des parametres

alpha = input('Entrer alpha : ');
beta = input('Entrer beta : ');
Ne = input('Entrer le nombre d elements : ');

if alpha <= 0 || beta <= 0
    error('alpha et beta doivent etre strictement positifs.');
end

if Ne < 2 || Ne ~= floor(Ne)
    error('Le nombre d elements doit etre un entier >= 2.');
end

%% 2. Definition du probleme

a = 0;
b = 1;

u_exact = @(x) sin(2*pi*x);

f = @(x) (4*alpha*pi^2 + beta)*sin(2*pi*x);

%% 3. Quadrature de Gauss a 4 points

points = [0.0694318442;
          0.3300094782;
          0.6699905218;
          0.9305681558];

poids = [0.1739274226;
         0.3260725774;
         0.3260725774;
         0.1739274226];

%% 4. Etude de convergence

Ne_values = Ne*2.^(0:4);

erreurs_L2 = zeros(length(Ne_values),1);
h_values = zeros(length(Ne_values),1);
ordres = NaN(length(Ne_values),1);

for k = 1:length(Ne_values)

    Ne = Ne_values(k);

    h = (b-a)/Ne;

    X = linspace(a,b,Ne+1)';
    nbNoeuds = Ne+1;

    A = sparse(nbNoeuds,nbNoeuds);
    F = zeros(nbNoeuds,1);

    Ke0 = [1 -1; -1 1];
    Me0 = [2 1; 1 2];

    %% Assemblage

    for e = 1:Ne

        noeuds = [e e+1];

        x1 = X(e);
        x2 = X(e+1);
        he = x2-x1;

        Ke = alpha/he*Ke0;
        Me = beta*he/6*Me0;

        Ae = Ke+Me;
        Fe = zeros(2,1);

        for q = 1:4

            xi = points(q);
            xq = x1+he*xi;

            Nloc = [1-xi; xi];

            Fe = Fe + he*poids(q)*f(xq)*Nloc;

        end

        A(noeuds,noeuds) = A(noeuds,noeuds)+Ae;
        F(noeuds) = F(noeuds)+Fe;

    end

    %% Conditions de Dirichlet homogenes

    interieur = 2:Ne;

    U = zeros(nbNoeuds,1);
    U(interieur) = A(interieur,interieur)\F(interieur);

    %% Calcul de l'erreur L2

    erreur2 = 0;

    for e = 1:Ne

        noeuds = [e e+1];

        x1 = X(e);
        he = X(e+1)-X(e);

        Ue = U(noeuds);

        for q = 1:4

            xi = points(q);
            xq = x1+he*xi;

            Nloc = [1-xi; xi];

            u_num = Nloc'*Ue;
            u_ref = u_exact(xq);

            erreur2 = erreur2 + ...
                he*poids(q)*(u_ref-u_num)^2;

        end

    end

    erreurs_L2(k) = sqrt(erreur2);
    h_values(k) = h;

    if k > 1
        ordres(k) = log(erreurs_L2(k-1)/erreurs_L2(k)) ...
                    / log(Ne_values(k)/Ne_values(k-1));
    end

    %% Conservation de la solution sur le maillage initial

    if k == 1
        X_initial = X;
        U_initial = U;
    end

end

%% 5. Affichage du tableau des erreurs

Tableau = table(Ne_values',h_values,erreurs_L2,ordres, ...
    'VariableNames', ...
    {'Nombre_elements','Pas_h','Erreur_L2','Ordre'});

disp('TABLEAU DE CONVERGENCE');
disp(Tableau);

%% 6. Solution analytique

xx = linspace(a,b,1000);

figure;
plot(xx,u_exact(xx),'r','LineWidth',2);
xlabel('x');
ylabel('u_{ref}(x)');
title('Solution analytique');
grid on;

%% 7. Solution numerique par MEF P1

figure;
plot(X_initial,U_initial,'b--','LineWidth',1.5);
xlabel('x');
ylabel('u_h(x)');
title('Solution numerique par MEF P1');
grid on;

%% 8. Courbe de convergence

figure;
loglog(Ne_values,erreurs_L2,'bo-','LineWidth',1.5);
xlabel('Nombre d elements N_e');
ylabel('Erreur L_2');
title('Convergence de la methode des elements finis');
grid on;
