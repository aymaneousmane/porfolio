
clc;
clear;
close all;

%% 1. Parametres du probleme

alpha = input('Entrer alpha (defaut 1.5) : ');
beta  = input('Entrer beta (defaut 2) : ');
uD    = input('Entrer la valeur de Dirichlet uD (defaut 0) : ');
N     = input('Entrer le nombre de subdivisions N : ');

if isempty(alpha), alpha = 1.5; end
if isempty(beta), beta = 2; end
if isempty(uD), uD = 0; end

if isempty(N) || N < 2 || N ~= floor(N)
    error('N doit etre un entier superieur ou egal a 2.');
end

%% 2. Construction du maillage

h = 1/N;

[x,y] = meshgrid(0:h:1,0:h:1);

P = [x(:), y(:)];
nbNoeuds = size(P,1);

T = [];

for j = 0:N-1
    for i = 0:N-1

        p1 = j*(N+1)+i+1;
        p2 = p1+1;
        p3 = p1+(N+1);
        p4 = p3+1;

        T = [T;
             p1 p2 p4;
             p1 p4 p3];

    end
end

nbTriangles = size(T,1);

%% 3. Initialisation du systeme global

A = sparse(nbNoeuds,nbNoeuds);
F = zeros(nbNoeuds,1);

Bhat = [-1 1 0;
        -1 0 1];

M0 = [2 1 1;
      1 2 1;
      1 1 2];

% Points utilises pour l'integration numerique
points = [1/2 0;
          1/2 1/2;
          0 1/2];

%% 4. Assemblage element par element

for e = 1:nbTriangles

    noeuds = T(e,:);
    coord = P(noeuds,:);

    J = [coord(2,1)-coord(1,1), coord(3,1)-coord(1,1);
         coord(2,2)-coord(1,2), coord(3,2)-coord(1,2)];

    detJ = abs(det(J));
    aire = detJ/2;

    B = inv(J)'*Bhat;

    Ke = alpha*aire*(B'*B);
    Me = beta*aire/12*M0;

    Ae = Ke+Me;

    Fe = zeros(3,1);

    for q = 1:3

        xi = points(q,1);
        eta = points(q,2);

        Ne = [1-xi-eta, xi, eta];

        coordPhys = coord(1,:)' + J*[xi;eta];

        xp = coordPhys(1);
        yp = coordPhys(2);

        f = beta*uD + (2*alpha*pi^2+beta) ...
            *sin(pi*xp)*sin(pi*yp);

        Fe = Fe + detJ/6*f*Ne';

    end

    A(noeuds,noeuds) = A(noeuds,noeuds)+Ae;
    F(noeuds) = F(noeuds)+Fe;

end

%% 5. Conditions de Dirichlet

bord = find(P(:,1)==0 | P(:,1)==1 | ...
            P(:,2)==0 | P(:,2)==1);

interieur = setdiff(1:nbNoeuds,bord);

U = zeros(nbNoeuds,1);
U(bord) = uD;

Fint = F(interieur)-A(interieur,bord)*U(bord);

U(interieur) = A(interieur,interieur)\Fint;

%% 6. Solution analytique

Uref = uD + sin(pi*P(:,1)).*sin(pi*P(:,2));

Uh = U;

%% 7. Calcul de l'erreur L2

erreurL2 = 0;

for e = 1:nbTriangles

    noeuds = T(e,:);
    coord = P(noeuds,:);

    J = [coord(2,1)-coord(1,1), coord(3,1)-coord(1,1);
         coord(2,2)-coord(1,2), coord(3,2)-coord(1,2)];

    detJ = abs(det(J));

    Ue = Uh(noeuds);

    for q = 1:3

        xi = points(q,1);
        eta = points(q,2);

        Ne = [1-xi-eta, xi, eta];

        coordPhys = coord(1,:)' + J*[xi;eta];

        xp = coordPhys(1);
        yp = coordPhys(2);

        uExact = uD + sin(pi*xp)*sin(pi*yp);
        uNum = Ne*Ue;

        erreurL2 = erreurL2 + detJ/6*(uExact-uNum)^2;

    end
end

erreurL2 = sqrt(erreurL2);

fprintf('\nErreur dans la norme L2 : %.8e\n',erreurL2);

%% 8. Affichage des solutions

figure;

trisurf(T,P(:,1),P(:,2),Uh);
title('Solution numerique par elements finis');
xlabel('x');
ylabel('y');
zlabel('u_h');
shading interp;
colorbar;
view(3);

figure;

trisurf(T,P(:,1),P(:,2),Uref);
title('Solution analytique de reference');
xlabel('x');
ylabel('y');
zlabel('u_{ref}');
shading interp;
colorbar;
view(3);

%% 9. Calcul de l'erreur sur tout le domaine

erreur = abs(Uref-Uh);

% Erreur representee sur tout le domaine
% figure;
% 
% trisurf(T,P(:,1),P(:,2),erreur);
% title('Erreur absolue sur tout le domaine');
% xlabel('x');
% ylabel('y');
% zlabel('|u_{ref}-u_h|');
% shading interp;
% colorbar;
% view(3);

%% 10. Etude de la convergence

N_values = [4 8 16 32 64];
erreurs = zeros(size(N_values));

for m = 1:length(N_values)

    Nm = N_values(m);
    hm = 1/Nm;

    [xm,ym] = meshgrid(0:hm:1,0:hm:1);
    Pm = [xm(:),ym(:)];

    Tm = [];

    for j = 0:Nm-1
        for i = 0:Nm-1

            p1 = j*(Nm+1)+i+1;
            p2 = p1+1;
            p3 = p1+(Nm+1);
            p4 = p3+1;

            Tm = [Tm;
                  p1 p2 p4;
                  p1 p4 p3];
        end
    end

    nbN = size(Pm,1);
    nbT = size(Tm,1);

    Am = sparse(nbN,nbN);
    Fm = zeros(nbN,1);

    for e = 1:nbT

        noeuds = Tm(e,:);
        coord = Pm(noeuds,:);

        J = [coord(2,1)-coord(1,1), coord(3,1)-coord(1,1);
             coord(2,2)-coord(1,2), coord(3,2)-coord(1,2)];

        detJ = abs(det(J));
        aire = detJ/2;

        B = inv(J)'*Bhat;

        Ke = alpha*aire*(B'*B);
        Me = beta*aire/12*M0;

        Ae = Ke+Me;
        Fe = zeros(3,1);

        for q = 1:3

            xi = points(q,1);
            eta = points(q,2);

            Ne = [1-xi-eta,xi,eta];

            coordPhys = coord(1,:)' + J*[xi;eta];

            xp = coordPhys(1);
            yp = coordPhys(2);

            f = beta*uD + (2*alpha*pi^2+beta) ...
                *sin(pi*xp)*sin(pi*yp);

            Fe = Fe + detJ/6*f*Ne';

        end

        Am(noeuds,noeuds) = Am(noeuds,noeuds)+Ae;
        Fm(noeuds) = Fm(noeuds)+Fe;

    end

    bordm = find(Pm(:,1)==0 | Pm(:,1)==1 | ...
                 Pm(:,2)==0 | Pm(:,2)==1);

    intm = setdiff(1:nbN,bordm);

    Um = zeros(nbN,1);
    Um(bordm) = uD;

    Fintm = Fm(intm)-Am(intm,bordm)*Um(bordm);
    Um(intm) = Am(intm,intm)\Fintm;

    % Calcul de l'erreur L2
    err = 0;

    for e = 1:nbT

        noeuds = Tm(e,:);
        coord = Pm(noeuds,:);

        J = [coord(2,1)-coord(1,1), coord(3,1)-coord(1,1);
             coord(2,2)-coord(1,2), coord(3,2)-coord(1,2)];

        detJ = abs(det(J));
        Ue = Um(noeuds);

        for q = 1:3

            xi = points(q,1);
            eta = points(q,2);

            Ne = [1-xi-eta,xi,eta];

            coordPhys = coord(1,:)' + J*[xi;eta];

            xp = coordPhys(1);
            yp = coordPhys(2);

            uExact = uD + sin(pi*xp)*sin(pi*yp);
            uNum = Ne*Ue;

            err = err + detJ/6*(uExact-uNum)^2;

        end
    end

    erreurs(m) = sqrt(err);

end

% Affichage de la convergence
figure;

loglog(1./N_values,erreurs,'r-o','LineWidth',1.5);
set(gca,'XDir','reverse');

title('Convergence de la methode des elements finis');
xlabel('Taille du maillage h');
ylabel('Erreur L2');
grid on;

% Tableau des resultats
fprintf('\nConvergence de la methode :\n');
fprintf(' N       h             Erreur L2\n');

for m = 1:length(N_values)
    fprintf('%2d    %.5f       %.8e\n', ...
        N_values(m),1/N_values(m),erreurs(m));
end
%% 11. Erreur maximale

erreurMax = max(erreur);

fprintf('Erreur absolue maximale : %.8e\n',erreurMax);
