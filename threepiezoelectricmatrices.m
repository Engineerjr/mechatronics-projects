
clc;
clear;
close all;

%% PIEZOELECTRIC MATERIAL PROPERTIES

C = 6e10;       % Elastic modulus (Pa)
e = 15;         % Piezoelectric coefficient (C/m^2)
eps = 1.5e-8;   % Permittivity (F/m)

%% ELEMENT GEOMETRY

L = 0.01;       % Element length (m)
A = 1e-4;       % Cross-sectional area (m^2)

%% STRAIN-DISPLACEMENT MATRIX

Bu = [-1/L 1/L];

%% ELECTRIC FIELD-POTENTIAL MATRIX

Bphi = [-1/L 1/L];

%% CALCULATE MATRICES

Kuu = C*A*L*(Bu'*Bu);

Kup = e*A*L*(Bu'*Bphi);

Kpp = eps*A*L*(Bphi'*Bphi);

%% DISPLAY RESULTS

disp('Mechanical stiffness matrix Kuu:');
disp(Kuu);

disp('Electromechanical coupling matrix Kup:');
disp(Kup);

disp('Electrical matrix Kpp:');
disp(Kpp);

%% VISUALIZE MATRICES

figure;

subplot(1,3,1);
imagesc(Kuu);
colorbar;
axis square;
title('Mechanical Kuu');

subplot(1,3,2);
imagesc(Kup);
colorbar;
axis square;
title('Coupling Kup');

subplot(1,3,3);
imagesc(Kpp);
colorbar;
axis square;
title('Electrical Kpp');

sgtitle('Piezoelectric Element Matrices');
