clc;
clear;

% Define SIMP parameters
penal = 3;
x = 0.5;

% Illustrative element deformation contribution
q = 10;

% Calculate element compliance
Ce = x^penal * q;

% Calculate sensitivity
dc = -penal*x^(penal-1)*q;

% Display results
fprintf('Element density: %.3f\n',x);
fprintf('Element compliance: %.4f\n',Ce);
fprintf('Element sensitivity: %.4f\n',dc);

% Increase density slightly
dx = 0.01;

% Estimate the change in compliance
dC = dc*dx;

fprintf('Estimated compliance change: %.4f\n',dC);