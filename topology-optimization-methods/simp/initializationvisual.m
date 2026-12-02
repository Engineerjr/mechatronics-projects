clc;
clear;
close all;

% Design domain
nelx = 5;
nely = 3;

% Volume fraction
volfrac = 0.5;

% Initialize element densities
x(1:nely,1:nelx) = volfrac;

% Display density matrix
disp(x);

% Visualize initial design
imagesc(x);

colormap(gray);
colorbar;

axis equal;
axis tight;

title('Initial Material Density');
xlabel('Elements (Horizontal)');
ylabel('Elements (Vertical)');