
clc;
clear;
close all;

%% PLATE DIMENSIONS (mm)
Lp = 10;
Wp = 5;

%% MESH RESOLUTION
nelx = 150;
nely = 75;

%% GENERATE GRID
x = linspace(0,Lp,nelx+1);
y = linspace(0,Wp,nely+1);

[X,Y] = meshgrid(x,y);

%% PLOT MESH
figure;

plot(X,Y,'k');
hold on;
plot(X',Y','k');

xlabel('X (mm)');
ylabel('Y (mm)');

title('Finite Element Mesh');

axis equal;
grid on;

%% DISPLAY INFORMATION
fprintf('Number of elements = %d\n',nelx*nely);
fprintf('Number of nodes = %d\n',(nelx+1)*(nely+1));

fprintf('Element length = %.5f mm\n',Lp/nelx);
fprintf('Element width = %.5f mm\n',Wp/nely);
