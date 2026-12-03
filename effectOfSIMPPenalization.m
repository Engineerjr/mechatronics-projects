
clc;
clear;
close all;

%% ELEMENT DENSITY
x = linspace(0,1,100);

%% PENALIZATION FACTORS
p1 = 1;
p2 = 2;
p3 = 3;
p4 = 4;

%% MATERIAL INTERPOLATION
E1 = x.^p1;
E2 = x.^p2;
E3 = x.^p3;
E4 = x.^p4;

%% PLOT
figure;

plot(x,E1,'LineWidth',2);
hold on;
plot(x,E2,'LineWidth',2);
plot(x,E3,'LineWidth',2);
plot(x,E4,'LineWidth',2);

xlabel('Element Density x');
ylabel('Normalized Stiffness E/E0');

title('Effect of SIMP Penalization');

legend('p = 1','p = 2','p = 3','p = 4');

grid on;
