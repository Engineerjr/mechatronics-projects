
clc;
clear;
close all;

%% GEOMETRY
Lp = 1e-2;
Wp = 0.5e-2;
h  = 1e-4;

% Convert dimensions to mm
L = Lp*1000;
W = Wp*1000;
H = h*1000;

%% CREATE 3D PLATE
[X,Y] = meshgrid([0 L],[0 W]);

Zbottom = zeros(size(X));
Ztop = H*ones(size(X));

figure;
hold on;

% Bottom and top surfaces
surf(X,Y,Zbottom);
surf(X,Y,Ztop);

% Side surfaces
for i = 1:2
    x = X(:,i);
    y = Y(:,i);
    z = [0; H];
    surf([x x],[y y],[z(1)*ones(2,1) z(2)*ones(2,1)]);
end

for i = 1:2
    x = X(i,:);
    y = Y(i,:);
    surf([x; x],[y; y],[0 0; H H]);
end

xlabel('Length X (mm)');
ylabel('Width Y (mm)');
zlabel('Thickness Z (mm)');

title('Piezoelectric Plate Geometry');

axis equal;
grid on;
view(35,25);
hold off;
