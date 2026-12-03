
clc;
clear;
close all;

%% MESH
nelx = 30;
nely = 30;

%% FILTER RADII
radii = [1.5 2.5 4 6];

%% CENTRAL ELEMENT
cx = 15;
cy = 15;

%% ELEMENT COORDINATES
[X,Y] = meshgrid(1:nelx,1:nely);

%% PLOT
figure;

for k = 1:length(radii)

    rmin = radii(k);

    % Distance from central element
    D = sqrt((X-cx).^2 + (Y-cy).^2);

    % Identify neighboring elements
    neighbors = D < rmin;

    subplot(2,2,k);

    imagesc(neighbors);

    axis equal tight;
    set(gca,'YDir','normal');

    colormap(gca,gray);

    hold on;
    plot(cx,cy,'r*','MarkerSize',12);

    title(['Filter Radius = ',num2str(rmin)]);

    xlabel('X Elements');
    ylabel('Y Elements');

end
