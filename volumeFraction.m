
clc;
clear;
close all;

%% DESIGN DOMAIN
nelx = 100;
nely = 50;

%% VOLUME FRACTIONS
volfracs = [0.2 0.3 0.5 0.7];

%% CREATE ILLUSTRATIVE DENSITY FIELD
% A smooth density distribution for demonstration
[X,Y] = meshgrid(1:nelx,1:nely);

figure;

for k = 1:length(volfracs)

    vf = volfracs(k);

    % Create random material densities
    rng(1);
    density = rand(nely,nelx);

    % Retain the highest densities up to the target fraction
    threshold = quantile(density(:),1-vf);
    material = density >= threshold;

    subplot(2,2,k);

    imagesc(material);

    axis equal tight;
    set(gca,'YDir','normal');

    colormap(gca,gray);
    colorbar;

    title(['Volume Fraction = ',num2str(vf)]);

    xlabel('X Elements');
    ylabel('Y Elements');

    fprintf('Target volume fraction: %.2f\n',vf);
    fprintf('Actual fraction: %.3f\n',mean(material(:)));

end
