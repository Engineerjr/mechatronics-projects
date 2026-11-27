%% CREATE, EXPORT AND VISUALIZE A 3D AXIAL BAR STL
% Geometry matches the 1D FEM example:
% Length = 1 m, cross-sectional area = 0.01 m^2
% The STL is a solid circular cylinder. Units are metres.

clear; clc; close all;

%% 1. Geometry
L = 1.0;                 % Bar length (m)
A = 0.01;                % Cross-sectional area (m^2)
R = sqrt(A/pi);          % Radius (m)
nCirc = 64;              % Circumferential divisions

theta = linspace(0,2*pi,nCirc+1);
theta(end) = [];

% Two circular rings at z=0 and z=L
x = R*cos(theta);
y = R*sin(theta);

V = [x(:), y(:), zeros(nCirc,1); ...
     x(:), y(:), L*ones(nCirc,1)];

% Side faces
F = zeros(2*nCirc,3);
for k = 1:nCirc
    j = mod(k,nCirc) + 1;
    b1 = k; b2 = j;
    t1 = nCirc + k; t2 = nCirc + j;

    F(2*k-1,:) = [b1 b2 t2];
    F(2*k,:)   = [b1 t2 t1];
end

% Add center vertices and triangulate end caps
V = [V; 0 0 0; 0 0 L];
bottomCenter = 2*nCirc + 1;
topCenter = 2*nCirc + 2;

for k = 1:nCirc
    j = mod(k,nCirc) + 1;
    F = [F; bottomCenter j k; ...
            topCenter nCirc+k nCirc+j]; %#ok<AGROW>
end

%% 2. Visualize the 3D solid in MATLAB
figure('Color','w','Name','3D Axial Bar');
patch('Faces',F,'Vertices',V, ...
      'FaceColor',[0.25 0.55 0.85], ...
      'EdgeColor',[0.1 0.1 0.1], ...
      'FaceAlpha',1);

axis equal;
grid on;
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
title('3D Axial Bar - Circular Cross Section');
view(35,25);
camlight headlight;
lighting gouraud;
rotate3d on;

%% 3. Export triangulated solid as STL
% This script writes ASCII STL and does not require stlwrite().
filename = '1D_axial_bar_3D.stl';
writeASCIIstl(filename,F,V);

fprintf('STL exported successfully: %s\n', filename);
fprintf('Length = %.3f m, radius = %.5f m, area = %.4f m^2\n', ...
        L,R,A);

%% 4. Optional: import the STL again and visualize the imported mesh
% Uncomment if you want to test the exported STL in your MATLAB version.
% TR = stlread(filename);
% figure('Color','w');
% trisurf(TR,'FaceColor',[0.8 0.65 0.3],'EdgeColor','none');
% axis equal; grid on; view(3); camlight; lighting gouraud;
% title('Imported Axial Bar STL');

%% Local function: write an ASCII STL file
function writeASCIIstl(filename,F,V)
    fid = fopen(filename,'w');
    if fid < 0
        error('Could not open STL file for writing.');
    end

    fprintf(fid,'solid axial_bar\n');

    for e = 1:size(F,1)
        p1 = V(F(e,1),:);
        p2 = V(F(e,2),:);
        p3 = V(F(e,3),:);

        nv = cross(p2-p1,p3-p1);
        nv = nv/(norm(nv)+eps);

        fprintf(fid,' facet normal %.8g %.8g %.8g\n',nv);
        fprintf(fid,'  outer loop\n');
        fprintf(fid,'   vertex %.8g %.8g %.8g\n',p1);
        fprintf(fid,'   vertex %.8g %.8g %.8g\n',p2);
        fprintf(fid,'   vertex %.8g %.8g %.8g\n',p3);
        fprintf(fid,'  endloop\n');
        fprintf(fid,' endfacet\n');
    end

    fprintf(fid,'endsolid axial_bar\n');
    fclose(fid);
end
