%%%% FULL MBB BEAM: OPTIMIZE, MIRROR, THRESHOLD AND EXPORT FOR 3D PRINTING %%%%
% Self-contained: the 99 line optimizer (Sigmund) is included at the end of this
% file as local functions, so no other file is needed. Outputs:
%   mbb_full_density.csv : density field of the full beam (for Blender)
%   MBB_beam_full.stl    : watertight STL of the thresholded, extruded beam
% Requires MATLAB R2019a or later (writematrix, stlwrite, triangulation).
clear; close all; clc;

%% ---------------- PARAMETERS ----------------
% Optimization of the half beam (left edge = symmetry plane)
nelx    = 90;      % elements along the half beam
nely    = 30;      % elements through the height
volfrac = 0.5;     % volume fraction
penal   = 3.0;     % SIMP penalization
rmin    = 2.0;     % filter radius (in elements)

% Physical part
L_full  = 180;     % length of the full beam [mm]
T       = 10;      % thickness (extrusion) [mm]
thr     = 0.5;     % density threshold solid/void
up      = 2;       % upsampling factor (smoother edges, larger STL)

%% ---------------- 1. OPTIMIZE THE HALF BEAM ----------------
[x, c_hist, change_hist] = topopt_half(nelx, nely, volfrac, penal, rmin);
fprintf('Final compliance: %.4f after %d iterations\n', c_hist(end), numel(c_hist));

%% ---------------- 2. MIRROR TO THE FULL BEAM ----------------
full   = [fliplr(x) x];            % (nely x 2*nelx), row 1 = top of the beam
[ny, nx] = size(full);
h      = L_full/nx;                % element size [mm]
fprintf('Full beam: %d x %d elements, %.1f x %.1f x %.1f mm\n', ...
        nx, ny, nx*h, ny*h, T);
writematrix(full, 'mbb_full_density.csv');

figure('Name','Full MBB beam');
subplot(2,1,1); colormap(gray); imagesc(-full); axis equal tight off;
title('Optimized density (full beam)');
subplot(2,1,2); imagesc(-(full >= thr)); axis equal tight off;
title(sprintf('Thresholded at \\rho = %.2f  (solid fraction %.3f)', ...
      thr, mean(full(:) >= thr)));

figure('Name','Convergence');
yyaxis left;  plot(c_hist, 'LineWidth', 1.5); ylabel('Compliance');
yyaxis right; semilogy(change_hist, 'LineWidth', 1); ylabel('change');
xlabel('Iteration'); grid on; title('Convergence of the half-beam optimization');

%% ---------------- 3. SMOOTH DENSITY ON A FINER GRID ----------------
rhoUp = flipud(full);                          % row 1 = bottom (y upwards)
xc = ((1:nx) - 0.5)*h;  yc = ((1:ny) - 0.5)*h; % element centres [mm]
F  = griddedInterpolant({yc, xc}, rhoUp, 'linear', 'nearest');
d  = h/up;                                     % voxel size [mm]
xf = d/2 : d : nx*h;  yf = d/2 : d : ny*h;     % fine grid inside the beam
rho = F({yf, xf});

%% ---------------- 4. EXTRUDE AND EXTRACT THE ISO-SURFACE ----------------
nz = max(2, round(T/d));
zf = linspace(T/(2*nz), T - T/(2*nz), nz);
V  = zeros(numel(yf)+2, numel(xf)+2, nz+2);    % zero padding closes the surface
V(2:end-1, 2:end-1, 2:end-1) = repmat(rho, [1 1 nz]);
xp = [xf(1)-d, xf, xf(end)+d];
yp = [yf(1)-d, yf, yf(end)+d];
zp = [-T/(2*nz), zf, T + T/(2*nz)];
[X, Y, Z] = meshgrid(xp, yp, zp);
fv = isosurface(X, Y, Z, V, thr);

% orient the triangles outwards (positive signed volume)
v1 = fv.vertices(fv.faces(:,1),:); v2 = fv.vertices(fv.faces(:,2),:);
v3 = fv.vertices(fv.faces(:,3),:);
vol = sum(dot(v1, cross(v2, v3, 2), 2))/6;
if vol < 0
    fv.faces = fv.faces(:, [1 3 2]); vol = -vol;
end
fprintf('STL: %d triangles, volume %.1f cm^3\n', size(fv.faces,1), vol/1000);

%% ---------------- 5. EXPORT AND PREVIEW ----------------
TR = triangulation(fv.faces, fv.vertices);
stlwrite(TR, 'MBB_beam_full.stl');
fprintf('Written: MBB_beam_full.stl and mbb_full_density.csv\n');

figure('Name','STL preview');
patch(fv, 'FaceColor', [0.20 0.55 0.93], 'EdgeColor', 'none');
camlight headlight; lighting gouraud; axis equal; view(-30, 35);
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]'); title('Extruded MBB beam');

%% =====================================================================
%% LOCAL FUNCTIONS: 99 LINE TOPOLOGY OPTIMIZATION CODE (O. SIGMUND)
%% (local functions in a script require MATLAB R2016b or later)
%% =====================================================================
function [x, c_hist, change_hist] = topopt_half(nelx, nely, volfrac, penal, rmin)
x(1:nely,1:nelx) = volfrac;
loop = 0; change = 1.;
c_hist = []; change_hist = [];
KE = lk;
figure('Name','Optimization (half beam)');
while change > 0.01
  loop = loop + 1;
  xold = x;
  U = FE(nelx, nely, x, penal);
  c = 0.; dc = zeros(nely, nelx);
  for ely = 1:nely
    for elx = 1:nelx
      n1 = (nely+1)*(elx-1)+ely;
      n2 = (nely+1)* elx   +ely;
      Ue = U([2*n1-1;2*n1; 2*n2-1;2*n2; 2*n2+1;2*n2+2; 2*n1+1;2*n1+2],1);
      c = c + x(ely,elx)^penal*Ue'*KE*Ue;
      dc(ely,elx) = -penal*x(ely,elx)^(penal-1)*Ue'*KE*Ue;
    end
  end
  dc = check(nelx, nely, rmin, x, dc);
  x  = OC(nelx, nely, x, volfrac, dc);
  change = max(max(abs(x - xold)));
  c_hist(end+1) = c; change_hist(end+1) = change;
  disp([' It.: ' sprintf('%4i',loop) ' Obj.: ' sprintf('%10.4f',c) ...
        ' Vol.: ' sprintf('%6.3f',sum(sum(x))/(nelx*nely)) ...
        ' ch.: ' sprintf('%6.3f',change)])
  colormap(gray); imagesc(-x); axis equal; axis tight; axis off; pause(1e-6);
end
end

function xnew = OC(nelx, nely, x, volfrac, dc)
l1 = 0; l2 = 100000; move = 0.2;
while (l2-l1 > 1e-4)
  lmid = 0.5*(l2+l1);
  xnew = max(0.001,max(x-move,min(1.,min(x+move,x.*sqrt(-dc./lmid)))));
  if sum(sum(xnew)) - volfrac*nelx*nely > 0
    l1 = lmid;
  else
    l2 = lmid;
  end
end
end

function dcn = check(nelx, nely, rmin, x, dc)
dcn = zeros(nely,nelx);
for i = 1:nelx
  for j = 1:nely
    wsum = 0.0;
    for k = max(i-floor(rmin),1):min(i+floor(rmin),nelx)
      for l = max(j-floor(rmin),1):min(j+floor(rmin),nely)
        fac = rmin-sqrt((i-k)^2+(j-l)^2);
        wsum = wsum+max(0,fac);
        dcn(j,i) = dcn(j,i) + max(0,fac)*x(l,k)*dc(l,k);
      end
    end
    dcn(j,i) = dcn(j,i)/(x(j,i)*wsum);
  end
end
end

function U = FE(nelx, nely, x, penal)
KE = lk;
ndof = 2*(nelx+1)*(nely+1);
K = sparse(ndof, ndof); F = sparse(ndof, 1); U = zeros(ndof, 1);
for elx = 1:nelx
  for ely = 1:nely
    n1 = (nely+1)*(elx-1)+ely;
    n2 = (nely+1)* elx   +ely;
    edof = [2*n1-1; 2*n1; 2*n2-1; 2*n2; 2*n2+1; 2*n2+2; 2*n1+1; 2*n1+2];
    K(edof,edof) = K(edof,edof) + x(ely,elx)^penal*KE;
  end
end
% LOADS AND SUPPORTS (HALF MBB-BEAM)
F(2,1) = -1;
fixeddofs = union(1:2:2*(nely+1), ndof);
freedofs  = setdiff(1:ndof, fixeddofs);
U(freedofs,:) = K(freedofs,freedofs) \ F(freedofs,:);
U(fixeddofs,:) = 0;
end

function KE = lk
E = 1.; nu = 0.3;
k = [ 1/2-nu/6   1/8+nu/8 -1/4-nu/12 -1/8+3*nu/8 ...
     -1/4+nu/12 -1/8-nu/8  nu/6       1/8-3*nu/8];
KE = E/(1-nu^2)*[ k(1) k(2) k(3) k(4) k(5) k(6) k(7) k(8)
                  k(2) k(1) k(8) k(7) k(6) k(5) k(4) k(3)
                  k(3) k(8) k(1) k(6) k(7) k(4) k(5) k(2)
                  k(4) k(7) k(6) k(1) k(8) k(3) k(2) k(5)
                  k(5) k(6) k(7) k(8) k(1) k(2) k(3) k(4)
                  k(6) k(5) k(4) k(3) k(2) k(1) k(8) k(7)
                  k(7) k(4) k(5) k(2) k(3) k(8) k(1) k(6)
                  k(8) k(3) k(2) k(5) k(4) k(7) k(6) k(1)];
end