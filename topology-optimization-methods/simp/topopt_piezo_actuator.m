function top_piezo_actuator(nelx, nely, volfrac, penal, rmin, V_app, out_dof)
% Educational 2D SIMP piezoelectric actuator topology optimization
% nelx, nely : number of elements in x and y
% volfrac     : volume fraction limit (0 < volfrac <= 1)
% penal       : SIMP penalty exponent (e.g., 3)
% rmin        : density filter radius in element lengths
% V_app       : applied electric potential difference (V)
% out_dof     : global mechanical DOF where output displacement is maximized

% Material parameters (representative PZT-like 2D plane-stress values)
E0 = 60e9;          % Elastic modulus (Pa)
nu = 0.3;           % Poisson's ratio
e31 = -6.5;         % Piezoelectric stress constant (C/m^2)
e33 = 15.1;         % Piezoelectric stress constant (C/m^2)
eps0 = 8.854e-12;   % Vacuum permittivity (F/m)
eps33 = 1300*eps0;  % Permittivity (F/m)
h_elem = 1e-3;      % Element thickness / layer height (m)

% Element stiffness (ke), coupling (kc), and permittivity (kp) for unit square
[ke, kc, kp] = piezo_elem_matrices(E0, nu, e31, e33, eps33, h_elem);

% DOFs: 2 mechanical (u,v) + 1 electric potential (phi) per node = 3 DOFs/node
nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
edofVec = reshape(3*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
edofMat = repmat(edofVec,1,12) + repmat([0 1 2 3*nely+[3 4 5 6 7 8] 3 4 5], nelx*nely, 1);

% Assemble global triplet indices (12 local DOFs per element)
iK = kron(edofMat, ones(12,1))';
jK = kron(edofMat, ones(1,12))';
ndof = 3*(nely+1)*(nelx+1);

% Boundary conditions: fixed left edge (u=v=0), grounded bottom (phi=0), voltage top (phi=V_app)
fixed_u = 3*(nodenrs(:,1)-1) + 1;
fixed_v = 3*(nodenrs(:,1)-1) + 2;
phi_bot = 3*(nodenrs(end,:) - 1) + 3;
phi_top = 3*(nodenrs(1,:)   - 1) + 3;

fixed_dofs = unique([fixed_u(:); fixed_v(:); phi_bot(:); phi_top(:)]);
all_dofs = 1:ndof;
free_dofs = setdiff(all_dofs, fixed_dofs);

% Prescribed potential vector
U = zeros(ndof, 1);
U(phi_top) = V_app;

% Adjoint (dummy) load vector to maximize displacement u(out_dof)
L = zeros(ndof, 1);
L(out_dof) = 1.0;

% Density filter weights
[H, Hs] = build_filter(nelx, nely, rmin);

% Initialize design variables
x = repmat(volfrac, nely, nelx);
xPhys = x;
loop = 0; change = 1.0;

% Local 12x12 element matrix template combining [Kuu, Kuk; Kku, -Kpp]
Ke_base = [ke(1:8,1:8), kc(1:8,:); kc(1:8,:)', -kp];

while change > 0.01 && loop < 150
    loop = loop + 1;
    x_old = x;

    % Assemble global system matrix K_sys * U = F_ext
    sK = zeros(144, nelx*nely);
    for el = 1:nelx*nely
        [ey, ex] = ind2sub([nely, nelx], el);
        rho = xPhys(ey, ex)^penal;
        % Penalize mechanical stiffness and coupling with rho^penal, permittivity linearly/mildly
        scale_mat = diag([rho*ones(1,8), rho*ones(1,4)]);
        Ke_el = scale_mat * Ke_base * scale_mat';
        sK(:, el) = Ke_el(:);
    end
    K_sys = sparse(iK(:), jK(:), sK(:), ndof, ndof);

    % Solve state equation for free DOFs with prescribed potential U(phi_top)=V_app
    rhs = -K_sys(:, fixed_dofs) * U(fixed_dofs);
    U(free_dofs) = K_sys(free_dofs, free_dofs) \ rhs(free_dofs);

    % Solve adjoint equation: K_sys^T * lambda = L
    lambda = zeros(ndof, 1);
    lambda(free_dofs) = K_sys(free_dofs, free_dofs)' \ L(free_dofs);

    % Objective: output displacement u(out_dof) = L^T * U
    obj = L' * U;

    % Sensitivity analysis d(obj)/dxPhys = -lambda^T * (dK_sys/dxPhys) * U
    dc = zeros(nely, nelx);
    for el = 1:nelx*nely
        [ey, ex] = ind2sub([nely, nelx], el);
        d_rho = penal * xPhys(ey, ex)^(penal - 1);
        dKe = d_rho * Ke_base;
        ed_u = U(edofMat(el, :));
        ed_l = lambda(edofMat(el, :));
        dc(ey, ex) = -(ed_l' * dKe * ed_u);
    end

    % Filter sensitivities and volumes
    dc = H * (xPhys(:) .* dc(:)) ./ Hs ./ max(1e-3, xPhys(:));
    dc = reshape(dc, nely, nelx);
    dv = reshape(H * ones(nelx*nely, 1) ./ Hs, nely, nelx);

    % Optimality Criteria (OC) update (maximizing obj -> minimize -obj)
    x = oc_update(x, -dc, dv, volfrac);
    xPhys = reshape(H * x(:) ./ Hs, nely, nelx);

    change = max(abs(x(:) - x_old(:)));
    fprintf('It.:%3d  Disp:%11.4e  Vol:%6.3f  ch.:%6.3f\n', ...
        loop, obj, mean(xPhys(:)), change);

    colormap(gray); imagesc(1 - xPhys); axis equal off; drawnow;
end
end

function xnew = oc_update(x, dc, dv, volfrac)
l1 = 0; l2 = 1e9; move = 0.2;
while (l2 - l1) / (l1 + l2) > 1e-6
    lmid = 0.5 * (l2 + l1);
    xnew = max(0.001, max(x - move, min(1.0, min(x + move, x .* sqrt(-dc ./ dv / lmid)))));
    if sum(xnew(:)) > volfrac * numel(x)
        l1 = lmid;
    else
        l2 = lmid;
    end
end
end

function [H, Hs] = build_filter(nelx, nely, rmin)
nfilter = nelx * nely * (2*(ceil(rmin)-1)+1)^2;
iH = zeros(nfilter,1); jH = zeros(nfilter,1); sH = zeros(nfilter,1);
cc = 0;
for i = 1:nelx
    for j = 1:nely
        row = (i-1)*nely + j;
        for k = max(i-ceil(rmin),1):min(i+ceil(rmin),nelx)
            for l = max(j-ceil(rmin),1):min(j+ceil(rmin),nely)
                col = (k-1)*nely + l;
                fac = rmin - sqrt((i-k)^2 + (j-l)^2);
                if fac > 0
                    cc = cc + 1;
                    iH(cc) = row; jH(cc) = col; sH(cc) = fac;
                end
            end
        end
    end
end
H = sparse(iH(1:cc), jH(1:cc), sH(1:cc));
Hs = sum(H, 2);
end

function [ke, kc, kp] = piezo_elem_matrices(E, nu, e31, e33, eps33, h)
% Plane-stress elasticity matrix C
C = (E/(1-nu^2)) * [1 nu 0; nu 1 0; 0 0 (1-nu)/2];
% Simplified 2D piezoelectric coupling B_u^T * e * B_phi and dielectric B_phi^T * eps * B_phi
gp = [-1/sqrt(3), 1/sqrt(3)];
ke = zeros(8,8); kc = zeros(8,4); kp = zeros(4,4);
for ix = 1:2
    for iy = 1:2
        xi = gp(ix); eta = gp(iy);
        dN_dxi  = 0.25*[-(1-eta),  (1-eta), (1+eta), -(1+eta)];
        dN_deta = 0.25*[-(1-xi),  -(1+xi),  (1+xi),  (1-xi)];
        dN = [dN_dxi; dN_deta];
        Bu = zeros(3,8);
        Bu(1,1:2:7) = dN(1,:);
        Bu(2,2:2:8) = dN(2,:);
        Bu(3,1:2:7) = dN(2,:);
        Bu(3,2:2:8) = dN(1,:);
        e_mat = [e31; e33; 0];
        Bphi = dN(2,:)/h;
        ke = ke + (Bu' * C * Bu) * h;
        kc = kc + (Bu' * e_mat * Bphi) * h;
        kp = kp + (Bphi' * eps33 * Bphi) * h;
    end
end
end
