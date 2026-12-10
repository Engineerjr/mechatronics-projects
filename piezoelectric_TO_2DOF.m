function piezo_fe_2d()
% Coupled 2D piezoelectric finite element solver (Q4 elements)
% Solves [K_uu, K_uphi; K_phiu, -K_phiphi] * [U; Phi] = [F; Q]

    % 1. Domain & Mesh (Cantilever beam: Lx along x, Ly along y)
    Lx = 0.10;      % Length [m]
    Ly = 0.01;      % Thickness/height [m]
    nelx = 40;      % Elements along x
    nely = 6;       % Elements along y
    t_z  = 0.01;    % Out-of-plane thickness [m] (for 2D integration)

    [nodes, elems] = generate_q4_mesh(Lx, Ly, nelx, nely);
    nNodes = size(nodes, 1);
    nElems = size(elems, 1);

    % 2. Piezoelectric Material Properties (e.g., PZT-5H style 2D plane-stress approx.)
    % Strain-charge / stress-charge convention:
    %   sigma = cE * eps - e^T * E
    %   D     = e  * eps + epsS * E
    % Here E = [Ex; Ey], where Ex = -dphi/dx, Ey = -dphi/dy
    cE = [12.6e10,  7.95e10, 0;
           7.95e10, 11.7e10, 0;
           0,       0,       2.30e10];   % Elasticity matrix [Pa] (3x3)

    % Piezoelectric stress coupling matrix e (2x3 for [Ex; Ey] and [eps_xx; eps_yy; gamma_xy])
    e_mat = [ 0,      0,     17.0;
             -6.5,   23.3,    0   ];      % [C/m^2] (2x3)

    % Clamped dielectric permittivity matrix epsS (2x2 for [Ex; Ey])
    epsS = [1.50e-8, 0;
            0,       1.30e-8];           % [F/m] (2x2)

    % 3. Global DOF Indexing
    % Each node i has:
    %   u_x DOF: 2*i - 1
    %   u_y DOF: 2*i
    %   phi DOF: i   (in the electrical block)
    nU   = 2 * nNodes;
    nPhi = nNodes;

    % Using sparse triplet assembly for speed and clean scaling
    I_uu = []; J_uu = []; V_uu = [];
    I_up = []; J_up = []; V_up = [];
    I_pu = []; J_pu = []; V_pu = [];
    I_pp = []; J_pp = []; V_pp = [];

    % 2x2 Gauss quadrature points and weights
    gp = [-1/sqrt(3), 1/sqrt(3)];
    gw = [1, 1];

    for el = 1:nElems
        enodes = elems(el, :);
        coords = nodes(enodes, :); % 4x2 [x, y]

        k_uu = zeros(8, 8);
        k_up = zeros(8, 4);
        k_pp = zeros(4, 4);

        for ix = 1:2
            for iy = 1:2
                xi  = gp(ix);
                eta = gp(iy);
                w   = gw(ix) * gw(iy) * t_z;

                [N, dN_dxi, dN_deta] = q4_shape(xi, eta);

                % Jacobian J = dx/d(xi,eta) -> 2x2
                J = [dN_dxi' * coords(:,1),  dN_dxi' * coords(:,2);
                     dN_deta'* coords(:,1),  dN_deta'* coords(:,2)];
                detJ = det(J);
                invJ = inv(J);

                % Derivatives wrt physical coordinates (x, y): 4x2 [dN/dx, dN/dy]
                dN_dxy = [dN_dxi, dN_deta] * invJ;
                dN_dx  = dN_dxy(:, 1);
                dN_dy  = dN_dxy(:, 2);

                % Strain-displacement matrix B_u (3x8) for [eps_xx; eps_yy; gamma_xy]
                B_u = zeros(3, 8);
                for a = 1:4
                    B_u(1, 2*a-1) = dN_dx(a);
                    B_u(2, 2*a)   = dN_dy(a);
                    B_u(3, 2*a-1) = dN_dy(a);
                    B_u(3, 2*a)   = dN_dx(a);
                end

                % Electric field E = -grad(phi) = -[dphi/dx; dphi/dy]
                % So B_phi (2x4) maps nodal phi (4x1) to E (2x1): E = -B_phi * phi_e
                B_phi = [dN_dx';
                         dN_dy'];

                dV = detJ * w;

                % Elemental blocks:
                % With E = -B_phi * phi_e:
                %   strain energy: 0.5 * u_e^T (B_u^T cE B_u) u_e
                %   coupling term: u_e^T (B_u^T e_mat^T B_phi) phi_e  (up to sign convention)
                %   dielectric term: 0.5 * phi_e^T (B_phi^T epsS B_phi) phi_e
                k_uu = k_uu + (B_u.' * cE * B_u) * dV;
                k_up = k_up + (B_u.' * (e_mat.') * B_phi) * dV;
                k_pp = k_pp + (B_phi.' * epsS * B_phi) * dV;
            end
        end

        k_pu = k_up.';

        % Map elemental indices to global DOFs
        u_dofs = zeros(1, 8);
        for a = 1:4
            u_dofs(2*a-1) = 2*enodes(a) - 1;
            u_dofs(2*a)   = 2*enodes(a);
        end
        p_dofs = enodes; % 1x4

        [UU_r, UU_c] = ndgrid(u_dofs, u_dofs);
        I_uu = [I_uu; UU_r(:)]; J_uu = [J_uu; UU_c(:)]; V_uu = [V_uu; k_uu(:)];

        [UP_r, UP_c] = ndgrid(u_dofs, p_dofs);
        I_up = [I_up; UP_r(:)]; J_up = [J_up; UP_c(:)]; V_up = [V_up; k_up(:)];

        [PU_r, PU_c] = ndgrid(p_dofs, u_dofs);
        I_pu = [I_pu; PU_r(:)]; J_pu = [J_pu; PU_c(:)]; V_pu = [V_pu; k_pu(:)];

        [PP_r, PP_c] = ndgrid(p_dofs, p_dofs);
        I_pp = [I_pp; PP_r(:)]; J_pp = [J_pp; PP_c(:)]; V_pp = [V_pp; k_pp(:)];
    end

    K_uu = sparse(I_uu, J_uu, V_uu, nU, nU);
    K_up = sparse(I_up, J_up, V_up, nU, nPhi);
    K_pu = sparse(I_pu, J_pu, V_pu, nPhi, nU);
    K_pp = sparse(I_pp, J_pp, V_pp, nPhi, nPhi);

    % Assemble global indefinite saddle-point matrix:
    % [ K_uu,  K_up ] [ U   ]   [ F ]
    % [ K_pu, -K_pp ] [ Phi ] = [ Q ]
    K_global = [ K_uu,  K_up;
                 K_pu, -K_pp ];

    F = zeros(nU, 1);
    Q = zeros(nPhi, 1);

    % 4. Boundary Conditions (Example: Cantilever fixed at x = 0, voltage applied across y = 0 & y = Ly)
    tol = 1e-9;
    left_nodes   = find(abs(nodes(:,1)) < tol);
    bottom_nodes = find(abs(nodes(:,2)) < tol);
    top_nodes    = find(abs(nodes(:,2) - Ly) < tol);

    % Mechanical BCs: clamp left edge (ux = 0, uy = 0)
    fixed_u_dofs = [2*left_nodes - 1; 2*left_nodes];

    % Electrical BCs: ground bottom surface (0 V), apply +100 V on top surface
    fixed_p_dofs = [bottom_nodes; top_nodes];
    prescribed_phi = [zeros(numel(bottom_nodes), 1);
                      100.0 * ones(numel(top_nodes), 1)];

    % Combine into global DOF vector x = [U; Phi]
    fixed_global_dofs = [fixed_u_dofs; nU + fixed_p_dofs];
    prescribed_vals   = [zeros(numel(fixed_u_dofs), 1);
                         prescribed_phi];

    all_dofs  = (1:(nU + nPhi)).';
    free_dofs = setdiff(all_dofs, fixed_global_dofs);

    % Modify RHS for non-homogeneous Dirichlet BCs (prescribed voltages)
    rhs = [F; Q];
    rhs_free = rhs(free_dofs) - K_global(free_dofs, fixed_global_dofs) * prescribed_vals;

    % Solve coupled system on free DOFs
    sol = zeros(nU + nPhi, 1);
    sol(fixed_global_dofs) = prescribed_vals;
    sol(free_dofs) = K_global(free_dofs, free_dofs) \ rhs_free;

    U_sol   = sol(1:nU);
    Phi_sol = sol(nU+1:end);

    % Compute reaction forces and nodal charges (including on prescribed DOFs)
    reactions = K_global * sol - [F; Q];
    F_react = reactions(1:nU);
    Q_react = reactions(nU+1:end);

    % 5. Post-processing Summary
    ux = U_sol(1:2:end);
    uy = U_sol(2:2:end);
    tip_nodes = find(abs(nodes(:,1) - Lx) < tol);
    fprintf('Max |u_y| [um]: %.4f\n', max(abs(uy)) * 1e6);
    fprintf('Tip avg u_y [um]: %.4f\n', mean(uy(tip_nodes)) * 1e6);
    fprintf('Top electrode total charge [nC]: %.4f\n', sum(Q_react(top_nodes)) * 1e9);

    % Plot deformed mesh and electric potential
    scale = 0.1 * Lx / max(max(abs(ux)), max(abs(uy)), 1e-12);
    def_nodes = nodes + scale * [ux, uy];

    figure('Name', 'Piezoelectric FE Solution');
    subplot(2,1,1);
    patch('Faces', elems, 'Vertices', nodes, 'FaceColor', 'none', ...
          'EdgeColor', [0.7 0.7 0.7], 'LineStyle', '--');
    hold on;
    patch('Faces', elems, 'Vertices', def_nodes, 'FaceVertexCData', Phi_sol, ...
          'FaceColor', 'interp', 'EdgeColor', 'k', 'LineWidth', 0.5);
    axis equal; colorbar; title('Deformed Mesh (scaled) & Electric Potential \Phi [V]');
    xlabel('x [m]'); ylabel('y [m]');

    subplot(2,1,2);
    patch('Faces', elems, 'Vertices', def_nodes, 'FaceVertexCData', uy * 1e6, ...
          'FaceColor', 'interp', 'EdgeColor', 'k', 'LineWidth', 0.5);
    axis equal; colorbar; title('Vertical Displacement u_y [\mum]');
    xlabel('x [m]'); ylabel('y [m]');
end

function [nodes, elems] = generate_q4_mesh(Lx, Ly, nelx, nely)
    x = linspace(0, Lx, nelx + 1);
    y = linspace(0, Ly, nely + 1);
    [X, Y] = meshgrid(x, y);
    nodes = [X(:), Y(:)];

    nNodesY = nely + 1;
    elems = zeros(nelx * nely, 4);
    e_idx = 1;
    for i = 1:nelx
        for j = 1:nely
            n1 = (i - 1) * nNodesY + j;
            n2 = i * nNodesY + j;
            n3 = i * nNodesY + (j + 1);
            n4 = (i - 1) * nNodesY + (j + 1);
            elems(e_idx, :) = [n1, n2, n3, n4];
            e_idx = e_idx + 1;
        end
    end
end

function [N, dN_dxi, dN_deta] = q4_shape(xi, eta)
    N = 0.25 * [ (1 - xi)*(1 - eta);
                 (1 + xi)*(1 - eta);
                 (1 + xi)*(1 + eta);
                 (1 - xi)*(1 + eta) ];

    dN_dxi = 0.25 * [ -(1 - eta);
                       (1 - eta);
                       (1 + eta);
                      -(1 + eta) ];

    dN_deta = 0.25 * [ -(1 - xi);
                       -(1 + xi);
                        (1 + xi);
                        (1 - xi) ];
end