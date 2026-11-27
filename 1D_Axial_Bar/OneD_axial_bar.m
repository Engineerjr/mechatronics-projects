%% 1D Axial Bar Finite Element Analysis (FEA)
% Solves for nodal displacements and elemental axial stresses for a bar
% subjected to point loads and distributed axial loads.
clear; clc; close all;

%% 1. Problem Definition (Stepped Bar Example)
% Define nodes along the length of the bar (in meters)
x = linspace(0, 2, 21); % 21 nodes -> 20 elements (2.0 m total length)
num_nodes = length(x);
num_elems = num_nodes - 1;

% Material & Geometric Properties per Element
E = zeros(num_elems, 1); % Young's Modulus (Pa)
A = zeros(num_elems, 1); % Cross-sectional Area (m^2)
q = zeros(num_elems, 1); % Distributed axial load (N/m)

for e = 1:num_elems
    x_mid = 0.5 * (x(e) + x(e+1));
    if x_mid <= 1.0
        % First half: Steel, larger cross-section
        E(e) = 200e9;      % 200 GPa
        A(e) = 0.02;       % 0.02 m^2
        q(e) = 5000;       % 5 kN/m distributed load
    else
        % Second half: Aluminum, smaller cross-section
        E(e) = 70e9;       % 70 GPa
        A(e) = 0.01;       % 0.01 m^2
        q(e) = 0;          % No distributed load
    end
end

% Point Loads (in Newtons)
F_point = zeros(num_nodes, 1);
F_point(end) = 15000; % 15 kN tensile load at the free right end (x = 2m)

% Boundary Conditions (Fixed supports: [node_index, prescribed_displacement])
fixed_dofs = [1, 0];  % Fixed at the left end (Node 1, u = 0)

%% 2. Global Stiffness Matrix & Force Vector Assembly
K_global = zeros(num_nodes, num_nodes);
F_global = F_point;

for e = 1:num_elems
    L_e = x(e+1) - x(e); % Element length
    
    % Local Stiffness Matrix (2x2)
    k_local = (E(e) * A(e) / L_e) * [ 1, -1;
                                     -1,  1];
                                 
    % Consistent Nodal Force Vector from distributed load q(e)
    f_dist = (q(e) * L_e / 2) * [1; 1];
    
    % Assemble into global system
    dofs = [e, e+1];
    K_global(dofs, dofs) = K_global(dofs, dofs) + k_local;
    F_global(dofs) = F_global(dofs) + f_dist;
end

%% 3. Apply Boundary Conditions & Solve
all_dofs = 1:num_nodes;
prescribed_nodes = fixed_dofs(:, 1);
free_dofs = setdiff(all_dofs, prescribed_nodes);

% Initialize displacement vector with prescribed values
U = zeros(num_nodes, 1);
U(prescribed_nodes) = fixed_dofs(:, 2);

% Partition system and solve for unknown displacements
F_reduced = F_global(free_dofs) - K_global(free_dofs, prescribed_nodes) * U(prescribed_nodes);
U(free_dofs) = K_global(free_dofs, free_dofs) \ F_reduced;

% Calculate support reactions
Reactions = K_global * U - F_global;

%% 4. Post-Processing: Strain & Stress Calculation
strain = zeros(num_elems, 1);
stress = zeros(num_elems, 1);

for e = 1:num_elems
    L_e = x(e+1) - x(e);
    % Strain: eps = du/dx = (u2 - u1) / L_e
    strain(e) = (U(e+1) - U(e)) / L_e;
    % Stress: sigma = E * eps
    stress(e) = E(e) * strain(e);
end

%% 5. Display Summary Results
fprintf('Max Axial Deformation: %.4f mm\n', max(U)*1000);
fprintf('Max Axial Stress:      %.2f MPa\n', max(stress)/1e6);
fprintf('Reaction at Node 1:    %.2f kN\n', Reactions(1)/1000);

%% 6. Visualization
figure('Name', '1D Axial Bar Analysis', 'Color', 'w', 'Position', [100, 100, 800, 600]);

% Subplot 1: Axial Deformation (Displacement) Distribution
subplot(2, 1, 1);
plot(x, U * 1000, '-o', 'LineWidth', 2, 'MarkerSize', 5, 'Color', [0 0.4470 0.7410]);
grid on;
title('Axial Deformation Distribution $u(x)$', 'Interpreter', 'latex', 'FontSize', 13);
xlabel('Position along bar, $x$ (m)', 'Interpreter', 'latex', 'FontSize', 11);
ylabel('Displacement, $u$ (mm)', 'Interpreter', 'latex', 'FontSize', 11);

% Subplot 2: Axial Stress Distribution (Piecewise Constant per Element)
subplot(2, 1, 2);
% Create step coordinates so constant element stresses plot cleanly
x_stress = repelem(x, 2);
x_stress = x_stress(2:end-1);
sigma_plot = repelem(stress / 1e6, 2); % Convert Pa to MPa

plot(x_stress, sigma_plot, 'LineWidth', 2, 'Color', [0.8500 0.3250 0.0980]);
grid on;
title('Axial Stress Distribution $\sigma(x)$', 'Interpreter', 'latex', 'FontSize', 13);
xlabel('Position along bar, $x$ (m)', 'Interpreter', 'latex', 'FontSize', 11);
ylabel('Axial Stress, $\sigma$ (MPa)', 'Interpreter', 'latex', 'FontSize', 11);
ylim([0, max(sigma_plot)*1.15]);