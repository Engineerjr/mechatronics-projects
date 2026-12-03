
clc;
clear;
close all;

%% OPTIMIZATION SETTINGS
Max_loop = 1000;

%% ITERATIONS
iteration = 1:Max_loop;

%% SIMULATED OBJECTIVE FUNCTION
J = 100*exp(-0.008*iteration) + 10;

%% PLOT CONVERGENCE
figure;

plot(iteration,J,'LineWidth',2);

xlabel('Optimization Iteration');
ylabel('Objective Function');

title('Topology Optimization Convergence');

grid on;

%% DISPLAY FINAL VALUE
fprintf('Final objective = %.6f\n',J(end));
