%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar



close all;
clc;
%Objective Function

function f = objective_beam(x)
    % x(1) = t_b
    % x(2) = t_w
    
    % Constants
    b = 0.125;
    h = 0.25; 
    f = 2 * b * x(1) + h * x(2);
end

 
%Constrinats Function

function [c, ceq] = constraints_beam(x)
    % x(1) = t_b
    % x(2) = t_w
    
    % Constants
    P = 100000;  % N
    L = 1.0;     % m
    h = 0.25;    % m
    b = 0.125;   % m
    sigma_yield = 200e6; % Pa
    tau_yield = 116e6;   % Pa
    
    % Non-linear inequality constraints (c <= 0)
    
    % Calculate I
    I = (h^3/12)*x(2) + (b/6)*x(1)^3 + (h^2*b/2)*x(1);
    
    % g1: Axial stress constraint
    c(1) = (P * L * h) / (2 * I) - sigma_yield;
    
    % g2: Shear stress constraint
    c(2) = (1.5 * P) / (h * x(2)) - tau_yield;
    
    % No non-linear equality constraints
    ceq = [];
end


% Set a starting guess (10 mm for both)
x0 = [0.01; 0.01];

% Bounds (thicknesses must be positive)
lb = [0; 0];
ub = [inf; inf];

% No linear constraints
A = [];
b = [];
Aeq = [];
beq = [];

options = optimoptions('fmincon', 'Algorithm', 'active-set', ...
    'MaxFunctionEvaluations', 200000, ...
    'MaxIterations', 500000, 'ConstraintTolerance', 1e-10);

% Run fmincon
[x_opt, fval] = fmincon(@objective_beam, x0, A, b, Aeq, beq, lb, ub, @constraints_beam,options);

% --- Display Results ---

disp(' ');
disp('Optimal Values (in millimeters):');
fprintf('Optimal t_b: %.2f mm\n', x_opt(1) * 1000);
fprintf('Optimal t_w: %.2f mm\n', x_opt(2) * 1000);


% --- Graphical Verification Plot ---
figure;
hold on;
grid on;

% Define ranges for tb and tw (in mm)
tb_plot = linspace(0, 25, 100); % 0 to 25 mm
tw_plot = linspace(0, 25, 100); % 0 to 25 mm

% --- Plot Constraint 1 Boundary (Axial Stress) ---
% 0.00423177 * tb + 0.00130208 * tw = 6.25e-5
% Solve for tw:
P = 100000;  % N
L = 1.0;     % m
h = 0.25;    % m
b = 0.125;   % m
sigma_yield = 200e6; % Pa

% Calculate the required I at the boundary
I_boundary = (P * L * h) / (2 * sigma_yield); % This value is 6.25e-5

% Convert tb_plot (mm) to meters for the formula
tb_plot_m = tb_plot / 1000; 

% Solve for tw (in meters) along the boundary
% tw = ( I_boundary - (b/6)*tb^3 - (h^2*b/2)*tb ) / (h^3/12)
numerator = I_boundary - (b/6) * tb_plot_m.^3 - (h^2 * b / 2) * tb_plot_m;
denominator = (h^3 / 12);
tw_g1 = numerator / denominator; % This is tw in meters

% Plot tw in mm
plot(tb_plot, tw_g1 * 1000, 'r-', 'LineWidth', 2, 'DisplayName', 'g_1 (Axial Stress)');

% --- Plot Constraint 2 Boundary (Shear Stress) ---
% tw = 0.0051724 m = 5.1724 mm
tw_g2 = 5.1724;
plot(tb_plot, ones(size(tb_plot)) * tw_g2, 'b-', 'LineWidth', 2, 'DisplayName', 'g_2 (Shear Stress)');

% --- Plot Objective Contours ---
[TB, TW] = meshgrid(tb_plot, tw_plot);
F = 0.25 * (TB/1000) + 0.25 * (TW/1000); % Objective function
contour(TB, TW, F, 20, 'k--', 'DisplayName', 'Objective f(x)');

% --- Shade the Feasible Region ---
% We need tw >= tw_g1 AND tw >= tw_g2
tw_fill = max(tw_g1 * 1000, tw_g2);
fill_x = [tb_plot, fliplr(tb_plot)];
fill_y = [tw_fill, 25 * ones(size(tw_fill))];
fill(fill_x, fill_y, 'g', 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', 'Feasible Region');

% --- Plot the Optimal Point ---
plot(x_opt(1) * 1000, x_opt(2) * 1000, 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'y', 'DisplayName', 'Optimum');

% --- Format the Plot ---
xlabel('Flange Thickness t_b (mm)');
ylabel('Web Thickness t_w (mm)');
title('I-Beam Optimization - Graphical Solution');
legend('show', 'Location', 'northeast');
axis([0 25 0 25]);
hold off;