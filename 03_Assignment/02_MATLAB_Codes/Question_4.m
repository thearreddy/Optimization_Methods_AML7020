%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar


close all;
clc;

function f = objective_truss(x)
    % x(1) = Ao
    % x(2) = Am
    
    % From f(x) = 1350 * (2*sqrt(2)*x(1) + x(2))
    f = 3818.377 * x(1) + 1350 * x(2);
end

function [c, ceq] = constraints_truss(x)
    % x(1) = Ao
    % x(2) = Am

    % --- Constants ---
    P_cos = 286788.2;  % P*cos(55)
    P_sin = 409576.0;  % P*sin(55)
    sigma_yield = 100e6;  % 100 MPa
    A_min = 1e-4;       % 1 cm^2
    Cb = 1.1519e11;     % Buckling Constant (pi^2*E*beta / (2*l^2))

    Ao = x(1);
    Am = x(2);

    % --- Check for division by zero ---
    if Ao <= 0 || Am <= 0
        c = 1e10 * ones(7,1); % Penalize heavily
        ceq = [];
        return;
    end


    den_common = Ao + sqrt(2) * Am;
    s1 = (1/sqrt(2)) * (P_cos/Ao + P_sin/den_common);
    s2 = (sqrt(2) * P_sin) / den_common;
    s3 = (1/sqrt(2)) * (P_sin/den_common - P_cos/Ao);

    % --- Non-linear inequality constraints (c <= 0) ---
    c(1) = A_min - Ao;         % g1: Area
    
    c(2) = abs(s1) - sigma_yield;  % g2: Stress Bar 1
    c(3) = abs(s2) - sigma_yield;  % g3: Stress Bar 2
    c(4) = abs(s3) - sigma_yield;  % g4: Stress Bar 3
    
    c(5) = -s1 - Cb * Ao;      % g5: Buckling Bar 1
    c(6) = -s2 - Cb * Am;      % g6: Buckling Bar 2
    c(7) = -s3 - Cb * Ao;      % g7: Buckling Bar 3
    c(8) = A_min - Am;
    % No non-linear equality constraints
    ceq = [];
end

% Starting guess (e.g., 5 cm^2)
x0 = [5e-4; 5e-4]; 

% Lower bounds (areas must be positive)
lb = [0; 0];
ub = [inf; inf];

% No linear constraints
A = [];
b = [];
Aeq = [];
beq = [];

options = optimoptions('fmincon', 'Algorithm', 'sqp');

[x_opt, fval, exitflag, output] = fmincon(@objective_truss, x0, A, b, Aeq, beq, lb, ub, @constraints_truss, options);

disp('Optimal Design Variables:');
fprintf('Optimal Ao: %.6f m^2 (%.2f cm^2)\n', x_opt(1), x_opt(1)*1e4);
fprintf('Optimal Am: %.6f m^2 (%.2f cm^2)\n', x_opt(2), x_opt(2)*1e4);
fprintf('Minimum Mass: %.4f kg\n', fval);
