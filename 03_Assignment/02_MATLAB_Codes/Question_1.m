%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar

clc;

function f = objective_function(x)
    rho = 7500;
    
    % Design Variables taken as input to the function
    d = x(1);
    w = x(2);
    omega = x(3);
    
    % Objective Function - Total Rotational Kinetic Energy
    f = -(rho * pi / 64) * d^4 * w * omega^2;
end

function [c, ceq] = nonlinear_constraints(x)
    % Constants
    rho = 7500;
    nu = 0.3;
    sigma_max = 400e6; % Pa
    m_max = 75;        % kg
        
    % Design Variables
    d = x(1);
    w = x(2);
    omega = x(3);
    
    % Non-linear inequality constraints (c <= 0)
    
    % Mass constraint
    c(1) = (rho * pi / 4) * d^2 * w - m_max;
    
    % Stress constraint
    stress_factor = rho * ((3 + nu) / 8);
    c(2) = stress_factor * d^2 * omega^2 - sigma_max;
    
    % No non-linear equality constraints
    ceq = [];
end


% Starting point
x0 = [0.16; 0.025; 12.5];

% Bounds
lb = [0; 0; 0];
ub = [1; inf; 800];

% No linear constraints (A, b, Aeq, beq)
A = [];
b = [];
Aeq = [];
beq = [];

options = optimoptions('fmincon', 'Algorithm', 'sqp', ...
    'MaxFunctionEvaluations', 200000, ...
    'MaxIterations', 500000);
% Run fmincon
[x_opt, fval] = fmincon(@objective_function, x0, A, b, Aeq, beq, lb, ub, @nonlinear_constraints);

% Display results
disp('Optimal Design Variables:');
fprintf('Diameter (d): %.4f m\n', x_opt(1));
fprintf('Width (w):    %.4f m\n', x_opt(2));
fprintf('Speed (omega):  %.4f rad/s\n', x_opt(3));
fprintf('Max Energy (E): %.4f Joules\n', -fval);




