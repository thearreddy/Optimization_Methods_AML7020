%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar


clc;
close all;

function f = objective_crane(x)
    % Design Vector:
    % x(1) = l1
    % x(2) = l4
    % x(3) = beta1 (radians)
    % x(4) = beta2 (radians)

    l3 = 10; % m, jib length
    
    % Discretize the operational angle alpha (in radians)
    alpha_rad = deg2rad(linspace(34, 75, 50));

    l1 = x(1);
    l4 = x(2);
    beta1_rad = x(3);
    beta2_rad = x(4);

    
    % Check for division by zero
    sin_b2 = sin(beta2_rad);
    if abs(sin_b2) < 1e-8
        f = 1e30; % Return a large penalty
        return;
    end

    % Calculate each part of the z formula (vectorized)
    term_R_height = l3 .* sin(alpha_rad);
    term_BR = sqrt(l1^2 + l3^2 - 2*l1*l3 .* cos(beta1_rad - alpha_rad));
    
    term_PQ = l4 / sin_b2;
    
    term_BQ = sqrt(l1^2 + term_PQ^2 - 2*l1*term_PQ .* cos(beta1_rad - beta2_rad - alpha_rad));
    
    % Total z vector
    z_vec = term_R_height + term_BR + term_BQ + term_PQ;

    % --- Objective Function: min(max(z) - min(z)) ---
    f = max(z_vec) - min(z_vec);
end

% 1. Set Starting Point (a feasible guess)
% x = [l1, l4, beta1, beta2]
x0 = [5; 2; deg2rad(90); deg2rad(45)]; 

% 2. Define Bounds
% lb = [l1, l4, beta1, beta2]
lb = [1e-6; 1e-6; deg2rad(75); deg2rad(1)]; 
ub = [inf; inf; deg2rad(180); deg2rad(105)];

% 3. No linear (A,b,Aeq,beq) or nonlinear (nonlcon) constraints
A = [];
b = [];
Aeq = [];
beq = [];
nonlcon = []; % No nonlinear constraint function needed

% 4. Set Options
options = optimoptions('fmincon', 'Algorithm', 'sqp', ...
    MaxFunctionEvaluations=5000,MaxIterations=5000);


% 5. Run Optimization
[x_opt, fval] = fmincon(@objective_crane, x0, A, b, Aeq, beq, lb, ub, nonlcon, options);

% 6. Display Results
disp('Optimal Configuration:');
fprintf('l1 (link AB):    %.4f m\n', x_opt(1));
fprintf('l4 (link AP):    %.4f m\n', x_opt(2));
fprintf('beta1 (angle):   %.4f deg\n', rad2deg(x_opt(3)));
fprintf('beta2 (angle):   %.4f deg\n', rad2deg(x_opt(4)));
disp('-------------------------------------');
fprintf('Minimum change in z: %.4f m  (%.2f mm)\n', fval, fval*1000);