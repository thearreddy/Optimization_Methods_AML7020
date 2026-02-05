%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar



clc;
clear;
close all;

function mass = objective_function(A)

    % --- Constants ---
    rho = 2700; % kg/m^3 (Aluminum)
    l = 1; % m
    
    L = l * [1; 1; 1; 1; 1; 1; sqrt(2); sqrt(2); sqrt(2); sqrt(2)];
    
    % Mass = density * (L1*A1 + L2*A2 + ...)
    mass = rho * (L' * A);
end

function [c, ceq] = nonlinear_constraints(A)


    % --- Constants ---
    E = 70e9; % Pa (70 GPa Aluminum)
    sig_allow = 100e6; % Pa (100 MPa)
    l = 1; % m
    
    % Member lengths L = [L1, ..., L10]'
    L = l * [1; 1; 1; 1; 1; 1; sqrt(2); sqrt(2); sqrt(2); sqrt(2)];

    F_forces = analyze_truss(A);
    

    stresses = F_forces ./ A; % 10x1 vector of stresses
    
    %Constraint (i): Stress (c <= 0) ---
    % c_stress(i) = |stress(i)| - sig_allow <= 0
    c_stress = abs(stresses) - sig_allow;
    
    %Constraint (ii): Buckling (c <= 0) ---
    % Assumption: Solid circular rod, I = A^2 / (4*pi)
    k_buckle = 1 / (4*pi);
    
    % sig_crit = (pi^2 * E * I) / (L^2 * A) = (pi^2 * E * (k*A^2)) / (L^2 * A)
    sig_crit = (pi^2 * E * k_buckle * A) ./ (L.^2);
    
    c_buckling = zeros(10, 1);
    for i = 1:10
        if F_forces(i) < 0 % If IN COMPRESSION
            % c_buckling = |stress| - sig_crit <= 0
            c_buckling(i) = abs(stresses(i)) - sig_crit(i);
        else % If IN TENSION
            % Constraint is not active, set to a satisfied value
            c_buckling(i) = -1e6; 
        end
    end

    c = [c_stress; c_buckling];
    
    % No equality constraints
    ceq = [];
end


function forces = analyze_truss(A)
    % Solves the 10-bar truss using 2D FEM (Direct Stiffness Method)
    % This function defines its own constants
    
    % --- 1. Define Geometry, Loads, and BCs ---
    E = 70e9; % Pa
    l = 1; % m
    P = 500e3; % N
    
    % Member lengths L = [L1, ..., L10]'
    L_vec = l * [1; 1; 1; 1; 1; 1; sqrt(2); sqrt(2); sqrt(2); sqrt(2)];

    % Node Coordinates (6 nodes, 12 DOFs)
    nodes = [0 0; 0 l; l 0; l l; 2*l 0; 2*l l];

    % Element Connectivity [StartNode, EndNode] for bars 1-10
    elem = [2 4; 4 6; 1 3; 3 5; 3 4; 5 6; 1 4; 2 3; 3 6; 4 5];
    
    % Global Stiffness Matrix (12x12)
    K_global = zeros(12);
    
    % Global Force Vector (12x1)
    F_global = zeros(12, 1);
    F_global(6) = -P; % Node 3 (y-dir)
    F_global(10) = -P; % Node 5 (y-dir)
    
    % Boundary Conditions (Nodes 1 & 2 are pinned)
    fixedDOFs = [1 2 3 4]; % N1(x,y), N2(x,y)
    allDOFs = 1:12;
    freeDOFs = setdiff(allDOFs, fixedDOFs);

    % --- 2. Assemble Global Stiffness Matrix ---
    for i = 1:10 % Loop over all 10 elements
        n1 = elem(i, 1); n2 = elem(i, 2);
        x1 = nodes(n1, 1); y1 = nodes(n1, 2);
        x2 = nodes(n2, 1); y2 = nodes(n2, 2);
        
        L_elem = L_vec(i);
        A_elem = A(i);
        
        c = (x2 - x1) / L_elem; % cosine
        s = (y2 - y1) / L_elem; % sine
        
        k_e = (A_elem * E) / L_elem;
        
        % Element stiffness matrix in global coords (4x4)
        T = [c^2 c*s -c^2 -c*s;
             c*s s^2 -c*s -s^2;
            -c^2 -c*s c^2 c*s;
            -c*s -s^2 c*s s^2];
        K_elem_global = k_e * T;
        
        % Get DOF indices for assembly
        d = [n1*2-1, n1*2, n2*2-1, n2*2];
        
        % Add to global stiffness matrix
        K_global(d, d) = K_global(d, d) + K_elem_global;
    end
    
    % --- 3. Solve for Displacements ---
    K_reduced = K_global(freeDOFs, freeDOFs);
    F_reduced = F_global(freeDOFs);
    
    % Solve K_red * U_red = F_red
    U_reduced = K_reduced \ F_reduced;
    
    % Re-assemble global displacement vector
    U_global = zeros(12, 1);
    U_global(freeDOFs) = U_reduced;
    
    % --- 4. Post-Process: Calculate Member Forces ---
    forces = zeros(10, 1);
    for i = 1:10
        n1 = elem(i, 1); n2 = elem(i, 2);
        x1 = nodes(n1, 1); y1 = nodes(n1, 2);
        x2 = nodes(n2, 1); y2 = nodes(n2, 2);
        L_elem = L_vec(i);
        A_elem = A(i);
        c = (x2 - x1) / L_elem;
        s = (y2 - y1) / L_elem;
        
        % Get element displacements
        d = [n1*2-1, n1*2, n2*2-1, n2*2];
        U_elem_global = U_global(d);
        
        % Calculate change in length (delta)
        delta = [-c -s c s] * U_elem_global;
        
        % Force = (E*A/L) * delta
        forces(i) = (E * A_elem / L_elem) * delta;
    end
end




% Lower bound (Constraint iii)
A_min = 0.0001; % m^2

% Initial guess for the 10 areas
% (Using 'x' to match your example format)
x0 = 10 * A_min * ones(10, 1);

% Bounds
lb = A_min * ones(10, 1); % Lower bound (A_i >= A_min)
ub = []; % No upper bound

% No linear constraints
A = [];
b = [];
Aeq = [];
beq = [];

% Set fmincon options
options = optimoptions('fmincon', ...
    'Algorithm', 'sqp', ...
    'MaxFunctionEvaluations', 5000, ...
    'ConstraintTolerance', 1e-6);

% --- 2. Run the Optimizer ---
% We call the local functions defined below
[x_opt, fval] = fmincon(@objective_function, x0, A, b, Aeq, beq, lb, ub, @nonlinear_constraints, options);

    fprintf('\n--- Optimal Results ---\n');
    fprintf('Minimum Mass = %.4f kg\n', fval);
    
    % Create a table for the optimal areas
    Member = (1:10)';
    Area_cm2 = x_opt * 1e4; % Convert m^2 to cm^2
    T = table(Member, Area_cm2);
    disp('Optimal Areas:');
    disp(T);

