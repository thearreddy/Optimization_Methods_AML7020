%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar




function Pi = objectiveFunction(X, k_springs, x_coords, y_coords, P, x_P, y_P)


% Unpack design variables (for clarity)
x1 = X(1);
x2 = X(2);
x3 = X(3);

% --- Calculate Spring Energy Term ---
spring_energy = 0.5 * sum(k_springs .* (x1 + x2*x_coords + x3*y_coords).^2);

% --- Calculate Load Potential Term ---
load_potential = P * (x1 + x2*x_P + x3*y_P);

% --- Total Potential Energy ---
Pi = spring_energy - load_potential;

end

function [c, ceq] = constraintsFunction(X);
c = [];   % No inequality constraints
ceq = []; % No equality constraints
end

clear; clc; close all;

k_springs = [50; 50; 75; 50; 50]; 
x_coords = [-6; -6; 0; 6; 6];
y_coords = [-2;  2; 0; 2;-2];
P = 30;   
x_P = -3; 
y_P = -1;  


% These are for constraints like A*X <= b or Aeq*X = beq
A = [];
b = [];
Aeq = [];
beq = [];
lb = [];
ub = [];


% We need an initial guess for the solver to start.
X_initial_guess = [0; 0; 0]; 


% Create a handle for the objective function file
fun = @(X) objectiveFunction(X, k_springs, x_coords, y_coords, P, x_P, y_P);

% Create a handle for the nonlinear constraint function file
nonlcon = @(X) constraintsFunction(X);

% --- 5. Call fmincon ---
% Pass the handles 'fun' and 'nonlcon' to fmincon.
% Both .m files must be in the same folder.
X_solution = fmincon(fun, X_initial_guess, A, b, Aeq, beq, lb, ub, nonlcon);

% --- 6. Extract Results and Calculate Forces ---
x1 = X_solution(1);
x2 = X_solution(2);
x3 = X_solution(3);

spring_deflections = x1 + x2*x_coords + x3*y_coords;
spring_forces = k_springs .* spring_deflections;

% --- 7. Display Results ---
disp('Design Variables')
fprintf('x1 (translation at origin): %.4f m\n', x1)
fprintf('x2 (rotation about y-axis): %.4f rad\n', x2)
fprintf('x3 (rotation about x-axis): %.4f rad\n', x3)
disp(' ')
disp('--- Final Spring Forces (N) ---')
fprintf('Spring 1 at (%d, %d): \t%.2f N\n', x_coords(1), y_coords(1), spring_forces(1))
fprintf('Spring 2 at (%d, %d): \t%.2f N\n', x_coords(2), y_coords(2), spring_forces(2))
fprintf('Spring 3 at (%d, %d): \t%.2f N\n', x_coords(3), y_coords(3), spring_forces(3))
fprintf('Spring 4 at (%d, %d): \t%.2f N\n', x_coords(4), y_coords(4), spring_forces(4))
fprintf('Spring 5 at (%d, %d): \t%.2f N\n', x_coords(5), y_coords(5), spring_forces(5))