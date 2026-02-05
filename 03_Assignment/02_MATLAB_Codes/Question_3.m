%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar


close all;
clc;

%Objective Function

function D = objective_tank(x)
    % x(1) = l (length)
    % x(2) = d (diameter)
    
    % Constants
    rho = 0.55;
    v = 300;
    Cf = 0.0035;
    D_const = 0.5 * rho * v^2; % 24750
    
    l = x(1);
    d = x(2);
    
    % --- Handle singularity and invalid inputs ---
    if l <= 0 || d <= 0 || d > l
        D = 1e30; % Return a large number if constraints are violated
        return;
    end
    
    % --- 1. Calculate Drag Coefficient (CD) ---
    ratio = d / l;
    CD = Cf * (1 + 1.5 * (ratio^1.5) + 7 * (ratio^3));
    
    % --- 2. Calculate Surface Area (S) ---
    if abs(l - d) < 1e-8  % Handle the sphere case (e -> 0)
        e_term = 1.0; % sin(e)/e -> 1
    else
        e = sqrt(1 - ratio^2);
        e_term = asin(e) / e;
    end
    
    S = (pi * d^2 / 2) * (1 + (l / d) * e_term);
    
    % --- 3. Calculate Final Drag (Objective) ---
    D = D_const * CD * S;
end

%Constraints Function
function [c, ceq] = constraints_tank(x)
    % x(1) = l (length)
    % x(2) = d (diameter)
    
    V_req = 2.5;
    l = x(1);
    d = x(2);
    
    % --- Non-linear inequality constraints (c <= 0) ---
    
    % g1: Volume constraint
    V = (pi / 6) * l * d^2;
    c(1) = V_req - V;
    
    % g2: Geometric constraint (l >= d)
    c(2) = d - l;
    
    % No non-linear equality constraints
    ceq = [];
end



% Let l = 4 m, then 2.5 = (pi/6)*4*d^2 -> d = sqrt(1.5/pi) approx 0.69
x0 = [4.0; 0.69]; 

% Bounds (l > 0, d > 0)
lb = [1e-6; 1e-6];
ub = [inf; inf];

% No linear constraints (A, b, Aeq, beq)
% We put l >= d into the nonlinear constraints
A = [];
b = [];
Aeq = [];
beq = [];

% Options
options = optimoptions('fmincon', 'Algorithm', 'sqp');


[x_opt, fval] = fmincon(@objective_tank, x0, A, b, Aeq, beq, lb, ub, @constraints_tank, options);


disp('Optimal Design Variables:');
fprintf('Optimal Length (l):   %.4f m\n', x_opt(1));
fprintf('Optimal Diameter (d): %.4f m\n', x_opt(2));
fprintf('Minimum Drag (D):     %.4f N\n', fval);
figure;
hold on;
grid on;
% Create a grid for l and d
l_plot = linspace(1, 8, 100);
d_plot = linspace(0.5, 3.5, 100);
[L, D] = meshgrid(l_plot, d_plot);
% Calculate Objective D(l,d) at all points
Drag_vals = zeros(size(L));
for i = 1:numel(L)
    Drag_vals(i) = objective_tank([L(i); D(i)]);
end
% Plot Objective Contours
contour(L, D, Drag_vals, 50, 'DisplayName', 'Drag Contours (N)');
colorbar;



l_intersect = (15/pi)^(1/3);
l_max = 8; % From plot axis limit
d_max = 3.5; % From plot axis limit

% Create a vector for l (x-axis) from the intersection to the plot edge
l_fill_vec = linspace(l_intersect, l_max, 200);

% Calculate the "bottom" boundary from g1 (Volume): d >= sqrt(15 / (pi*l))
d_bottom_vec = sqrt(15 ./ (pi * l_fill_vec));

% Calculate the "top" boundary from g2 (Geometry): d <= l
d_top_vec = l_fill_vec;


d_top_vec = min(d_top_vec, d_max);

% Create the fill polygon
fill_x = [l_fill_vec, fliplr(l_fill_vec)];
fill_y = [d_bottom_vec, fliplr(d_top_vec)];
fill(fill_x, fill_y, 'g', 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', 'Feasible Region');


% --- Plot Constraint Boundaries ---
% g1: 2.5 - (pi/6)*l*d^2 = 0  =>  l = 15 / (pi*d^2)
d_c1 = linspace(0.5, 3.5, 100);
l_c1 = 15 ./ (pi * d_c1.^2);
plot(l_c1, d_c1, 'r-', 'LineWidth', 2.5, 'DisplayName', 'g_1 (Volume = 2.5 m^3)');
% g2: d - l = 0 => d = l
l_c2 = linspace(0, 4, 100);
d_c2 = l_c2;
plot(l_c2, d_c2, 'b-', 'LineWidth', 2.5, 'DisplayName', 'g_2 (l = d)');
% --- Plot Optimal Point ---
plot(x_opt(1), x_opt(2), 'y*', 'MarkerSize', 15, 'LineWidth', 3, 'DisplayName', 'Optimum');
% --- Format Plot ---
xlabel('Length l (m)');
ylabel('Diameter d (m)');
title('Fuel Tank Optimization');
legend('show', 'Location', 'northeast');
axis([1 8 0.5 3.5]);
hold off;