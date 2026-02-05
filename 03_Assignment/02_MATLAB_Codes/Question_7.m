%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2748 - Vibudh Yadav   
%2025AMA2247 - Keshav Kumar




clc;
close all;

function T = objective_railroad(x)
    % x(1) = ka
    % x(2) = Ca
    
    ka = x(1) * 1e4;
    Ca = x(2) * 1e4;
    Mp = 2000;
    Ma = 2000;
    kp = 24000;
    epsilon = 0.02;
   
    E0 = Ma * (-3)^2; 
    % From the full formula: kp*xp(0)^2 + Mp*xp_dot(0)^2 + ... 
    % = 2000 * (-3)^2 = 18000
    
  
    % y = [xp; xp_dot; xa; xa_dot]
    y0 = [0; 0; 0; -3];
    

    % We don't know the final time, so we give a large estimate.
    % The 'Events' function will stop the integration early.
    tspan = [0, 50]; % Max 50 seconds

    % Use an event function to stop when E(t)/E0 = epsilon
    options_ode = odeset('Events', @energy_event);
    
    % 'te' will be the time T when the event occurred
    [~, ~, te, ~, ~] = ode45(@(t,y) odefun(t, y, ka, Ca, Mp, Ma, kp), tspan, y0, options_ode);
    
    if isempty(te)
        % Event never occurred (e.g., zero damping),
        % return a large time to penalize this design
        T = 50.0; 
    else
        % The event time T is our objective function value
        T = te(1);
    end
    
    function dydt = odefun(~, y, ka, Ca, Mp, Ma, kp)
        xp = y(1);
        xp_dot = y(2);
        xa = y(3);
        xa_dot = y(4);
        
        dydt = zeros(4,1);
        
        % Common terms
        force_a = Ca * (xp_dot - xa_dot) + ka * (xp - xa);
        
        dydt(1) = xp_dot;
        dydt(2) = (1/Mp) * ( -force_a - kp * xp );
        dydt(3) = xa_dot;
        dydt(4) = (1/Ma) * (  force_a );
    end

    function [value, isterminal, direction] = energy_event(~, y)
        xp  = y(1);
        xp_dot = y(2);
        xa  = y(3);
        xa_dot = y(4);
        
        % Calculate current total energy
        E_t = kp*xp^2 + Mp*xp_dot^2 + ka*(xp - xa)^2 + Ma*xa_dot^2;
        
        % Calculate energy fraction
        E_ratio = E_t / E0;
        
        % We want to find when E_ratio = epsilon
        % 'value' is the function we want to find the zero of
        value = E_ratio - epsilon;
        
        % Stop the integration when this happens
        isterminal = 1; 
        
        % We only care about when it is decreasing
        direction = -1; 
    end

end


function [c, ceq] = constraints_railroad(x)
    c = [];
    ceq = [];
end

% Starting guess [ka, Ca]

x0_list = {
    [10; 0.1];
    [2.0; 1.0];  
    [5.0; 5.0];  
    [0.5; 5.0];  
    [50; 0.5];  
};


best_fval = inf;
best_x_opt = [NaN; NaN];
num_starts = length(x0_list);


% Bounds (must be non-negative)
lb = [0; 0];
ub = [inf; inf];

% No linear constraints
A = [];
b = [];
Aeq = [];
beq = [];

% Options
options = optimoptions('fmincon', 'Algorithm', 'sqp', ...
    'FiniteDifferenceStepSize', 0.1);

for i = 1:num_starts
    x0 = x0_list{i}; % Get the i-th start guess
    
    fprintf('--- Run %d/%d: Start Guess [ka, Ca] = [%.1f, %.1f] ---\n', ...
            i, num_starts, x0(1), x0(2));
    
    % Run fmincon
    [x_opt, fval] = fmincon(@objective_railroad, x0, A, b, Aeq, beq, lb, ub, ...
        @constraints_railroad, options);
    
    % Un-scale results for display
    ka_found = x_opt(1) * 1e4;
    ca_found = x_opt(2) * 1e4;
    
    fprintf('Found: Time = %.4f s, (ka = %.1f, Ca = %.1f)\n', ...
            fval, ka_found, ca_found);
            
    % 5. Check if this is the new best solution
    if fval < best_fval
        best_fval = fval;
        best_x_opt = x_opt;
        fprintf('*** This is the new best solution so far! ***\n');
    end
    fprintf('\n'); % Add a space for clarity
end


disp(' ');
disp('Optimal Design Variables (from all runs):');
fprintf('Optimal Spring Constant (ka): %.2f N/m\n', best_x_opt(1)*1e4);
fprintf('Optimal Damping Constant (Ca):  %.2f Ns/m\n', best_x_opt(2)*1e4);
fprintf('Minimum Time to Dissipate Energy (T): %.4f s\n', best_fval);