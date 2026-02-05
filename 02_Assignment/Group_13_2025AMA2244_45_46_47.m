
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Group 13
%2025AMA2244 - Abhishek R Reddy
%2025AMA2245 - LAKSHYA YADAV
%2025AMA2246 - PRATIK RAJ
%2025AMA2247 - Keshav Kumar

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc
%%%%%%% Number of parameters in objective function (max=4) %%%%%%%
param=3;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%% Degree of objective function (max=4,min=2) %%%%%%%%%%
deg=4;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Declaring the varibales.
syms x1 x2 x3 x4 

a = 50; b = 1000; c = 10; d = 1; 
e = 5; f = 1; g = 1; h = 1; i = 1; j = 1; 
k = 1; l = 1; m = 25; n = 1; 
o = 1; p = 1; q = 1; r = 1;
s = 1; t = 1; u = 1; v = 1; w = 1; x = 1; 
y = 100; z = 20; alpha = 1; beta = 1; gamma = 1; 




if(deg==3) 
    a=0; b=0; c=0; d=0;
    e = 0; f = 0; g = 0; h = 0; i = 0; j = 0;
end

if(deg==2) 
    a=0; b=0; c=0; d=0;
    e = 0; f = 0; g = 0; h = 0; i = 0; j = 0;
    k = 0; l = 0; m = 0; n = 0;
end

%%%%%%%%%%%%%%%%%%%% Define the objective function %%%%%%%%%%%%%%%%%%%%

f = a*x1^4 + b*x2^4 + c*x3^4 + d*x4^4 + ...
    e*x1^2*x2^2 + f*x1^2*x3^2 + g*x1^2*x4^2 + ...
    h*x2^2*x3^2 + i*x2^2*x4^2 + j*x3^2*x4^2 + ...
    k*x1^3 + l*x2^3 + m*x3^3 + n*x4^3 + ...
    o*x1^2 + p*x2^2 + q*x3^2 + r*x4^2 + ...
    s*x1*x2 + t*x1*x3 + u*x1*x4 + ...
    v*x2*x3 + w*x2*x4 + x*x3*x4 + ...
    y*x1 + z*x2 + alpha*x3 + beta*x4 + gamma;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%% Display final objective function %%%%%%%%%%%%%%%%%
%Helps to choose the number of design varibles. If Param = 4 which implies
%that we have 4 Design variables to work with. 

f=subs(f,[x1,x2,x3,x4],[x1,x2,x3,x4].*[ones(1,param),zeros(1,4-param)]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec=[x1,x2,x3,x4];

%%%%%%%%%%%%%%%%%%%%% Calculate Gradient and Hessian %%%%%%%%%%%%%%%%%
gradf=gradient(f,vec(1:param));

hassf=hessian(f,vec(1:param));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

x_initial = 1000*ones(1,param); 
tol = 1e-8;
err_initial = 1;


disp("Steepest Descent Start")
x_0 = x_initial';  %% initial guess (vectorized for param variables)
err = err_initial;                  %% initial error
k_sd = 0;                 %% iteration counter
max_iter = 1000;          %% safety stop
tic
while (err>tol)
     % Compute gradient at current point
    grad_val = double(subs(gradf, vec(1:param), x_0'));
    
    % Search direction = -gradient
    d_0 = -grad_val;
    
    % Find optimal step length using golden section method
    alpha_0 = golden(f, vec, param, x_0, d_0);
    
    % Update point
    x_1 = x_0 + alpha_0*d_0;
    
    % Compute error (norm difference)
    err = double(norm(x_1 - x_0));
    
    % Update for next iteration
    x_0 = x_1;
    k_sd = k_sd + 1;

end
toc
x_0_sd = double(x_0);   % final minimizer
f_0_sd = double(subs(f, vec(1:param), x_0_sd')); % objective value            
fprintf('minimizer = 1×%d\n', param);
disp(x_0_sd')
fprintf('k_sd = %d (number of iterations)\n', k_sd);
fprintf('minima = %.4f\n', f_0_sd);
disp("Steepest Descent End");
disp("----------------------------------------------------------------")


disp("ADAM start")
x_0 = x_initial';     % Initial guess
err = err_initial;    % Initial error
m_0 = zeros(param,1); % Initialize first moment vector
v_0 = zeros(param,1); % Initialize second moment vector
beta1 = 0.9;          
beta2 = 0.999;        
eps = 1e-8;           % Small number to avoid division by zero
alpha_0 = 100;        % Learning rate
k_adam = 0;
tic
while(err>tol)
     % Compute gradient at current point
    grad_val = double(subs(gradf, vec(1:param), x_0'));
    
    % Update biased first moment estimate
    m_0 = beta1*m_0 + (1-beta1)*grad_val;
    
    % Update biased second raw moment estimate
    v_0 = beta2*v_0 + (1-beta2)*(grad_val.^2);
    
    % Correct bias in first moment
    m_hat = m_0 / (1 - beta1^(k_adam+1));
    
    % Correct bias in second moment
    v_hat = v_0 / (1 - beta2^(k_adam+1));
    
    % Update parameters
    x_1 = x_0 - alpha_0 * m_hat ./ (sqrt(v_hat) + eps);
    
    % Compute error
    err = double(norm(x_1 - x_0));
    
    % Update for next iteration
    x_0 = x_1;
    k_adam = k_adam + 1;
    
end
toc
x_0_adam = double(x_0);
f_0_adam = double(subs(f, vec(1:param), x_0_adam'));

fprintf('minimizer = 1×%d\n', param);
disp(x_0_adam')
fprintf('k_adam = %d (number of iterations)\n', k_adam);
fprintf('minima = %.4f\n', f_0_adam);
disp("ADAM end")
disp("----------------------------------------------------------------")


disp("Newton Method start")
x_0 = x_initial';       % Initial guess
err = err_initial;      % Initial error
k_newt = 0;             % Iteration counter
tic

while (err > tol)
    
    % Compute gradient and Hessian at current point
    grad_val = double(subs(gradf, vec(1:param), x_0'));
    hess_val = double(subs(hassf, vec(1:param), x_0'));
    %To Check whether the Hessian is Positive definite or not
    eigs = eig(hess_val);
    min_eig = min(eigs);

    if min_eig <= 0
        lambda = max(0, -min_eig + 1e-3); % Add enough to make smallest eigenvalue positive
        hess_val = hess_val + lambda * eye(param);
    end
    
    d_0 = - inv(hess_val) * grad_val(:);
    alpha_0 = golden(f, vec, param, x_0, d_0);
    
    x_1 = x_0 + alpha_0 * d_0;
    
    % Compute error
    err = double(norm(x_1 - x_0));
    
    % Update for next iteration
    x_0 = x_1;
    k_newt = k_newt + 1;
    
end

toc

x_0_newt = double(x_0);  % final minimizer
f_0 = double(subs(f, vec(1:param), x_0_newt')); % objective value
k_newt;
fprintf('minimizer = 1×%d\n', param);
disp(x_0_newt')
fprintf('k_newt = %d (number of iterations)\n', k_newt);
fprintf('minima = %.4f\n', f_0);
disp("Newton Method end")
disp("----------------------------------------------------------------")

disp("Quasi Newton Method with DFP start")

x_0 = x_initial';    % Initial guess
err = err_initial;   % Initial error
k_qn = 0;            % Iteration counter
G_0 = eye(param);    % Initial inverse Hessian approximation (identity matrix)
tic

while (err > tol)
    
    % Compute gradient at current point
    grad_val = double(subs(gradf, vec(1:param), x_0'));
    
    % Search direction
    d_0 = - G_0 * grad_val;
    
  
    alpha_0 = golden(f, vec, param, x_0, d_0);
    
    
    x_1 = x_0 + alpha_0 * d_0;
    
    
    grad_new = double(subs(gradf, vec(1:param), x_1'));
    
    
    delta_x = x_1 - x_0;
    delta_grad = grad_new - grad_val;
    
    % DFP update for inverse Hessian approximation
    G_0 = G_0 + (delta_x * delta_x') / (delta_x' * delta_grad) ...
          - (G_0 * (delta_grad) * delta_grad' * G_0) / (delta_grad' * G_0 * delta_grad);
    
    % Compute error
    err = double(norm(x_1 - x_0));
    
    % Update for next iteration
    x_0 = x_1;
    k_qn = k_qn + 1;
end
toc

x_0_qn = double(x_0);   % final minimizer
f_0_qn = double(subs(f, vec(1:param), x_0_qn')); % objective value
fprintf('minimizer = 1×%d\n', param);
disp(x_0_qn')
fprintf('k_qn = %d (number of iterations)\n', k_qn);
fprintf('minima = %.4f\n', f_0_qn);
disp("Quasi Newton Method with DFP end")
disp("----------------------------------------------------------------")


disp("Conjugate gradient start")

x_0 = x_initial';          % Initial guess
err = err_initial;         % Initial error
k_cg = 0;                  % Iteration counter
gradf_0 = double(subs(gradf, vec(1:param), x_0')); % Initial gradient
gc_0 = gradf_0;         % Gradient vector
d_0 = -gc_0;               % Initial search direction
tic
while (err > tol)
    
    % Step length using golden section along current direction
    alpha_0 = golden(f, vec, param, x_0, d_0);
    
    % Update point
    x_1 = x_0 + alpha_0 * d_0;
    
    % Compute new gradient
    grad_new = double(subs(gradf, vec(1:param), x_1'));
    
    
    beta = (grad_new(:)' * grad_new) / (gc_0' * gc_0);

    
    
    % Update search direction
    d_0 = -grad_new + beta * d_0;

    if mod(k_cg, param) == 0
        d_0 = -grad_new;
    end
    
    % Update error
    err = double(norm(x_1 - x_0));
    
    % Prepare for next iteration
    x_0 = x_1;
    gc_0 = grad_new;
    k_cg = k_cg + 1;
end
toc

x_0_cg = double(x_0);   % final minimizer
f_0 = double(subs(f, vec(1:param), x_0_cg.')); % objective value
fprintf('minimizer = 1×%d\n', param);
disp(x_0_cg')
fprintf('k_cg = %d (number of iterations)\n', k_cg);
fprintf('minima = %.4f\n', f_0);
disp("Conjugate gradient end")
disp("----------------------------------------------------------------")

function alpha_0=golden(f,vec,param,x_0,d_0)
    tau = 0.618;
    a = 0; 
    b = 25;
    tol = 1e-8;
    alpha1 = b - tau*(b-a);
    alpha2 = a + tau*(b-a);
    f1 = subs(f, vec(1:param), (x_0 + alpha1*d_0)');
    f2 = subs(f, vec(1:param), (x_0 + alpha2*d_0)');
    
    gradf = gradient(f, vec(1:param));
    gradf0 = double(subs(gradf, vec(1:param), x_0'));
    c1 = 1e-4;
    f0 = double(subs(f, vec(1:param), x_0'));
    phi = gradf0 * d_0';

    
    % Iterative search
    while (abs(b-a) > tol)
        if f1 < f2
            b = alpha2;
            alpha2 = a + tau*(b-a);
            f2 = subs(f, vec(1:param), (x_0 + alpha2*d_0)');
            alpha1 = b - tau*(b-a);
            f1 = subs(f, vec(1:param), (x_0 + alpha1*d_0)');
        else
            a = alpha1;
            alpha1 = b - tau*(b-a);
            f1 = subs(f, vec(1:param), (x_0 + alpha1*d_0)');
            alpha2 = a + tau*(b-a);
            f2 = subs(f, vec(1:param), (x_0 + alpha2*d_0)');
        end
    end
    
    if f1 < f2
        alpha_0 = alpha1;
    else
        alpha_0 = alpha2;
    end
    %Checking Armijo Condition
    %It helps avoid taking large steps.
    while double(subs(f, vec(1:param), (x_0 + alpha_0*d_0)')) > ...
          f0 + c1*alpha_0*phi
        alpha_0 = 0.5 * alpha_0;
        %Keep bringing back alpha until it satisfy the Armijo Condition
    end
end