% As per the question,the entire function will be function H (non-dimensional 
% average film thickness). We need to find the value of H iteratively using
% the hybrid Newton's method such that f(x) will be equal to 0 

function Hybrid_Newton_Learning_With_Assumed_Interval()
        %Defining the given variables in the question 
        nu = 0.49; %Poisson's ratio 
        P = 0.5; %Contact pressure
        sigma_hat = 15.5;  % is non-dimensional surface roughness
        
        %Initial Guess
        x_k = 12;
        fprintf("\n\nWe are assmuing the initial value as %d\n\n",x_k)
        %To do the definite integral given in the question
        function int = integrandFunction(z, x_k) 
            int = (z-x_k).^1.5 .* exp((-z.^2) / 2);
        
        end

        %To do the definite integral of derivitive of the function
        function int = diffIntegrandFunction(z,x_k)
            int = (z-x_k).^0.5 .* exp((-z.^2) / 2);
        end
        
        % Returns the value of f(x) 
        function y = myFunction(x_k)
            func = @(z) integrandFunction(z,x_k);
            %This is calls the integration function
            q = integral(func, x_k, inf); 
            y = P - (4/3)*(1/(1-nu.^2)) .* ((sigma_hat).^1.5) .* (1/sqrt(2*pi)) .* q;
        end
        
        % Returns the value of f'(x)
        function dy = myDerivitive(x_k)
            diffFunc = @(z) diffIntegrandFunction(z,x_k);
            q = integral(diffFunc, x_k, inf);
            dy = (-4/3)*(1/(1-nu.^2)) .* ((sigma_hat).^1.5) .* (1/sqrt(2*pi)) .*  (-3/2) .* q;
        end

        %runs the iteration upto 100 
        for k = 1:100
            fx = myFunction(x_k); %Calls the functions
            dfx = myDerivitive(x_k); %Calls derivitive function
            
            %Condition check if the derivitive is approximately equal to 0
            %
            if abs(dfx) < 1e-6
                dfx = 1e-6;
            end

            %Check for Newton Step
            x_n = x_k - fx/dfx;
        
            
            if (abs(myFunction(x_n)) < abs(myFunction(x_k)))
                x_k1 = x_n;
            else
                %Hybrid Method
                %Using the average to update the value
                x_k1 = (x_n+x_k)/2;
            end

            %If we know the root interval we can achieve convergence using
            %bisection.
            %Assuming that root is under outer interval between 0 and 100 to show the
            %convergence using the bisection method.
            %Making sure root lie between 0 and 100.

            x_k1 = max(0, min(100, x_k1));

            if (abs(myFunction(x_k1))< 1e-6)  
                %If the f(x)≈0, then Convergence reached
                fprintf(['"Reached Convergence" | %dth iteration | f(H) = %f | Value of H = %f |\n\n'],k,myFunction(x_k1),x_k1);
                break;
            elseif (abs(x_k1 - x_k) < 1e-8) %If the iterations are not 
                % improving then we are ending the iteration
                    fprintf(['\nEnding at %fth iteration as there ' ...
                        'is no improvement in root\n'],k);
                    break;
            else
                fprintf(['"Not Converged Yet" | %dth iteration | f(H) = %f | Value of H = %f |\n\n'],k,myFunction(x_k1),x_k1);
            end
            
            x_k = x_k1; % Update the guess for the next iteration
    
            
        end
    end
