function funcS = funcS_sk(n, kappa_sk, lambda_sk, beta_sk, p1, p2, p3, p4, EPS0)
% @Description: Compute the integral of funcS_sk for SK model.
% @Filename: funcS_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Created: 2025-11-20
% @Changelog:
% 2026-02-22: Initial version of funcS_sk with optimized numerical integration and Bessel function handling.


% example:
% funcS = @(Jnum,dJnum,num,den,betas) funcS_sk(n,kappas,lambdas,betas,Jnum,dJnum,num,den,EPS0)
% S1_sk = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,1);
% S2_sk = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,beta_sk);
% S3_sk = funcS(2,0,1,1.5,1)
% S4_sk = funcS(2,0,1,1.5,beta_sk)
% S5_sk = funcS(1,1,2,1.5,1)
% S6_sk = funcS(0,2,3,1.5,1)

% Jnum: the Jnum-th power of Bessel function
% Jpnum: the Jpnum-th power of the derivative of Bessel function
% num: numerator number
% den: denominator number


    
% Slightly relaxed tolerances for significant speedup (aligned with Julia)
rtol = 1e-10;
atol = 0.0; % strictly follows Julia atol=0.0

% 1. Precompute coefficients (invariant during integration)
exp_den = kappa_sk + p4;
xmin = 0;
xmax = Inf;

% Pre-determine which branch to use to avoid overhead inside the integrand
if lambda_sk > EPS0
    % Precompute constants for the lambda_sk > EPS0 case
    S0 = (kappa_sk^2 - 0.25) / kappa_sk^2;
    inv_lam_kappa = 0.5 / (lambda_sk * beta_sk * kappa_sk);
    
    % Define the integrand closure (calls vectorized local function)
    f_integrand = @(x) integrand_large_lam(x, n, p1, p2, p3, exp_den, inv_lam_kappa);
else
    % Precompute constants for the lam <= EPS0 case
    sqrt_2lam = sqrt(2.0 * lambda_sk);
    S0 = (kappa_sk^2 - 0.25) / kappa_sk^2 * fast_pow_scalar(sqrt_2lam, p3 + 1.0);
    inv_kappa = 1.0 / (beta_sk * kappa_sk);

    % Define the integrand closure (calls vectorized local function)
    f_integrand = @(x) integrand_small_lam(x, n, p1, p2, p3, exp_den, inv_kappa, sqrt_2lam);
end

% 2. Perform Numerical Integration
% 'integral' handles (0, Inf) by internal variable transformation, just like QuadGK
res = integral(f_integrand, xmin, xmax, 'RelTol', rtol, 'AbsTol', atol);
funcS = S0 * res;

end



% =========================================================================
% Local Functions for Vectorized Integrands
% =========================================================================

function y = integrand_large_lam(x, n, p1, p2, p3, exp_den, inv_lam_kappa)
    % Calculate Jn
    jn = besselj(n, x);
    djn = zeros(size(x));
    
    % [Speed & Accuracy Secret]: Conditional derivative calculation
    if n == 0
        djn = -besselj(1, x);
    else
        % MATLAB Vectorization: split x into small and large regions
        idx_small = x < 1e-8;
        idx_large = ~idx_small;
        
        % For extremely small x (< 1e-8), use the safe, division-free formula
        if any(idx_small)
            djn(idx_small) = 0.5 .* (besselj(n - 1, x(idx_small)) - besselj(n + 1, x(idx_small)));
        end
        % For all other x, use the faster standard formula
        if any(idx_large)
            djn(idx_large) = (n ./ x(idx_large)) .* jn(idx_large) - besselj(n + 1, x(idx_large));
        end
    end

    % Efficiency: fast_pow is significantly faster for small p values
    num = fast_pow_vec(jn, p1) .* fast_pow_vec(djn, p2) .* fast_pow_vec(x, p3);
    den = (1.0 + (x.^2) .* inv_lam_kappa).^exp_den;
    
    y = num ./ den;
    
    % Secure any theoretical 0/0 resulting in NaN exactly at x=0
    y(isnan(y) & (x == 0)) = 0;
end


function y = integrand_small_lam(x, n, p1, p2, p3, exp_den, inv_kappa, sqrt_2lam)
    arg = x .* sqrt_2lam;
    jn = besselj(n, arg);
    
    % [Crucial Fix]: Division-free derivative formula used unconditionally
    if n == 0
        djn = -besselj(1, arg);
    else
        djn = 0.5 .* (besselj(n - 1, arg) - besselj(n + 1, arg));
    end

    num = fast_pow_vec(x, p3) .* fast_pow_vec(jn, p1) .* fast_pow_vec(djn, p2);
    den = (1.0 + (x.^2) .* inv_kappa).^exp_den;
    
    y = num ./ den;
    
    y(isnan(y) & (x == 0)) = 0;
end

% =========================================================================
% Optimized fast_pow functions
% =========================================================================

function res = fast_pow_vec(x, p)
    % Vectorized version for arrays (used inside integrand)
    if p == 0.0
        res = ones(size(x));
    elseif p == 1.0
        res = x;
    elseif p == 2.0
        res = x .* x;
    elseif p == 3.0
        res = x .* x .* x;
    elseif p == 4.0
        x2 = x .* x;
        res = x2 .* x2;
    elseif floor(p) == p 
        % isinteger(p) equivalent
        res = x .^ p; 
    else
        % Fallback for non-integer powers:
        % Prevents DomainError by catching negative x, returning NaN if undefined
        res = NaN(size(x));
        idx_pos = (x > 0);
        idx_zero = (x == 0);
        res(idx_pos) = x(idx_pos) .^ p;
        res(idx_zero) = 0.0;
    end
end

function res = fast_pow_scalar(x, p)
    % Scalar version for single numbers (used for S0 precomputation)
    if p == 0.0
        res = 1.0;
    elseif p == 1.0
        res = x;
    elseif p == 2.0
        res = x * x;
    elseif p == 3.0
        res = x * x * x;
    elseif p == 4.0
        x2 = x * x;
        res = x2 * x2;
    elseif floor(p) == p
        res = x ^ p;
    else
        if x > 0.0
            res = x ^ p;
        elseif x == 0.0
            res = 0.0;
        else
            res = NaN;
        end
    end
end