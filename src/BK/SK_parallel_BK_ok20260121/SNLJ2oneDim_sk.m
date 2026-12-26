function idx = SNLJ2oneDim_sk(kappas_sk,s,idx_n,l,j)
% @Description: Calculate the SK array index for SK plasmas in x-, y-direction 
% corresponding to the given parameters (kappas_sk,s,idx_n,l,j)
% @Filename: SNLJ2oneDim_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-06


% Validate input parameters
if (idx_n < 1 || idx_n > 2)
    error('n must be in the range 1 to 2');
end
if (l < 1 || l > kappas_sk(s))
    error('l must be in the range 1 to kappas(s)');
end   
if (j < 1 || j > l)
    error('j must be in the range 1 to l');
end


% Initialize index
idx = 0;

% 1. Calculate total elements for blocks before index s (O(s) complexity)
% For each i < s, there are 2 n-values.
% Each n-value contains sum_{k=1}^{kappa} k = k(k+1)/2 elements.
% Total per s: 2 * [k(k+1)/2] = k*(k+1)
for i = 1:(s-1)
    kappa = kappas_sk(i);
    idx = idx + kappa * (kappa + 1);
end

% 2. Calculate offset for the previous n within the current s (O(1) complexity)
% If idx_n = 2, skip the elements belonging to the first n-value.
if idx_n > 1
    kappa_curr = kappas_sk(s);
    idx = idx + kappa_curr * (kappa_curr + 1) / 2;
end

% 3. Calculate offset for previous l-rows within the current (s, n) (O(1) complexity)
% Using arithmetic progression formula: sum_{i=1}^{l-1} i = (l-1)*l / 2
if l > 1
    idx = idx + (l - 1) * l / 2;
end

% 4. Add the offset for the current index j
idx = idx + j;

end

