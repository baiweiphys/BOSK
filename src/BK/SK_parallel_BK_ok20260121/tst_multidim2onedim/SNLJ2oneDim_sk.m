function idx = SNLJ2oneDim_sk(kappas_sk,s,idx_n,l,j)
% @Description: Calculate the SK array index for SK plasmas in x-, y-direction 
% corresponding to the given parameters (kappas_sk,s,idx_n,l,j)
% @Filename: SNLJ2oneDim_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-06


% Validate input parameters
if idx_n < 1 || idx_n > 2
    error('n must be in the range 1 to 2');
end
if l < 1 || l > kappas_sk(s)
    error('l must be in the range 1 to kappas(s)');
end   
if j < 1 || j > l
    error('j must be in the range 1 to l');
end



% Initialize index
idx = 0;

% 1. Sum of elements for indices < s.
for i = 1:(s-1)
    % For each s, there are 2 n-values
    % For each (s, n), there are ∑_{l=1}^{κ_s} l = κ_s(κ_s+1)/2 elements
    elements_per_s = kappas_sk(i) * (kappas_sk(i) + 1) / 2;
    idx = idx + 2 * elements_per_s;  % Multiply by 2 for two n-values
end

% 2. Count the elements at the current s for n < current n.
% For current s, count elements from n-values before current n
if idx_n > 1
    % For n=1 (idx_n=1): 0 elements before
    % For n=2 (idx_n=2): 1 complete n's elements before
    elements_per_n = kappas_sk(s) * (kappas_sk(s) + 1) / 2;
    idx = idx + (idx_n - 1) * elements_per_n;
end

% 3. Count the elements at the current n for l < current l.
% For current (s, n), count elements from l-values before current l
if l > 1
    % ∑_{l_i=1}^{l-1} l_i = (l-1)*l/2
    idx = idx + (l-1) * l / 2;
end

% 4. Calculate the offset for the current j.
idx = idx + j;

end








