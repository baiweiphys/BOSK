function idx = SNLJ2oneDim_sk(kappas_sk,s,idx_n,l,j)
% @Description: Calculate the SK array index for SK plasmas in x-, y-direction 
% corresponding to the given parameters (kappas_sk,s,idx_n,l,j)
% @Filename: SNLJ2oneDim_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-06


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
    totalElements_i = 0;
    for n_i = 1:2
        for l_i = 1:kappas_sk(i)
            totalElements_i = totalElements_i + l_i;
        end
    end
    idx = idx + totalElements_i;
end


% 2. Count the elements at the current s.
totalElements_s = 0;
for n_i = 1:(idx_n-1)
    for l_i = 1:kappas_sk(s)
        totalElements_s = totalElements_s + l_i;
    end
end
idx = idx + totalElements_s;


% 3. Count the elements at the current n.
totalElements_n = 0;
for l_i = 1:(l-1)
    totalElements_n = totalElements_n + l_i;
end
idx = idx + totalElements_n;


% 4. Calculate the offset for the current j.
idx = idx + j;

% fprintf('1-dimensional array index: %d\n', index);

end






