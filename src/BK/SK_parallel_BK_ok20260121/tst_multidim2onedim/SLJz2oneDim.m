function idx = SLJz2oneDim(kappas_sk,s,l,j)
% @Description: Calculate the 1-dimensional SK array index SK plasmas in z-direction 
% corresponding to the given parameters (kappas_sk,s,l,j)
% @Filename: SLJz2oneDim.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-04

if l < 1 || l > kappas_sk(s)
    error('l must be in the range 1 to K(s)');
end   
if j < 1 || j > l+1
    error('j must be in the range 1 to l');
end


% Initialize index
idx = 0;

% 1. Sum of elements for indices < s.
for i = 1:(s-1)
    totalElements_i = 0;
        for l_i = 1:kappas_sk(i)
            totalElements_i = totalElements_i + (l_i+1);
        end
    idx = idx + totalElements_i;
end


% 2. Count the elements at the current s.
totalElements_s = 0;
for l_i = 1:(l-1)
    totalElements_s = totalElements_s + (l_i+1);
end
idx = idx + totalElements_s;

% 3. Calculate the offset for the current j.
idx = idx + j;

% fprintf('1-dimensional array index: %d\n', index);

end


