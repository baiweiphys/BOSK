function idx = SNJ2oneDim_sm(J,s,idx_n,jj)
% @Description: Calculate the 1-dimensional SM array index corresponding 
% to the given parameters (J,s,idx_n,j)
% @Filename: SNJ2oneDim_sm.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2025-02-06

% Check input parameters
if (idx_n < 1 || idx_n > 2)
    error('n must be in the range 1 to 2');
end
if (jj < 1 || jj > J)
    error('j must be in the range 1 to J');
end

% Initialize index
idx = 0;

% 1. Calculate the total number of elements for the first s-1 values of s
for i = 1:(s-1)
    totalElements_i = 2*J;
    idx = idx + totalElements_i;
end

% 2. Calculate the total number of elements for the first idx_n-1 values of n in the current s
for i = 1:(idx_n-1)
    idx = idx + J;
end

% 3. Calculate the total number of elements for the first j-1 values of j in the current n
idx = idx + jj;

% fprintf('1-dimensional array index: %d\n', index);

end
