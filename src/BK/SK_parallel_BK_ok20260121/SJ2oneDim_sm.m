function idx = SJ2oneDim_sm(J,s,jj)
% @Description: Calculate the 1-dimensional SM array index corresponding 
% to the given parameters (J,s,jj)
% @Filename: SNJ2oneDim_sm.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2025-02-06

% Check input parameters
if (jj < 1 || jj > J)
    error('j must be in the range 1 to J');
end

% Initialize index
idx = 0;

% 1. Calculate the total number of elements for the first s-1 values of s
for i = 1:(s-1)
    totalElements_i = J;
    idx = idx + totalElements_i;
end

% 2. Calculate the total number of elements for the j in the current n
idx = idx + jj;

% fprintf('1-dimensional array index: %d\n', index);

end
