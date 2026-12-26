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


% 1. Count the elements at the species s-1.
soff_sm = (s - 1)* 2 * J;

% 2. Calculate the elements at the idx_n-1
noff_sm = (idx_n - 1) * J;

idx = soff_sm + noff_sm + jj;
% fprintf('1-dimensional array index: %d\n', index);

end
