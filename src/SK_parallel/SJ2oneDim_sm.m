function idx = SJ2oneDim_sm(J,s,jj)
% @Description: Calculate the 1-dimensional SM array index corresponding 
% to the given parameters (J,s,jj)
% @Filename: SJ2oneDim_sm.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2025-02-06

% Check input parameters
if (jj < 1 || jj > J)
    error('j must be in the range 1 to J');
end


% Count the elements at the species s-1.
soff_sm = (s - 1) * J;

idx = soff_sm + jj;
% fprintf('1-dimensional array index: %d\n', index);

end
