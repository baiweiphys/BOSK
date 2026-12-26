function index = SNJmap2oneDim(N_max,J,s,n,j)
% @Description: Calculate the 1-dimensional bi-Maxwellian array index corresponding 
% to the given parameters (N_max,J,s,n,j)
% @Filename: SNJmap2oneDim.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2025-02-06

index = 0;

for s_val = 1:s
    for n_val = 1:(2 * N_max(s_val) + 1)
        for j_val = 1:J
            if s_val == s && n_val == n && j_val == j
                index = index + 1;
                break;
            end
            index = index + 1;
        end 
        if s_val == s && n_val == n
            break;
        end
    end
    if s_val == s
        break;
    end
end
fprintf('1-dimensional array index: %d\n', index);

end
