function index = SNLJmap2oneDim(N_pbk,kappas_z,s,n,l,j)
% @Description: Calculate the 1-dimensional PBK array index corresponding 
% to the given parameters (N_pbk,kappas_z,s,n,l,j)
% @Filename: SNLJmap2oneDim.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2025-02-06

index = 0;

for s_val = 1:s
    for n_val = 1:(2 * N_pbk(s_val) + 1)
        for l_val = 1:kappas_z(s_val)
            for j_val = 1:(l_val + 1)
                if s_val == s && n_val == n && l_val == l && j_val == j
                    index = index + 1;
                    break;
                end
                index = index + 1;
            end
            if s_val == s && n_val == n && l_val == l
                break;
            end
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
