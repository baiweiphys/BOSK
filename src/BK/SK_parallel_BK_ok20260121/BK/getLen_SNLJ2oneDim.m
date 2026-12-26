function len = getLen_SNLJ2oneDim(S_sk,kappas_sk,id_xyz)
% @Description: Calculate the len of 1-dimensional SK array corresponding 
% to the given parameters (S_sk,kappasz_sk,id_xyz)
% @Filename: getLen_SNLJ2oneDim.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-06

if (id_xyz==1 || id_xyz==2)
    len_tmp = 0;
    for s_val = 1:S_sk
        for n_val = 1:2
            for l_val = 1:kappas_sk(s_val)
                for j_val = 1:l_val
                    len_tmp = len_tmp + 1;
                end
            end
        end
    end
    len = len_tmp;

elseif id_xyz==3
    len_tmp = 0;
    for s_val = 1:S_sk
        for l_val = 1:kappas_sk(s_val)
            for j_val = 1:l_val+1
                len_tmp = len_tmp + 1;
            end
        end
    end
    len = len_tmp;
end


% fprintf('length of the 1-dimensional array: %d\n', len);

