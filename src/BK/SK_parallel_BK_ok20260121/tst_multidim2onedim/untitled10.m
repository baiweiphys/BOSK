
clc;
clear;

%%
S_sk = 2;
kappas_sk = [2,7];

ii = 0;
for s=1:S_sk
    for n=1:2
        for l=1:kappas_sk(s)
            for j=1:l
                % idx = SNLJ2oneDim_sk(kappas_sk, s, n, l, j);
                idx = SNLJ2oneDim_sk_optimized(kappas_sk, s, n, l, j);
                ii = ii + 1;
                fprintf('idx(%d) = %d\n', ii, idx);

            end
        end
    end
end

len = getLen_SNLJ2oneDim(S_sk,kappas_sk,1);


%%
S_sk = 2;
kappas_sk = [2,7];

ii = 0;
for s=1:S_sk
    for l=1:kappas_sk(s)
        for j=1:l+1
            idx = SLJ2oneDim_sk(kappas_sk, s, l, j);
            ii = ii + 1;
            fprintf('idx(%d) = %d\n', ii, idx);
        end
    end
end

len = getLen_SNLJ2oneDim(S_sk,kappas_sk,3);


%%
clc;
clear;
close all;

S_max = 3;
J = 8;
SNJ = 2*S_max*J;
len = getLen_SNJmap2oneDim(S_max,N_max,J);

%
ii = 0;
for s=1:S_max
    for n=1:2
        for j=1:J
            index = SNJmap2oneDim(N_max,J,s,n,j);
            ii = ii + 1;
        end
     end
end

