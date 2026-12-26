function idx = SNLJ2oneDim_sk_optimized(kappas_sk, s, idx_n, l, j)
    % 1. Validate input parameters
    % idx_n corresponds to n = -1 (1) or n = 1 (2)
    if idx_n < 1 || idx_n > 2
        error('idx_n must be 1 or 2');
    end
    if l < 1 || l > kappas_sk(s)
        error('l must be in the range 1 to kappas_sk(s)');
    end   
    if j < 1 || j > l
        error('j must be in the range 1 to l');
    end

    % Initialize index
    idx = 0;

    % 2. Calculate total elements for blocks before index s (O(s) complexity)
    % For each i < s, there are 2 n-values.
    % Each n-value contains sum_{k=1}^{kappa} k = k(k+1)/2 elements.
    % Total per s: 2 * [k(k+1)/2] = k*(k+1)
    for i = 1:(s-1)
        k = kappas_sk(i);
        idx = idx + k * (k + 1);
    end

    % 3. Calculate offset for the previous n within the current s (O(1) complexity)
    % If idx_n = 2, skip the elements belonging to the first n-value.
    if idx_n > 1
        k_curr = kappas_sk(s);
        idx = idx + k_curr * (k_curr + 1) / 2;
    end

    % 4. Calculate offset for previous l-rows within the current (s, n) (O(1) complexity)
    % Using arithmetic progression formula: sum_{i=1}^{l-1} i = (l-1)*l / 2
    if l > 1
        idx = idx + (l - 1) * l / 2;
    end

    % 5. Add the offset for the current index j
    idx = idx + j;

end