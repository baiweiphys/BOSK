function V = get_eigenvectors(M, lambda)
% Compute eigenvectors for given eigenvalues.
% M      : n-by-n matrix
% lambda : vector of eigenvalues (length b)
% V      : n-by-b matrix of normalized eigenvectors

n = size(M, 1);
b = length(lambda);
V = zeros(n, b);

for i = 1:b
    A = M - lambda(i) * eye(n);
    
    % null-space method
    v = null(A);
    
    % more robust alternative with SVD
    % [~, S, W] = svd(A);
    % [~, idx] = min(diag(S));
    % v = W(:, idx);
    
    v = v(:, 1);              % first vector if degenerate
    v = v / norm(v);          % normalize
    
    % fix global phase
    [~, idx] = max(abs(v));
    v = v * exp(-1i * angle(v(idx)));
    
    V(:, i) = v;
end
end