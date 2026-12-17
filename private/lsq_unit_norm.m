function x = lsq_unit_norm(A, b)

% LSQ_UNIT_NORM finda a minimum norm solution to a linear system of equations under
% the constraint of the solution having a norm of one.
%
% Use as
%   x = lsq_unit_norm(A, b)
% this returns x with min ||A*x - b|| subject to ||x|| = 1

[m, n] = size(A);
[dum1, nb] = size(b);

if nb>1
  % use recursion to solve it for each column of b
  x = nan(n, nb);
  for i=1:nb
    x(:,i) = lsq_unit_norm(A, b(:,i));
  end
  return
end

[U, S, V] = svd(A, 'econ');
s = diag(S);
r = sum(s > max(m, n) * eps(s(1)));                % numerical rank
s = s(1:r);
U = U(:, 1:r);
V = V(:, 1:r);
beta = U' * b;

xl  = @(l) V * (s .* beta ./ (s.^2 + l));          % x(lambda)
phi = @(l) sum((s .* beta).^2 ./ (s.^2 + l).^2);   % ||x(lambda)||^2

if r < n && phi(0) <= 1                            % exact fit, pad with null-space vector
  [dum1, dum2, W] = svd(A);
  N = W(:, r+1:end);
  x0 = xl(0);
  x  = x0 + sqrt(1 - x0' * x0) * N(:, 1);
  return
end

if r == n
  lo = -s(end)^2 * (1 - 1e-12);
else
  lo = 0;
end                                            % lambda > -sigma_min^2
hi = max(norm(A' * b), 1);                     % ||x(lambda)|| <= ||A'b||/lambda
g  = @(l) 1 / sqrt(phi(l)) - 1;                % nearly linear in lambda
lam = fzero(g, [lo, hi]);
x = xl(lam);
end

