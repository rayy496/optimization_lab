function [A,b,xstar,lam] = make_spd(n,kappa,seed)
if nargin >= 3, rng(seed); end

% Orthonormal Q via QR
[Q,~] = qr(randn(n),0);

% Eigenvalues from 1 to kappa (log-spaced)
lam = logspace(0, log10(kappa), n).';
A = Q*diag(lam)*Q.';

% Ground-truth solution and b
xstar = randn(n,1);
b = A*xstar;
end