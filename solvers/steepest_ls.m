function out = steepest_ls(A,b,x0,maxit,tol)
x = x0;
r = b - A*x;  % residual
r0n = norm(r);

out.relres = zeros(maxit+1,1);
out.relres(1) = norm(r)/r0n;

for k = 1:maxit
    g = -r;              % gradient = Ax-b = -r
    Ag = A*g;
    alpha = (g.'*g)/(g.'*Ag);  % exact line search for quadratics

    x = x - alpha*g;
    r = b - A*x;

    out.relres(k+1) = norm(r)/r0n;

    if out.relres(k+1) < tol
        out.relres = out.relres(1:k+1);
        break
    end
end

out.x = x;
out.iters = numel(out.relres)-1;
end