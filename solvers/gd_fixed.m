function out = gd_fixed(A,b,x0,alpha,maxit,tol)
x = x0;
r = b - A*x;
r0n = norm(r);

out.relres = zeros(maxit+1,1);
out.relres(1) = norm(r)/r0n;

for k = 1:maxit
    g = A*x - b;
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