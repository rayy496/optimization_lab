function out = cg(A,b,x0,maxit,tol)
x = x0;
r = b - A*x;
p = r;
rTr = r.'*r;

r0n = norm(r);
out.relres = zeros(maxit+1,1);
out.relres(1) = 1;

for k = 1:maxit
    Ap = A*p;
    alpha = rTr / (p.'*Ap);

    x = x + alpha*p;
    r = r - alpha*Ap;

    out.relres(k+1) = norm(r)/r0n;
    if out.relres(k+1) < tol
        out.relres = out.relres(1:k+1);
        break
    end

    rTr_new = r.'*r;
    beta = rTr_new / rTr;

    p = r + beta*p;
    rTr = rTr_new;
end

out.x = x;
out.iters = numel(out.relres)-1;
end