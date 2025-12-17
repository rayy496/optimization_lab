clear; clc;

n = 200;
kappas = [10 1e2 1e3 1e4];
maxit = 5000;
tol = 1e-8;

figure; hold on; grid on;

for i = 1:numel(kappas)
    kappa = kappas(i);
    [A,b,xstar,lam] = make_spd(n,kappa,100+i);

    x0 = zeros(n,1);

    % Fixed-step GD: alpha = 1/lambda_max is safe
    alpha = 1/max(lam);

    outSD = steepest_ls(A,b,x0,2000,tol);
    outCG = cg(A,b,x0,n,tol);           % CG typically <= n steps
    outGD = gd_fixed(A,b,x0,alpha,maxit,tol);

    semilogy(0:outSD.iters, outSD.relres, '-');
    semilogy(0:outCG.iters, outCG.relres, '--');
    semilogy(0:outGD.iters, outGD.relres, ':');

    legendEntries{3*i-2} = sprintf('SD (LS), \\kappa=%g',kappa);
    legendEntries{3*i-1} = sprintf('CG, \\kappa=%g',kappa);
    legendEntries{3*i}   = sprintf('GD, \\kappa=%g',kappa);
end

xlabel('iteration');11
ylabel('||r_k|| / ||r_0||');
legend(legendEntries,'Location','southwest');
title('Residual decay vs condition number');