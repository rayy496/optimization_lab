function [f,g] = quad_fgh(A,b,x)
% f(x)=1/2 x'Ax - b'x, g=Ax-b
g = A*x - b;
f = 0.5*(x.'*(A*x)) - b.'*x;
end