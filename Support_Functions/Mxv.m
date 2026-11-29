function u = Mxv(rhs,data)
% Support function to replicate the numerical experiment in 
%
% A class of low-rank short recurrences for nonsymmetric linear matrix equations
% D. Palitta, C. E. Powell, V. Simoncini
% Accepted for publication in SIAM Journal on Scientific Computing (Nov. 2026).
% -------------------------------------------------------------------------
%
% Copyright (c): D. Palitta, C. E. Powell, V. Simoncini, November 2026.
%
% ------------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

OP_projected=data.OP;
p=data.terms;
dd=data.dim;
n1=dd(1);
n2=dd(2);

V=reshape(rhs,n1,n2);
U=0;
for i=1:p
   for j=1:p
       U=   U+ OP_projected{1,(i-1)*p+j}*V*OP_projected{2,(i-1)*p+j};
   end
end
u=U(:);

