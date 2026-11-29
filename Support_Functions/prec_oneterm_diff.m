function [Zl,Zc,Zr] = prec_oneterm_diff(Rl,Rc,Rr,A,B,S)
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

na=size(A,1);
nb=size(B,1);
x =Rl(1:na,:);
y =Rl(na+1:na+nb,:);
wrk1=A\x;
wrk2=-B*wrk1+y;
wrk3=S\wrk2;
Zl = [wrk1+A\( B'*wrk3); -wrk3];
Zc = Rc;
Zr = Rr; 

end
