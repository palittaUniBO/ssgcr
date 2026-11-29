function hS = setup_sketching_handle(N,s)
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

rng('default')
E = spdiags(2*round(rand(N,1))-1,0,N,N); % Rademacher
D = speye(N); D = D(randperm(N,s),:);
hS = @(X) D*dct(E*X)/sqrt(s/N);

