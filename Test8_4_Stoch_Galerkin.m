% Script related to the numerical experiment reported in section 8.4 - Test Problem 1
% (Table 4) of
%
% A class of low-rank short recurrences for nonsymmetric linear matrix equations
% D. Palitta, C. E. Powell, V. Simoncini
% Accepted for publication in SIAM Journal on Scientific Computing (Nov. 2026).
%
% Two data files are provided for two specific choices of discretisation.
% After loading the appropriate .mat file for the chosen discretisaton size, 
% the script calls the main solver ssgcr.m
% -------------------------------------------------------------------------
%
% Copyright (c): D. Palitta, C. E. Powell, V. Simoncini, November 2026.
%
% ------------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
addpath(genpath('./Data'))
addpath(genpath('./Support_Functions'))

test=input('What dataset?\n 1: nh=49152, M=5, and q=6 (nq=462)\n 2: nh=49152, M=9, and q=6 (nq=2002)\n');
if test==1
    load Data/fastcase_M5_q6_l7.mat % equation with nh=49152 ,M=5, and q=6 (nq=462)
elseif test==2
    load Data/fastcase_M9_q5_l7.mat % equation with nh=49152 ,M=9, and q=6 (nq=2002)
else
    error('Value invalid')
end

p=length(K);
OP=cell(2,p);
for i=1:p
    OP{1,i}=K{i};
    OP{2,i}=G{i};
end
%clear K G
C{1}=full(rhs1); 
C{2}=1;
C{3}=full(rhs2);
normC=sqrt(trace((C{1}'*C{1}*C{2})*(C{3}'*C{3}*C{2}')));
Cl=C{1};
Cc=C{2};
Cr=C{3};

% building the preconditioner
PREC{1,1}=OP{1,1};
PREC{1,2}=speye(size(OP{2,1}));
PREC{3,2}=size(A{1},1);
PREC{3,1}=size(B,1);
nb=PREC{3,1}; na=PREC{3,2};
A0_approx=spdiags(diag(A{1}),0,na,na); % using diag(A0) 
S0_approx=B/A0_approx*B';              % using diag(A0) 
prec.fun= @(Rkl,Rkc,Rkr)prec_oneterm_diff(Rkl,Rkc,Rkr,A0_approx,B,S0_approx); 

fprintf('M=%d, nh=%d, nq=%d\n',p-1,size(K{1},1),size(G{1},1))

% Other SSCR inputs - change as needed
tol=1e-6;
itmax=20;
toltrank=1e-8;
maxrank=40;
X0{1}=zeros(size(Cl));
X0{2}=zeros(size(Cc));
X0{3}=zeros(size(Cr));
info=1;
prec.innerflag='one-term';

fprintf('****** SSGCR(1) ******\n')
compute_beta = 1; %sscr
tt=tic;
[Xkl, Xkc, Xkr, it,resvec_ssgcr] = ssgcr(OP, Cl,Cc,Cr, X0, tol, ...
    itmax, toltrank, maxrank, prec, compute_beta,info);
time_sscr=toc(tt);

% compute real residual norm afterwards
termL=[C{1}];
termC=-C{2};
termR=[C{3}];
for i=1:p
    termL=[termL,OP{1,i}*Xkl];
    termC=blkdiag(termC,Xkc);
    termR=[termR,OP{2,i}'*Xkr];
end
[~,R1]=qr(termL,0);
[~,R2]=qr(termR,0);
realres=norm(R1*termC*R2','fro');
fprintf('Running time: %e Real Residual Norm: %e\n',time_sscr,realres/normC)

              
fprintf('****** SSMR ******\n')
compute_beta = 0; %SSMR        
tt=tic;
[Xkl, Xkc, Xkr, it,resvec_ssmr] = ssgcr(OP, Cl,Cc,Cr, X0, tol, ...
        itmax, toltrank, maxrank, prec, compute_beta,info);
time_steep=toc(tt);

% compute real residual norm afterwards
termL=[C{1}];
termC=-C{2};
termR=[C{3}];
for i=1:p
    termL=[termL,OP{1,i}*Xkl];
    termC=blkdiag(termC,Xkc);
    termR=[termR,OP{2,i}'*Xkr];
end
[~,R1]=qr(termL,0);
[~,R2]=qr(termR,0);
realres=norm(R1*termC*R2','fro');
fprintf('Running time: %e Real Residual Norm: %e\n',time_steep,realres/normC)

