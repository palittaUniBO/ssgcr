% Script related to the numerical experiment in section 7.1 of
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
addpath(genpath('./Data'))
addpath(genpath('./Support_Functions'))
% problem dimensions to be tested
n_vec=2.^(10:14);
% viscosity parameters to be tested
epsilon_vec=[1e-1 1e-2];

for epsilon=epsilon_vec
    for n=n_vec
        % mesh size
        h=2/(n-1);
        % construct data for equation and preconditioner
        [OP{1,1},OP{1,3},OP{1,4},OP{2,2},OP{2,4},...
            OP{2,3},C{1},C{2},C{3}]=build1(h,epsilon,n);
        OP{1,2}=speye(n);
        OP{2,1}=speye(n);
        PREC{1,1}=OP{1,1};
        PREC{1,2}=OP{2,2};

        p=length(OP);

        % ADI parameters for approximating the action of the inverse of the
        % two-term preconditioner
        opts.tol=1e-1;
        a = eigs(.5*(PREC{1,1}+PREC{1,1}'), 10, 'smallestreal','Tolerance',1e-1,'MaxIterations',5000,'SubspaceDimension',100);
        b = eigs(.5*(PREC{1,1}+PREC{1,1}'), 10, 'largestreal','Tolerance',1e-1,'MaxIterations',5000,'SubspaceDimension',100);
        c = eigs(.5*(PREC{1,2}+PREC{1,2}'), 10, 'smallestreal','Tolerance',1e-1,'MaxIterations',5000,'SubspaceDimension',100);
        d = eigs(.5*(PREC{1,2}+PREC{1,2}'), 10, 'largestreal','Tolerance',1e-1,'MaxIterations',5000,'SubspaceDimension',100);
        % the number of poles is equal to the number of ADI its that are
        % goig to be performed
        [pp, qq] = zolotarev_poles(8, a(1), b(1), c(1), d(1));
        PREC{1,3}=pp;
        PREC{1,4}=qq;
        
        % solver parameters
        normC=sqrt(trace((C{1}'*C{1}*C{2})*(C{3}'*C{3}*C{2}')));
        tol=1e-6;
        itmax=50;
        toltrank=1e-10;
        if epsilon==1e-1
            maxrank=50;
        elseif epsilon==1e-2
            maxrank=70;
        end

        fprintf('n: %d, epsilon: %e\n',n,epsilon)
        fprintf('PRECOND: SYMMETRIC (Laplacian)\n')
        
        prec.fun= @(Rkl,Rkc,Rkr) prec_fadi_mod(PREC{1,1},PREC{1,2}, -Rkl, Rkr, Rkc,...
            PREC{1,3}, PREC{1,4});
        prec_fun=prec.fun;
        Cl=C{1};
        Cc=C{2};
        Cr=C{3};
        X0{1}=zeros(size(Cl));
        X0{2}=zeros(size(Cc));
        X0{3}=zeros(size(Cr));
        info=1;
        prec.innerflag='two-term';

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

       
        clear Xkl Xkc Ckr termL termC termR
        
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

        clear Xkl Xkc Ckr termL termC termR

        % %%
        if epsilon==1e-1 % it does not converge in 50 its for epsilon==1e-2
        fprintf('****** Low-rank GMRES ******\n')
        % 
        for i=1:4
            A{i}=OP{1,i};
            B{i}=OP{2,i};
        end
        C1=C{1}*C{2};
        C2=C{3};
        info=1;
        opts.method='qrsvd';
        precond.method='two-term';
        precond.PREC=PREC;
        precond.P1=PREC{1,1};
        precond.P2=PREC{1,2};
        m=50;
        precond.method='two-term';
        precond.flex=1;
        truncopts.method='qrsvd';
        sigmanL=1e2*svds(A{1},1,'smallest',opts);      
        % call low-rank PGMRES 
        tt=tic;
        [Xkl,Xkc,Xkr,res,mem,threshold]=LR_PGMRES(A,B,C1,C2,m,tol,sigmanL,precond,info,opts);
        time_GMRES=toc(tt);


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
        fprintf('Running time: %e Real Residual Norm: %e\n',time_GMRES,realres/normC)
        end
        clear Xkl Xkc Ckr termL termC termR
            
    end
end
