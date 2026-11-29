function [Xkl, Xkc, Xkr, it,resvec] = ssgcr(OP, Cl,Cc,Cr, X0, tol, itmax, toltrank, maxrank, prec, compute_beta,info)
%
% ---------------------- Subspace CR solver -----------------------------------
%
% function [Xkl, Xkc, Xkr, it] = sscrsscr(OP, Cl,Cc,Cr, X0, tol, itmax, toltrank,...
%                                             maxrank, prec, compute_beta,info)
%
% Solve  the multiterm matrix equation
% matrix equation formulation:
%
%         A1 X B1 + A2 X B2 + .... + Ap X Bp = rhs.
%
% INPUTS:
% OP           set of (2, p) matrices s.t. OP{1, j} = Aj and OP{2, j} = Bj
% C            set of 3 matrices such that rhs = C{1}*C{2}*C{3}'
% tol          stopping tolerance. The algorithm terminates if the relative
%              residual norm (or a randomized approximation to it) is
%              lower than tol
% itmax        max number of iterations
% maxrank      truncation value for the rank of all the matrices 
% prec         structure that manages the preconditioning step
% prec.fun     function handle that applies the (outer) preconditioner to
%              the residual matrix
% prec.innerflag string related to the preconditioner for the inner cg.
%                 'one-term': one-term preconditioner (Stochastic Galerkin)
%                 'two-term': two-term preconditioner (Conv-diff)
% compute_beta 1 --> ssgcr(1) 
%              0 --> ssmr     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%           FOR NO PRECONDITIONING SET prec=[] 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% OUTPUTS:
% Xkl, Xkc, Xkr     X = Xkl*Xkc*Xkr' final approximate solution
% it                index of the last iteration performed
% resvec            relative residual norm history 
% -------------------- REFERENCE ------------------------------------------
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


tolAB = 1e-4;                       % stopping tolerance for inner solver
maxit_cg = 1000;                    % max number of inner solver iterations
inner_direct = 4000;                % max size of the inner problem to solve directly
p = size(OP,2);                     % number of terms in the operator

if nargin<12
    info=0;
end

if ~isstruct(maxrank)
    maxrank_scalar=maxrank;
    maxrank=struct;
    maxrank.X=maxrank_scalar;
    maxrank.R=maxrank_scalar;
    maxrank.P=maxrank_scalar;
end

n_A=length(OP{1,1});
n_B=length(OP{2,1});

factor=2;
if n_A > factor*p*maxrank.R

    % Sketching for S^TS-SVD of the residual matrix
    hSl = setup_sketching_handle(size(Cl,1),factor*p*maxrank.R);    
    if n_B > factor*p*maxrank.R
            % Sketching for S^TS-SVD of the residual matrix
            hSr = setup_sketching_handle(size(Cr,1),factor*p*maxrank.R); 
            if info
                disp('randomized version - two-sided projection')
            end
    else
        if info
            disp('randomized version - one-sided projection')
        end
    end
else
    if info
        disp('deterministic version')    
    end
end

% Storing arrays and initial values
it = 1;

% Initial guess 
Xkl = X0{1}; Xkc = X0{2}; Xkr = X0{3};

if norm(Xkc,'fro')==0
    % Residual R0
    Rkl = Cl; Rkc = Cc; Rkr = Cr;
    Xkl = zeros(size(Cl)); Xkc = zeros(size(Cc)); Xkr = zeros(size(Cr));
else
    left=Cl;
    center=Cc;
    right=Cr;
    for i=1:p
        left=[left,OP{1,i}*X0{1}];
        center=blkdiag(center,-X0{2});
        right=[right,OP{2,i}'*X0{3}];   
    end
    [Rkl,Rkc,Rkr]=basis_trunc(left,center,right,toltrank,maxrank.R); 

end

norm0=sqrt(trace((Rkl'*Rkl*Rkc)*(Rkr'*Rkr*Rkc')));
resvec=zeros(itmax,1);

if  not(isempty(prec))
    [Zkl,Zkc,Zkr]=prec.fun(Rkl,Rkc,Rkr);
  
    % Directions
    [Pl,Pc,Pr]=basis_trunc(Zkl,Zkc,Zkr,toltrank,maxrank.P);
   
else
    % No preconditioner
    % Directions
    [Pl,Pc,Pr]=basis_trunc(Rkl,Rkc,Rkr,toltrank,maxrank.P); 

end

fprintf('It\t Rel. Res.\t  X\t P \t R\n')   


% Start iteration
while it<=itmax

   % Compute alpha
   optot=0;
   RHS=0;
   OP_projected=cell(2,p^2); 
   dim_inner=prod(size(Pl,2)*size(Pr,2));
   for i=1:p
        for j=1:p
           OP_projected{1,(i-1)*p+j} = (Pl'*OP{1,i}')*(OP{1,j}*Pl);
           OP_projected{2,(i-1)*p+j} = (Pr'*OP{2,j})*(OP{2,i}'*Pr);

           if dim_inner<inner_direct
            optot=optot+kron(OP_projected{2,(i-1)*p+j}',OP_projected{1,(i-1)*p+j});
           end
        
        end
        % ********** APPLY THE OPERATOR ALSO TO THE RHS
        RHS = RHS+(Pl'*(OP{1,i}'*Rkl))*Rkc*((Rkr'*OP{2,i}')*Pr);
   end

    % call inner solver
       rhs = RHS(:);
    if dim_inner<inner_direct
       optot=(optot+optot')/2;
       Loptot=chol(optot,'lower');
       uk=Loptot'\(Loptot\rhs);  
    else
       nk=size(RHS,1);
       ng=size(RHS,2);
       data.terms=p;
       data.dim=size(RHS);
       data.OP=OP_projected;
       
       if isfield(prec,'innerflag')
           if strcmp(prec.innerflag,'one-term') %%% Stochastic Galerkin problem
               KL=chol(OP_projected{1,1},'lower');
               prec_inner=@(x)(reshape(KL'\(KL\(reshape(x,nk,ng))/OP_projected{2,1}),nk*ng,1));
           elseif strcmp(prec.innerflag,'two-term')
               %%% Control & conv-diff problem
               [QA,TA]=schur(OP_projected{1,1});
               [QB,TB]=schur(OP_projected{2,p+2});
               prec_inner=@(x)(reshape(QA*lyap(TA,TB,-QA'*reshape(x,nk,ng)*QB)*QB',nk*ng,1));
           end
       else
           % no preconditioner
           prec_inner=@(x) x;
       end
       [uk,~,~,iter_cg]=pcg(@(x)Mxv(x,data),rhs,tolAB,maxit_cg,prec_inner);
       iter_PCG_alpha=iter_cg; 

    end
    Uk = reshape(uk, [size(Pl,2), size(Pr,2)]);     % alpha_k

    % update the iterative solution
    if it==0       
        Xkl = Pl;     Xkc=Uk;      Xkr = Pr;
    else
        Xkc=blkdiag(Uk,Xkc);
    end

    % Truncate the updated solution
    if it>0
        [Xkl,Xkc,Xkr]=basis_trunc([Pl,Xkl],Xkc,[Pr,Xkr],toltrank,maxrank.X);
        
        if isempty(Xkc)
           Xkl=zeros(size(Pl,1),1);
           Xkc=0;
           Xkr=zeros(size(Pr,1),1);
        end

    end 

    % Update 'quasi'-residual matrix
    if n_A > factor*p*maxrank.R && n_B > factor*p*maxrank.R
        % two-sided projection
        [Rkl,Rkc,Rkr,norm_res]=update_STSsvd(Cl, Cc, Cr, OP, Xkl, Xkc, Xkr, ...
            toltrank, maxrank.R, hSl, hSr);
    elseif n_A > factor*p*maxrank.R
        % one-sided projection
        [Rkl,Rkc,Rkr,norm_res]=update_STSsvd(Cl, Cc, Cr, OP, Xkl, Xkc, Xkr, ...
            toltrank, maxrank.R, hSl);
    else
        % deterministic
        [Rkl, Rkc, Rkr,norm_res] = update_determin(Cl, Cc, Cr, OP, Xkl, Xkc, Xkr,...
            toltrank, maxrank.R);
    end

    % check stopping criterion based on residual norm
    if norm_res<tol*norm0 || it==itmax
        if info
            fprintf('%d\t %.4e\t  %d\t %d \t %d\n',[it, norm_res/norm0, min(size(Xkc)), ...
                min(size(Pc)), min(size(Rkc))])
            if dim_inner>=inner_direct
                fprintf('PCG its for alpha: %d\n',iter_PCG_alpha)
            end
        end
       resvec(it)=norm_res/norm0;
       resvec=resvec(1:it);
       break
    end
    
    % Apply Preconditioner
    if not(isempty(prec))
        [Zkl,Zkc,Zkr]=prec.fun(Rkl,Rkc,Rkr);
    else
        Zkl=Rkl;
        Zkc=Rkc;
        Zkr=Rkr;
    end

    if compute_beta
        % Compute beta_k if requested
        RHS=0;
        for i=1:p
            for j=1:p        
                RHS = RHS+(Pl'*OP{1,i}')*(OP{1,j}*Zkl)*Zkc*(Zkr'*OP{2,j})*(OP{2,i}'*Pr);
            end        
        end
        rhs = -RHS(:);

        % call inner solver
        if dim_inner<inner_direct
           vk=Loptot'\(Loptot\rhs);
        else
           [vk,~,~,iter_pcg_beta]=pcg(@(x)Mxv(x,data),rhs,tolAB,maxit_cg,prec_inner);    
        end
        clear KL
        Vk = reshape(vk, [size(Pl,2), size(Pr,2)]) ;    % beta_k
       
        % Update and truncate directions
        if not(isempty(prec))
            [Pl,Pc,Pr]=basis_trunc([Pl,Zkl],blkdiag(Vk,Zkc),[Pr,Zkr],toltrank,maxrank.P); 
        else
            [Pl,Pc,Pr]=basis_trunc(Rkl, blkdiag(Rkc, Vk), Rkr,toltrank,maxrank.P);
        end

    else
        % no beta, set P=Z (with truncation)
        [Pl,Pc,Pr]=basis_trunc(Zkl, Zkc, Zkr,toltrank,maxrank.P);
    end

     clear QPl QPr RPl RPr Zkl Zkc Zkr 

    if info
        fprintf('%d\t %.4e\t  %d\t %d \t %d\n',[it, norm_res/norm0, min(size(Xkc)), ...
        min(size(Pc)), min(size(Rkc))])
        if dim_inner>=inner_direct
            fprintf('PCG its for alpha: %d\n',iter_PCG_alpha)
            if compute_beta
                fprintf('PCG its for beta: %d\n',iter_pcg_beta)
            end
        end
    end
            
    resvec(it)=norm_res/norm0;

    it=it+1;
end 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Residual update functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [Rkl,Rkc,Rkr,norm_res] = update_STSsvd(Cl, Cc, Cr, OP, Xkl, Xkc, Xkr, ...
        toltrank, maxrank, hSl,hSr)
% compute the S^TS-SVD of Rkl*Rkc*Rkr^T.
if nargin < 11
    % here it is critical that the column dimension of the residual matrix is
    % much smaller than its row dimension
    % This is used to compute the S^TS,F-norm of the residual matrix *before*
    % truncation and to perform the truncation as well
    term1 = hSl(Cl)*(Cc*Cr');
    for i=1:length(OP)
        wrk1=hSl(OP{1,i}*Xkl);
        wrk2=OP{2,i}'*Xkr;
        term1=term1-wrk1*(Xkc*wrk2');
    end

    clear wrk1 wrk2
    [~,RR]=qr(term1,0);
    [~,S,V]=svd(RR,0);
    clear term1
    ll=diag(S);
    norm_res=norm(ll);
    index_svd=min(find(ll/ll(1)>=toltrank,1,'last'),maxrank);

    Rkc = S(1:index_svd,1:index_svd);
    Rkr = V(:,1:index_svd);
    % recover the left-singular vectors
    % Rkl will no longer be orthogonal, but S^TS-orthogonal
    % this should be no issue
    Vtrans=Rkr/Rkc;
    Rkl = Cl*(Cc*(Cr'*Vtrans));
    for i=1:length(OP)
        wrk1=OP{1,i}*Xkl;
        wrk2=OP{2,i}'*Xkr;
        Rkl=Rkl-wrk1*(Xkc*(wrk2'*Vtrans));
    end
else
    termL = hSl(Cl);
    termR=hSr(Cr);
    termC=Cc;
    for i=1:length(OP)
        termL=[termL,hSl(OP{1,i}*Xkl)];
        termR=[termR,hSr(OP{2,i}'*Xkr)];
        termC=blkdiag(termC,-Xkc);
    end
    [~,RL]=qr(termL,0);
    [~,RR]=qr(termR,0);
    [U,S,V]=svd(RL*termC*RR');
    clear termL termR termC
    ll=diag(S);
    norm_res=norm(ll);
    index_svd=min(find(ll/ll(1)>=toltrank,1,'last'),maxrank);

    Rkc = S(1:index_svd,1:index_svd);
    % Rkl will no longer be orthogonal, but S^TS-orthogonal, same for Rkr
    % this should be no issue
    [Ul,Sl,Vl]=svd(RL);
    sl=diag(Sl);
    indexl=min(find(sl/sl(1)>=toltrank,1,'last'));
    Utilde=Vl(:,1:indexl)*(diag(1./sl(1:indexl))*(Ul(:,1:indexl)'*U(:,1:index_svd)));
    [Ur,Sr,Vr]=svd(RR);
    sr=diag(Sr);
    indexr=min(find(sr/sr(1)>=toltrank,1,'last'));
    Vtilde=Vr(:,1:indexr)*(diag(1./sr(1:indexr))*(Ur(:,1:indexr)'*V(:,1:index_svd)));

    Rkl=Cl*Utilde(1:size(Cl,2),:);
    Rkr=Cr*Vtilde(1:size(Cr,2),:);
    indexL=size(Cl,2);
    indexR=size(Cr,2);
    for i=1:length(OP)
        Rkl=Rkl+OP{1,i}*(Xkl*Utilde(indexL+1:indexL+size(Xkl,2),:));
        Rkr=Rkr+OP{2,i}'*(Xkr*Vtilde(indexR+1:indexR+size(Xkr,2),:));
        indexL=indexL+size(Xkl,2);
        indexR=indexR+size(Xkr,2);    
    end
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Update residual - determin
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [Rkl,Rkc,Rkr,norm_res] = update_determin(Cl, Cc, Cr, OP, Xkl, Xkc, Xkr, ...
        toltrank, maxrank)

% Compute L(X)
AX1{1}=OP{1,1}*(Xkl*Xkc);
AX2{1}=OP{2,1}'*Xkr;
for k=2:length(OP)
    AX1{k}=OP{1,k}*(Xkl*Xkc);
    AX2{k}=OP{2,k}'*Xkr;
end

Rkl = [Cl cell2mat(AX1)];
Rkc = blkdiag(Cc,-speye(length(OP)*size(Xkr,2)));
Rkr = [Cr cell2mat(AX2)];

[Rkl,Rkc,Rkr]=basis_trunc(Rkl,Rkc,Rkr,toltrank,maxrank);
norm_res=norm(diag(Rkc));    

end % end of update_determin


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [Wl,Wc,Wr]=basis_trunc(Vl,Vc,Vr,toltrank,maxrank)

tol=1e-14;
[u1,s1,v1]=svd(Vl,0);
indxl=sum(diag(s1)/s1(1,1)>=tol);
[u2,s2,v2]=svd(Vr,0);
indxr=sum(diag(s2)/s2(1,1)>=tol);
[Wl, Wc, Wr] = svd(full(s1(1:indxl,:)*v1'*Vc*(s2(1:indxr,:)*v2')'),0);
indxc=min(sum(diag(Wc)/Wc(1,1)>=toltrank),maxrank);
Wl=u1(:,1:indxl)*Wl(:,1:indxc);
Wr=u2(:,1:indxr)*Wr(:,1:indxc);
Wc=Wc(1:indxc,1:indxc);
end

