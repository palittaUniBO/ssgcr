function [Z1,Core,Z2,res,mem,threshold]=LR_PGMRES(A,B,C1,C2,m,tol,sigmanL,precond,info,opts)
% function [Z1,Z2,res]=LR_FGMRES(A,B,C1,C2,m,tol)
%
% Solve linear matrix equations of the form
% 
%     \sum_{i=1}^p A_i * X * B_i = C_1C2^T
%
% by projection onto the block Krylov subspace 
% K_m=span{vec(C_1*C_2^T),L(vec(C_1*C_2^T)),...,L^{m-1}(vec(C_1*C_2^T))}
% where L=\sum_{i=1}^p B_i^T \otimes A_i   (GMRES)
%
% INPUT
%
% A, B   cells containing the (non) sym coeff.matrices
% C1, C2   block matrices of the rhs
% m   max number of matrix-matrix multiplies
% tol final residual accuracy (backward error)
% normL 2-norm of the operator L
%
% OUTPUT:
%  Z1, Z2   such that Z1*Z2^T is the approx solution
%           (Z is truncated to sing.val >1e-12)
%  res      history of the relative residual norms 
%
% THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR 
% IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS 
% FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR 
% COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER 
% IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN 
% CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. 
%
% -------------------------------------------------------------------------
% REFERENCE:
% D. Palitta and P. Kürschner 
% On the convergence of Krylov methods with low-rank truncations
% Numerical Algorithms (2021) Vol. 88, n. 3, pp. 1383-1417
% -------------------------------------------------------------------------
%
% Copyright (c): D. Palitta, P. Kürschner, November 2020.
%
% ------------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p=length(A);
n=size(C1,1);
n2=size(C2,1);
if p~=length(B)
    error('The number of coefficient matrices in A and B must be the same.\n')
end
if ~exist('opts','var')
    opts.issym=0;
    opts.method='qrsvd';
end

k_max=m;


% compute the initial residual norm
beta=sqrt(trace((C1'*C1)*(C2'*C2)));

%preallocation
e=beta*eye(m+1,1);
T_projected=zeros(m+1,m);
TT_projected=zeros(m+1,m);
H=zeros((m+1),m);
res=ones(1,m);
restilde=ones(1,m);

% fisrt basis vector (in low-rank format)

%%% Preallocation of the matrices for the basis
% V_left=zeros(n,floor(sqrt(n)));
% V_right=zeros(n2,floor(sqrt(n)));
% V_left_tilde=V_left;
% V_right_tilde=V_right;

opts.ort=0;
index=zeros(m,1);
index(2)=size(C1,2);
index_tilde=index;
V_left(:,1:index(2))=C1;
V_right(:,1:index(2))=C2;
Core_matrix=cell(m+1,1);
Xi=cell(m,1);
Xi{1}=zeros(index(2));
Core_matrix{1}=1/beta*eye(index(2));

epsilon=sigmanL*tol/m; 
threshold=zeros(m,1);
mem=zeros(m,1);
mem(1)=2*size(C1,2);
bdim(1)=mem(1);
meminner=zeros(m,1);
threshold(1)=epsilon/beta; 
epsilon_orth=min(threshold(1),tol/m);
    
  
% some preprocess for the preconditioner
if strcmp(precond.method,'mean-based')
    L_P=chol(A{1},'lower');
elseif strcmp(precond.method,'Ullmann')
    L_P=chol(A{1},'lower');
    G=B{1};
    den=trace(A{1}'*A{1});
    ll=length(B);
    if ll>1
        for i=2:length(B)
            G=G+trace(A{i}'*A{1})/den*B{i};
        end
    end
    L_G=chol(G,'lower');
end

for j=1:m
    
    % here you'll have to adjust the routine based on the preconditioner
    % you choose
    if strcmp(precond.method,'mean-based')
        % rank preservation
        V_left_tilde=L_P'\(L_P\V_left(:,index(j)+1:index(j+1)));
        V_right_tilde=V_right(:,index(j)+1:index(j+1));
        Core_matrix_tilde=Core_matrix{j};
    elseif strcmp(precond.method,'Ullmann')
        % rank preservation
        V_left_tilde=L_P'\(L_P\V_left(:,index(j)+1:index(j+1)));
        V_right_tilde=L_G'\(L_G\V_right(:,index(j)+1:index(j+1)));
        Core_matrix_tilde=Core_matrix{j};
    elseif strcmp(precond.method,'two-term')
        
        [V_left_tilde,Core_matrix_tilde,V_right_tilde] = prec_fadi_mod(precond.PREC{1,1},precond.PREC{1,2}, V_left(:,index(j)+1:index(j+1)), ...
            V_right(:,index(j)+1:index(j+1)),Core_matrix{j},precond.PREC{1,3}, precond.PREC{1,4});
        %[V_left_tilde,Core_matrix_tilde,V_right_tilde] = fadi_mod(precond.PREC{1,1},precond.PREC{1,2}, V_left(:,index(j)+1:index(j+1)), ...
        %    V_right(:,index(j)+1:index(j+1)),Core_matrix{j},precond.PREC{1,3}, precond.PREC{1,4});

    
    end
    
    % multiply the last basis vector (in low-rank form) by L    
    s=size(V_left_tilde,2);
    left=zeros(n,p*s);
    right=zeros(n2,p*s);

    Theta=[];
    for i=1:p
        left(:,(i-1)*s+1:i*s)= A{i}*V_left_tilde;
        right(:,(i-1)*s+1:i*s)= B{i}'*V_right_tilde;
        Theta=blkdiag(Theta,Core_matrix_tilde);
    end
    
    % left*right' corresponds to the exact multiplication
    % L(vec(VV1{j}*VV2{j}'))
    % we now truncate left*right'
    opts.it=j;
   
    [V1,core,V2,err,~,~]=my_trunc(left,[],Theta,right,[],threshold(j),opts);
        
    if info>1
        fprintf('It: %3d, MVdim %d, MV trunctol %10.5e, error %2.1e, truncdim %d \n',j,size(left,2),threshold(j),err,size(V1,2))
    end
    
    % ortogonalize V1 and V2 w.r.t the previous basis vectors (re-orth modified gram-schmidt)
    basesize_inc=size(V1,2)+sum(bdim(max(1,j-k_max):j));
    for l=1:2        
        k_min=max(1,j-k_max);
        Theta=eye(index(j+1)+size(V1,2));
        
        for kk=k_min:j
                        
            gamma=trace((core'*V1'*V_left(:,index(kk)+1:index(kk+1)))*Core_matrix{kk}*(V_right(:,index(kk)+1:index(kk+1))'*V2));
            H(kk,j)=H(kk,j)+gamma;
            Theta(size(V1,2)+index(kk)+1:size(V1,2)+index(kk+1),size(V1,2)+index(kk)+1:size(V1,2)+index(kk+1))=-gamma*eye(index(kk+1)-index(kk));
            
       
        end
        err=0;
      
        if l==2
            opts.ort=1;
            opts.core=Core_matrix;
            [V1,Core_matrix{j+1},V2,Tnewcolumn,Xi{j+1},et]=my_trunc(V1,V_left(:,1:index(kk+1)),blkdiag(core,Core_matrix{1:j})*Theta,V2,...
                V_right(:,1:index(kk+1)),epsilon_orth,opts,index(1:kk+1));
            opts.ort=0;
        else
            opts.ort=0;
            [V1,core,V2,~,~,et]=my_trunc(V1,V_left(:,1:index(kk+1)),blkdiag(core,Core_matrix{1:j})*Theta,V2,...
                V_right(:,1:index(kk+1)),epsilon_orth,opts,index(1:kk+1));
        end
        
        if info>1 
            err=err+et; 
        end
       
    end

    
    % orthonormalize the last basis vector
    if (j<=m)

        index(j+2)=index(j+1)+size(V1,2);
        norm_V1V2T=norm(Core_matrix{j+1},'fro');
        Core_matrix{j+1}=Core_matrix{j+1}/norm_V1V2T;
        V_left(:,index(j+1)+1:index(j+2))=V1;
        V_right(:,index(j+1)+1:index(j+2))=V2;
        H(j+1,j)=norm_V1V2T;
    end
    
    if j==1
        T_projected(1,1)=Tnewcolumn;
        T_projected(2,1)=0;
        TT_projected(1,1)=norm(Xi{2},'fro')^2;
        
    elseif j==2
        T_projected(1:2,2)=Tnewcolumn;
        T_projected(3,2)=0;
        T_projected(3,1)=trace((V_right(:,index(2)+1:index(3))'*V2)*Core_matrix{j+1}'*(V1'*V_left(:,index(2)+1:index(3)))*Xi{2});
          
        TT_projected(2,2)=norm(Xi{3},'fro')^2;
        TT_projected(1,2)=trace(Xi{2}'*((V_left(:,index(2)+1:index(3))'*V_left(:,index(3)+1:index(4)))*Xi{3}*...
            (V_right(:,index(3)+1:index(4))'*V_right(:,index(2)+1:index(3)))));
        TT_projected(2,1)=TT_projected(1,2);
    else
        T_projected(1:j,j)=Tnewcolumn;
        T_projected(j+1,j)=0;
       
        % compute the first j-2 entries of the last row
        for i=1:j-2
            
           T_projected(j+1,i)=trace((V_right(:,index(i+1)+1:index(i+2))'*V2)*Core_matrix{j+1}'*...
           (V1'*V_left(:,index(i+1)+1:index(i+2)))*Xi{i+1});
           
           TT_projected(i,j)=trace(Xi{i+1}'*((V_left(:,index(i+1)+1:index(i+2))'*V_left(:,index(j+1)+1:index(j+2)))*Xi{j+1}*...
            (V_right(:,index(j+1)+1:index(j+2))'*V_right(:,index(i+1)+1:index(i+2)))));
           
         
        end
        
        TT_projected(j-1,j)=trace(Xi{j}'*((V_left(:,index(j)+1:index(j+1))'*V_left(:,index(j+1)+1:index(j+2)))*Xi{j+1}*...
            (V_right(:,index(j+1)+1:index(j+2))'*V_right(:,index(j)+1:index(j+1)))));
           
        TT_projected(j,1:j-1)=TT_projected(1:j-1,j)';
        TT_projected(j,j)=norm(Xi{j+1},'fro')^2;
    end
            
   
    % solve the normal equations
    y=(H(1:j+1,1:j)'*H(1:j+1,1:j)+H(1:j+1,1:j)'*T_projected(1:j+1,1:j)+T_projected(1:j+1,1:j)'*H(1:j+1,1:j)+TT_projected(1:j,1:j))\...
          (H(1:j+1,1:j)'*e(1:j+1)+beta*T_projected(1,1:j)');
    
    % compute the 'inexact' residual
    restilde(j+1)=sqrt(abs(y'*(H(1:j+1,1:j)'*e(1:j+1)+beta*T_projected(1,1:j)')-beta^2));
    
    % Update the upper bound on the true relative residual norm
    res(j+1)=(restilde(j+1)+abs(y)'*threshold(1:j)+j/m*tol*norm(y,1))/beta;
    
    % update the threshold for the truncation
    %sigma=min(svd(H(1:j,1:j)));
    threshold(j+1)=epsilon/(2*restilde(j+1));
  
  
    bdim(j+1)= index(j+2);
    
    epsilon_orth=min(threshold(j+1),tol/((j+1)*m));
 
    if info>1
        fprintf('It: %3d, fullbasedim %d, orth trunctol %10.5e, error %2.1e, truncdim %d \n',j,sum(bdim(max(1,j-k_max):j))+basesize_inc,epsilon_orth,err,sum(bdim(max(1,j+1-k_max):j+1)))
    end
    if info
         fprintf('It: %3d, Rel. Res: %10.5e, Rank of the whole basis: %3d\n',j,res(j+1),bdim(j+1))
    end

  if (res(j+1)<tol) 
     break
  end

end


% compute the low-rank factors of the solution
Theta=eye(index(j+1));
for kk=1:j
    Theta(index(kk)+1:index(kk+1),index(kk)+1:index(kk+1))=y(kk)*Core_matrix{kk};
end
[Z1,Core,Z2,~,~,~]=my_trunc(V_left(:,1:index(j+1)),[],Theta,V_right(:,1:index(j+1)),[],1e-14,opts);
% here you'll have to adjust the routine based on the preconditioner
% you choose
if strcmp(precond.method,'mean-based')
    % rank preservation
    Z1=L_P'\(L_P\Z1);
elseif strcmp(precond.method,'Ullmann')
    % rank preservation
    Z1=L_P'\(L_P\Z1);
    Z2=L_G'\(L_G\Z2);
    %Core_matrix_tilde=Core_matrix{j};
elseif strcmp(precond.method,'two-term')    
        [Z1,Core,Z2] = prec_fadi_mod(precond.PREC{1,1},precond.PREC{1,2}, ...
            Z1,Z2,Core,precond.PREC{1,3}, precond.PREC{1,4});
end
[Z1,Core,Z2,~,~,~]=my_trunc(Z1,[],Core,Z2,[],1e-14,opts);   
res=res(1:j+1);
threshold=threshold(1:j+1);
mem=zeros(j+1,2);
mem(1:j+1,1)=index(2:j+2)-index(1:j+1);

return
end


