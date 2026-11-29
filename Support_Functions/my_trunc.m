function [G,D,H,Tnewcolumn,Xi,err] = my_trunc(V1new,VV1,Dold,V2new,VV2,trunctol,opts,index)
% truncation of a factored matrix
% G0,D0,H0 - factors of matrix G0*D0*H0'
% trunctol - truncation tolerance: all svals & svecs with 
%           sigma/sigma_max<trunctol are neglected
% opts      - various options
% G,D,H - factors after truncation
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

Gold=[V1new,VV1];
Hold=[V2new,VV2];    

if ~exist('opts','var')
    opts.issym=0;
    opts.method='qrsvd';
    opts.maxcol=size(Gold,2);
end
if ~exist('H0', 'var') || ~isfield(opts,'issym')
    issym = false;
else
    issym=opts.issym;
end
if ~exist('D','var'), D=1; end



switch(opts.method)
    case 'qrsvd'
        [G,Sigma] = qr(full(Gold),0);
        if ~issym
            [H,Sigma2] = qr(full(Hold),0);  
            [Q,s,Q2] = svd(full(Sigma*(Dold*Sigma2')),0);
        else
            [Q,s]=eig(Sigma*Dold*Sigma'); 
            [~, ord] = sort(diag(abs(s)), 'descend');
            s = s(ord, ord); Q = Q(:, ord);
        end
        maxsig = max(abs(diag(s)));
        rk = sum(diag(abs(s)) >= trunctol*maxsig);
        rk = min([rk,size(Q,2),size(Q2,2)]); %safe guard
        if rk<size(s,2); err = sum(abs(diag(s(rk+1,rk+1))));else, err=0; end

        if ~issym
            G = G*Q(:,1:rk);%*diag(sqrt(diag(s(1:rk,1:rk))));
            H = H*Q2(:,1:rk);%*diag(sqrt(diag(s(1:rk,1:rk))));
            D = s(1:rk,1:rk);    
        else
            G = G*Q(:,1:rk); D=s(1:rk,1:rk);
        end
        
    case 'rsvd' %randQR-svd type compression
        if ~isfield(opts,'ell'), opts.ell=min([size(G,2),100]); end %rank estimate,limits
        if ~isfield(opts,'k'), opts.k=5; end %oversampling para
        if ~isfield(opts,'subit'), opts.subit=2; end %subspace iters
        [G,Sigma]=randQR(Gold,opts.ell,opts.k,opts.subit);
        if ~issym
            [H,Sigma2]=randQR(Hold,opts.ell,opts.k,opts.subit);
            [Q,s,Q2] = svd(full(Sigma*(Dold*Sigma2')),0);
        else
            [Q,s]=eig(Sigma*Dold*Sigma'); 
            [~, ord] = sort(diag(abs(s)), 'descend');
            s = s(ord, ord); Q = Q(:, ord);
        end
         maxsig = max(abs(diag(s)));
        rk = sum(diag(abs(s)) >= trunctol*maxsig);
        rk = min([rk,size(Q,2),size(Q2,2)]); %safe guard
        if rk<size(s,2)
            err = sum(abs(diag(s(rk+1,rk+1))));
        else
            err=0; 
        end

        if ~issym
            G = G*Q(:,1:rk)*diag(sqrt(diag(s(1:rk,1:rk))));
            H = H*Q2(:,1:rk)*diag(sqrt(diag(s(1:rk,1:rk))));
            D = eye(rk);    
        else
            G = G*Q(:,1:rk); D=s(1:rk,1:rk);
        end
end

if opts.ort
    Core_matrix=opts.core;

    % orthogonalize wrt the projected vector
    projected_basis=zeros(size(G,2)^2,length(index)-1);
    for i=1:length(index)-1
        projected_vector=(G'*VV1(:,index(i)+1:index(i+1)))*Core_matrix{i}*(VV2(:,index(i)+1:index(i+1))'*H);
        projected_basis(:,i)=projected_vector(:);
    end
    d=D(:);
    if norm(d'*projected_basis)>1e-15
        [Theta,RR]=qr(projected_basis,0);
        % extra  GM
        hbreve=zeros(length(index)-1,1);
        for l=1:2
            for i=1:length(index)-1
                coeff=d'*Theta(:,i);
                hbreve(i)=hbreve(i)+coeff;
                d=d-coeff*Theta(:,i);
            end
        end
   
        D=reshape(d,size(G,2),size(G,2));
        Tnewcolumn=RR'*hbreve;
        Xi=reshape(Theta*hbreve,size(G,2),size(G,2));
    else
        Xi=zeros(size(G,2));
        Tnewcolumn=zeros(length(index)-1,1);
    end
        
else
    Tnewcolumn=[];
    Xi=[];
end
end

function [M,s]=randQR(M,ell,k,subit)
        [n1,m1]=size(M);
        tmp=randn(m1,min(m1,ell+k));        
        [Q,~] = qr(M*tmp,0);
        for j=1:subit
            [Q,~] = qr(M'*Q,0);
            [Q,~] = qr(M*Q,0);
        end
        [UG,s]=qr(Q'*M,0);
        M=Q*UG;
end
