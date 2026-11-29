function [W, D, Y] = prec_fadi_mod(A, B, U, V, C, p, q, D, E)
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
% fadi - Solves the Sylvester equation A*X*D' + E*X*B' + U*V' = 0.
%   Assumes that the eigenvalues of (A,E) and (B,D) have positive real part.
%   If D, E are not specified, it assumes that they are the indentity matrix,
%   i.e. solves the Sylvester equation A*X + X*B' + U*V' = 0.
%   The solution is returned in factored form X = W*Y'.
%
% Syntax:
%   [W, Y, res] = fadi(A, B, U, V, p, q, D, E)
%   [W, Y, res] = fadi(A, B, U, V, p, q)
%
% Inputs:
%   - A, B, D, E: Coefficient matrices
%   - U, V      : RHS factors
%   - p, q      : ADI poles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



[m, r] = size(U);
n = size(V, 1);
steps = length(p);

W = zeros(m, steps*r);
Y = zeros(n, steps*r);
D=[];
IA=speye(size(A));
IB=speye(size(B));

%A=sparse(A);
%E=sparse(E);
%B=sparse(B);
%D=sparse(D);
i=1;
%norm(U+V,1)
%norm(A-B',1)
if 1==0
%if norm(A-B',1)==0 && norm(U-V,1)==0

    % Lyapunov
    while i<= steps
        UU=(A - q(i)*IA) \ U;
        VV=-UU;
        gamma=q(i)-p(i);
    
            
        if (imag(q(i)) == 0 && imag(p(i)) == 0)
            U=U+gamma*UU;
            V=V-conj(gamma)*VV;
            W(:,r*(i-1)+1 : r*i)=UU;
            Y(:,r*(i-1)+1 : r*i)=VV;
            D=blkdiag(D,gamma*C);
            i=i+1;
        elseif (imag(q(i)) ~= 0 && imag(p(i)) ~= 0)
            U=U+2*real(gamma)*real(UU)+(abs(gamma)^2/imag(q(i))-2*imag(gamma))*imag(UU);
            V=V-2*real(gamma)*real(VV)-(abs(gamma)^2/imag(p(i))+2*imag(gamma))*imag(VV);
            W(:,r*(i-1)+1 : r*(i+1))=[real(UU),imag(UU)];
            Y(:,r*(i-1)+1 : r*(i+1))=[real(VV),imag(VV)];
            DD=[2*real(gamma), abs(gamma)^2/imag(p(i))+2*imag(gamma)
            abs(gamma)^2/imag(q(i))-2*imag(gamma), (abs(gamma)^2/(imag(q(i))*imag(p(i)))+2)*real(gamma)];
            D=blkdiag(D,kron(DD,C));
            i=i+2;
        elseif (imag(q(i))~=0 && imag(p(i)) == 0 && imag(p(i+1)) == 0)
            gamma1=conj(q(i))-p(i+1);
            delta=p(i+1)^2-2*real(q(i))*p(i+1)+abs(q(i))^2;
            U=U+real(gamma+gamma1)*real(UU)+((real(gamma)*real(gamma1)-imag(q(i))^2)/imag(q(i)))*imag(UU);
            V=V-real(gamma+gamma1)*VV;
            VV2=-(B + p(i+1)*IB)' \ VV;
            V=V+delta*VV2;
            W(:,r*(i-1)+1 : r*(i+1))=[real(UU),imag(UU)];
            Y(:,r*(i-1)+1 : r*(i+1))=[VV,VV2];
            DD=[real(gamma+gamma1), -delta
            (real(gamma)*real(gamma1)-imag(q(i))^2)/imag(q(i)), -real(gamma)*delta/imag(q(i))];
            D=blkdiag(D,kron(DD,C));
            i=i+2;
        elseif (imag(p(i))~=0 && imag(q(i)) == 0 && imag(q(i+1)) == 0)
            gamma1=q(i+1)-conj(p(i));
            delta=q(i+1)^2-2*real(p(i))*q(i+1)+abs(p(i))^2;
            U=U+real(gamma+gamma1)*UU;
            UU2=(A+q(i+1)*IA)\UU;
            U=U+delta*UU2;
            V = V-real(gamma+gamma1)*real(VV)+(-(real(gamma)*real(gamma1)+imag(p(i))^2)/imag(p(i)))*imag(VV);
            W(:,r*(i-1)+1 : r*(i+1))=[UU,UU2];
            Y(:,r*(i-1)+1 : r*(i+1))=[real(VV),imag(VV)];
            DD=[real(gamma+gamma1), (real(gamma)*real(gamma1)-imag(p(i))^2)/imag(p(i))
            delta, real(gamma)*delta/imag(p(i))];
            D=blkdiag(D,kron(DD,C));
            i=i+2;
        end
    end

else

    % Sylvester
    while i<= steps
        UU=(A - q(i)*IA) \ U;
        VV=(-B - p(i)*IB)' \ V;
    
        gamma=q(i)-p(i);
    
        if (imag(q(i)) == 0 && imag(p(i)) == 0)
            U=U+gamma*UU;
            V=V-conj(gamma)*VV;
            W(:,r*(i-1)+1 : r*i)=UU;
           %             disp('ciao')

            Y(:,r*(i-1)+1 : r*i)=VV;
            D=blkdiag(D,gamma*C);
            i=i+1;
        elseif (imag(q(i)) ~= 0 && imag(p(i)) ~= 0)
            U=U+2*real(gamma)*real(UU)+(abs(gamma)^2/imag(q(i))-2*imag(gamma))*imag(UU);
            V=V-2*real(gamma)*real(VV)-(abs(gamma)^2/imag(p(i))+2*imag(gamma))*imag(VV);
            W(:,r*(i-1)+1 : r*(i+1))=[real(UU),imag(UU)];
            Y(:,r*(i-1)+1 : r*(i+1))=[real(VV),imag(VV)];
            DD=[2*real(gamma), abs(gamma)^2/imag(p(i))+2*imag(gamma)
            abs(gamma)^2/imag(q(i))-2*imag(gamma), (abs(gamma)^2/(imag(q(i))*imag(p(i)))+2)*real(gamma)];
            D=blkdiag(D,kron(DD,C));
            i=i+2;
        elseif (imag(q(i))~=0 && imag(p(i)) == 0 && imag(p(i+1)) == 0)
            gamma1=conj(q(i))-p(i+1);
            delta=p(i+1)^2-2*real(q(i))*p(i+1)+abs(q(i))^2;
            U=U+real(gamma+gamma1)*real(UU)+((real(gamma)*real(gamma1)-imag(q(i))^2)/imag(q(i)))*imag(UU);
            V=V-real(gamma+gamma1)*VV;
            VV2=-(B + p(i+1)*IB)' \ VV;
            V=V+delta*VV2;
            W(:,r*(i-1)+1 : r*(i+1))=[real(UU),imag(UU)];
            Y(:,r*(i-1)+1 : r*(i+1))=[VV,VV2];
            DD=[real(gamma+gamma1), -delta
            (real(gamma)*real(gamma1)-imag(q(i))^2)/imag(q(i)), -real(gamma)*delta/imag(q(i))];
            D=blkdiag(D,kron(DD,C));
            i=i+2;
        elseif (imag(p(i))~=0 && imag(q(i)) == 0 && imag(q(i+1)) == 0)
            gamma1=q(i+1)-conj(p(i));
            delta=q(i+1)^2-2*real(p(i))*q(i+1)+abs(p(i))^2;
            U=U+real(gamma+gamma1)*UU;
            UU2=(A+q(i+1)*IA)\UU;
            U=U+delta*UU2;
            V = V-real(gamma+gamma1)*real(VV)+(-(real(gamma)*real(gamma1)+imag(p(i))^2)/imag(p(i)))*imag(VV);
            W(:,r*(i-1)+1 : r*(i+1))=[UU,UU2];
            Y(:,r*(i-1)+1 : r*(i+1))=[real(VV),imag(VV)];
            DD=[real(gamma+gamma1), (real(gamma)*real(gamma1)-imag(p(i))^2)/imag(p(i))
                delta, real(gamma)*delta/imag(p(i))];
            D=blkdiag(D,kron(DD,C));
            i=i+2;
        end
    end
end

% Control problem: it looks like SSCR can handle a randomized SVD at this
% stage whereas MR doesn't: the RSVD makes the preconditioning step poorer
% to the point that the MR residual stagnates 
%OmegaW=randn(size(W,2),size(U,2));
%OmegaY=randn(size(Y,2),size(V,2));
%[QW, RW] = qr(W*OmegaW,0);
%[QY, RY] = qr(Y*OmegaY,0);
%[Tl, Lambda, Tr] = svd((QW'*W)*D*(QY'*Y)',0);

[QW, RW] = qr(W,0);
[QY, RY] = qr(Y,0);
[Tl, Lambda, Tr] = svd((RW)*D*(RY)',0);

ll=diag(Lambda);
index_svd=find(ll/ll(1)>=1e-10,1,'last');

W = QW*Tl(:,1:index_svd);
D = Lambda(1:index_svd,1:index_svd);
Y = QY*Tr(:,1:index_svd);
        
end

