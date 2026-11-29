function [K01r, B1r, PHI2r, K02r, B2r,PSI1r,cl,cc,cr]=build1(h,epsilon,dimh)
% Function that constructs the data related to numerical experiment in section 7.1 of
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
% This function discretizes the convection-diffusion equation
% 
%  -epsilon\Delta u + w\cdot\nabla u = 1
%
% in (-1,1)^2 assuming the boundary conditions
% 
% u(1,y)=u(x,-1)=u(x,1)=0   and  u(-1,y)=1
% 
% and the separable convection vector
%
% w=(2y(1-x^2),-2x(1-y^2))
% 
% The discretization is carried out by centred Finite Differences with a
% fixed step-size h in both direction x and y.
% The discrete operator is given in matrix form as 
% 
% K01r*U + U*K02r + B1r*U*PSI1r + PHI2r*U*B2r= cl*cc*cr'  (*)
%
% All the matrices in the above equation are dim x dim.
% See
% D. Palitta and V. Simoncini 
% Matrix-equation-based strategies for convection-diffusion equations 
% BIT Numerical Mathematics (2016) Vol. 56, n. 2: pp.  751-776
% ---------------------------------------------------------------------
% INPUT:
% h: mesh size;
% epsilon: viscosity parameter;
% dim: problem dimension.
%
% OUTPUT: coefficient matrices in (*)


% costruisco prima la matrice che approssima l'operatore del second'ordine
% (già scalato)
K=epsilon/h^2*spdiags([-ones(dimh,1), 2*ones(dimh,1), -ones(dimh,1)], -1:1, dimh,dimh);
% e poi quella del primo ordine (già scalato)
% aggiungo le componenti del vettore di diffusione approssimato alla
% matrice N
N=1/(2*h)*spdiags([-ones(dimh,1),zeros(dimh,1),ones(dimh,1)], -1:1, dimh,dimh);


xx=linspace(-1,1,dimh);

%phi1=2*(1-(2*xx-1).^2);

%divergence free
phi1=(1-xx.^2);
psi2=-2*xx;
psi1=2*xx;
phi2=(1-xx.^2);


PHI1=spdiags(phi1',0,dimh,dimh);    
PHI2=spdiags(phi2',0,dimh,dimh);
PSI1=spdiags(psi1',0,dimh,dimh);    
PSI2=spdiags(psi2',0,dimh,dimh);                             


B1=PHI1*N;
B2=N'*PSI2;

K01r=(epsilon)/h^2*speye(dimh); 
K01r(2:dimh-1,:)=K(2:end-1,:);
K02r=(epsilon)/h^2*speye(dimh); 
K02r(:,2:dimh-1)=K(2:end-1,:)';
 

B1r=[0*eye(1,dimh);B1(2:end-1,:);0*[sparse(1,dimh-1),0]];
B2r=[0*eye(dimh,1),B2(:,2:end-1),0*[sparse(dimh-1,1);0]];
PHI2r=PHI2;
PSI1r=PSI1;

%costruisco il termine noto

u1=ones(dimh,1); %[cond1(1:l,1);cond2(l+1:end,1)];
u3=zeros(dimh,1);
u4=u3;
u3(1)=1;
u4(end)=1;

alpha=-epsilon/h^2-1/(2*h)*phi2(1)*psi2(2);
F_colonna1=K02r(1,1)*u1+K01r*u1+B1r*u1*PSI1r(1,1);

e1=zeros(dimh,1);
e2=e1;
e1(1)=1;
e2(2)=1;

uno_star=ones(dimh,1);
uno_star(1)=0;
uno_star(end)=0;
uno_starstar=ones(dimh,1);
uno_starstar(1)=0;

left=[F_colonna1,alpha*(u3+u4),uno_star];
right=[e1,e2,uno_starstar];

cl=left;
cc=eye(size(cl,2));
cr=right;
