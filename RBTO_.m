%% An 188-Line MATLAB Code for Single-Loop RBTO with MCC
function RBTO_()
%% ======================================= INITIALIZATION & PARAMETER SETUP
run_timer = tic; save_path = [pwd, '\Example_Cantilever_beta=1_SLA']; 
if ~exist(save_path, 'dir'), mkdir(save_path); end
% ---------------------------------------Finite Element & Domain Parameters
lx = 0.3;     ly = 0.1;    esize = 0.001;                                  
nelx = round(lx/esize); nely = round(ly/esize);                               
% ------------------------------------Optimization Constraints & Parameters
volfrac  = 0.4;                                                            
penal    = 3.0;                                                            
rmin     = 2.5;                                                            
max_loop = 200;                                                            
% -----------------------------Reliability Analysis Parameters (SLA Method)
beta_t     = 1.0;                                                          
U_a  = -0.0000015;                                                           
% ---------------------Random Variables and Projection/Heaviside Parameters
mu_RV = [2e11, 0.3];  sigma_RV = [2e10, 0.03];                               
xran = mu_RV;                 
beta_heavi = 1;    eta = 0.5;                                              
% -------------------------------------------Design Variable Initialization 
rou = repmat(volfrac, nely, nelx);  
%% ========================================== PRE-COMPUTATION & SOLVER INIT
[H, Hs] = PrepareFilter(nelx, nely, rmin);                                 
[F, freedofs, out_node] = DefineLoads_Cantileverbeam(nelx, nely);          
% ---------------------------------- MMA Optimization Solver Initialization 
m = 1;    n = nelx * nely;                                                 
move  = 0.05;                                                              
xval  = rou(:);                                                            
xold1 = xval;   xold2 = xval;                                              
low   = [];     upp   = [];                                                
a0 = 1;  a = zeros(m,1);                                                   
c = 10000*ones(m,1);  d = zeros(m,1);                                      
%% ================================================= MAIN OPTIMIZATION LOOP 
loop = 0; 
while loop < max_loop
loop = loop + 1;
rouTilde = (H*rou(:))./Hs;
num = tanh(beta_heavi * eta) + tanh(beta_heavi * (rouTilde - eta));
den = tanh(beta_heavi * eta) + tanh(beta_heavi * (1 - eta));
rouPhys = reshape(num ./ den, nely, nelx);                                 
sla_iter = 0; max_sla = 1; precision_sla = 1; lambda = 0.5;               
while (sla_iter < max_sla && precision_sla > 1e-3)
    sla_iter = sla_iter + 1;
    xold_rv  = xran;                                                                     
    [f0val, df0dx, df0dx2, fval, dfdx, dfdx2, dgdx] = top_RBTO(nelx, ...    
    nely, rouPhys, rouTilde, U_a, penal, xran, F, freedofs, out_node,...
    beta_heavi, eta, H, Hs);                                    
    dgdu = dgdx .* sigma_RV;                                              
% ------------------------------------------- SLA Reliability-Point Update
    norm_grad = norm(dgdu); if norm_grad < 1e-10, norm_grad = 1e-10; end
    u_old = (xold_rv-mu_RV) ./ sigma_RV;
    f_u = -beta_t*dgdu/norm_grad;                                          
    u_MCC = u_old + lambda*(f_u-u_old); 
    u_new = beta_t*u_MCC/norm(u_MCC);                                      
    xran = sigma_RV .* u_new + mu_RV;                                      
    precision_sla = norm(xran - xold_rv) / norm(xran);                     
end
fval = -fval; dfdx = -dfdx;  dfdx2 = -dfdx2;
%% ====================================================== MMA Design Update
xval = rou(:);
xmin = max(0, xval - move);  xmax = min(1, xval + move);              
if loop == 1, low = xmin; upp = xmax;  end
[xnew, ~, ~, ~, ~, ~, ~, ~, ~, low, upp] = mmasub(m, n, loop, xval, ...    
  xmin, xmax, xold1, xold2, f0val, df0dx, df0dx2, fval, dfdx,dfdx2, ...
                                                low, upp, a0, a, c, d);    
xold2  = xold1;  xold1  = xval;                                            
change = max(abs(xnew(:) - rou(:)));
rou    = reshape(xnew, nely, nelx);
%% =================================== Data Storage & Continuation Strategy
V = mean(rouPhys(:));   V_vol(loop, 1) = V;                                
if beta_heavi < 16 && (loop >= 30) && mod(loop, 30) == 0                   
    beta_heavi = min(2 * beta_heavi, 8); end
fprintf('It.:%5i Obj.:%11.4f fval.:%11.4f ch.:%7.3f\n',loop,V,fval,change);
h0 = figure('visible','off'); clf;
colormap(gray); imagesc(1-rouPhys); clim([0 1]); axis equal; axis off;     
title(['Loop = ', num2str(loop), ' beta_t=', num2str(beta_t)]); drawnow;
FileName = [save_path,'\Loop_',num2str(loop),'.jpg']; saveas(h0, FileName);
close(h0);
end
%% ======================================================== POST-PROCESSING
h1=figure('visible','off');clf;
plot(1:loop,V_vol(1:loop),'b-','LineWidth',1.5);                           
title('Volume Fraction Convergence');
xlabel('Iteration'); ylabel('Volume Fraction'); grid on;
saveas(h1, [save_path, '\Volfrac.jpg']); close(h1);                        
elapsed_seconds = toc(run_timer);
fprintf('Elapsed time: %.2f s\n', elapsed_seconds);
save([save_path, '\all-', num2str(loop), '.mat']);
fprintf('Optimization Completed. Results saved to: %s\n', save_path);
end
%% ========================================================== SUB-FUNCTIONS
%% ===================================================== FILTER PREPARATION  
function [H, Hs] = PrepareFilter(nelx, nely, rmin)
iH = ones(nelx*nely*(2*(ceil(rmin)-1)+1)^2,1);
jH = ones(size(iH)); sH = zeros(size(iH)); 
k  = 0;
for i1 = 1:nelx
    for j1 = 1:nely
        e1 = (i1-1)*nely+j1;
        xmin = max(i1-(ceil(rmin)-1),1);xmax = min(i1+(ceil(rmin)-1),nelx);
        ymin = max(j1-(ceil(rmin)-1),1);ymax = min(j1+(ceil(rmin)-1),nely);
        for i2 = xmin:xmax
            for j2 = ymin:ymax
                e2 = (i2-1)*nely+j2;
                k = k+1; 
                iH(k) = e1; jH(k) = e2;
                sH(k) = max(0, rmin - sqrt((i1-i2)^2+(j1-j2)^2));
            end
        end
    end
end
H  = sparse(iH(1:k), jH(1:k), sH(1:k)); Hs = sum(H,2);
end
%% ======================================================== LOAD DEFINITION
function [F, freedofs, out_node] = DefineLoads_Cantileverbeam(nelx, nely)
ndof = 2*(nely+1)*(nelx+1);  F  = sparse(ndof, 1);
fixeddofs = 1:2*(nely+1);                                                  
node_idx = (nely+1)*(nelx+1);  out_node  = 2*node_idx;                     
F(out_node, 1) = -1000;    freedofs = setdiff(1:ndof, fixeddofs);
end
%% ======================================= SENSITIVITY OF ELEMENT STIFFNESS 
function [ke, dke_dE, dke_dnu] = lk_sensitivity(E, nu)
Delta = 1e-5;                                                              
ke      = get_ke(E, nu);                                                   
dke_dE  = (get_ke(E*(1+Delta), nu) - ke) / (E * Delta);                    
dke_dnu = (get_ke(E, nu*(1+Delta)) - ke) / (nu * Delta);                   
end
%% ====================================================== ELEMENT STIFFNESS 
function ke_mat = get_ke(E, nu)                                            
k = [1/2-nu/6,    1/8+nu/8,    -1/4-nu/12,  -1/8+3*nu/8, ...               
    -1/4+nu/12,  -1/8-nu/8,    nu/6,        1/8-3*nu/8];    
ke_unit = [ 
k(1), k(2), k(3), k(4), k(5), k(6), k(7), k(8);                            
k(2), k(1), k(8), k(7), k(6), k(5), k(4), k(3);
k(3), k(8), k(1), k(6), k(7), k(4), k(5), k(2);
k(4), k(7), k(6), k(1), k(8), k(3), k(2), k(5);
k(5), k(6), k(7), k(8), k(1), k(2), k(3), k(4);
k(6), k(5), k(4), k(3), k(2), k(1), k(8), k(7);
k(7), k(4), k(5), k(2), k(3), k(8), k(1), k(6);
k(8), k(3), k(2), k(5), k(4), k(7), k(6), k(1) ];
ke_mat = (E / (1 - nu^2)) * ke_unit;
end
%% ============================================= FEA & SENSITIVITY ANALYSIS
function[f0val,df0dx,df0dx2,fval,dfdx,dfdx2,dgdx]=top_RBTO(nelx, nely, ...
rouPhys, rouTilde,U_a,penal,xran,F,freedofs,out_node,beta_heavi,eta,H,Hs)
E  = xran(1);  nu = xran(2);                                               
[ke, dke_dE, dke_dnu] = lk_sensitivity(E, nu);                             
% ---------------------------------------Assembly (Global Stiffness Matrix)
nely1   = nely+1; nelx1   = nelx+1; ndof    = 2*nely1*nelx1;
nodenrs = reshape(1:nely1*nelx1, nely1, nelx1);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
edofMat = repmat(edofVec,1,8)+repmat([0 1 2*nely+[2 3 0 1] -2 -1],nelx*nely,1);
iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely,1);
jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely,1);
E0=1; Emin = 1e-9;
sK = ke(:) * (Emin + rouPhys(:)'.^penal * (E0-Emin));                      
K  = sparse(iK, jK, sK, ndof, ndof); K  = (K + K') / 2;
sK_E  = dke_dE(:) * (Emin + rouPhys(:)'.^penal * (E0-Emin));               
dK_dE = sparse(iK, jK, sK_E, ndof, ndof);
dK_dE = (dK_dE + dK_dE') / 2;
sK_nu  = dke_dnu(:) * (Emin + rouPhys(:)'.^penal * (E0-Emin));
dK_dnu = sparse(iK, jK, sK_nu, ndof, ndof);
dK_dnu = (dK_dnu + dK_dnu')/2;                                             
% ---------------------------------------------- Solve Equilibrium Equation
U = zeros(ndof,1); U(freedofs) = K(freedofs,freedofs) \ F(freedofs);
% --------------------------- Adjoint Analysis for Displacement Sensitivity
L = sparse(ndof, 1); L(out_node, 1) = 1;                                   
Lambda = zeros(length(U),1);
Lambda(freedofs) = - K(freedofs,freedofs) \ L(freedofs);                   
% ---------------------------------------------------- Sensitivity Analysis
dgdx = zeros(1,2);  dgdx(1)=Lambda'*(dK_dE*U);  dgdx(2)=Lambda'*(dK_dnu*U);
ce = reshape(sum((Lambda(edofMat)*ke).*U(edofMat),2), nely, nelx);         
dc = penal*(E0-Emin)*rouPhys.^(penal-1).*ce; 
dv = ones(nely,nelx)/(nely*nelx); 
% --------------------------------------------------------------- Filtering
denom = tanh(beta_heavi * eta) + tanh(beta_heavi * (1 - eta));
dHeaviside = beta_heavi*(1-tanh(beta_heavi*(rouTilde(:)-eta)).^2)/denom;
dHeaviside = reshape(dHeaviside, nely, nelx);
dc = dc .* dHeaviside; dv = dv .* dHeaviside;
dc=  H*(dc(:)./Hs);    dv = H*(dv(:)./Hs);
% ----------------------------------------------------------- Output result
n = length(rouPhys(:));                                                    
f0val  = mean(rouPhys(:));  df0dx  = dv(:);  df0dx2 = zeros(n,1);          
fval   = zeros(1,1);  dfdx   = zeros(1,n);  dfdx2   = zeros(1,n);          
Disp = U(out_node); 
fval(1,:)=1-Disp / U_a; dfdx(1,:)=-dc(:)./ U_a; dgdx(1,:)=-dgdx(:)./ U_a;
end
% =========================================================================
% This Matlab code was written by Z. Meng and Z. Tian                      %
% Department of Engineering Mechanics,                                     %
% School of Civil and Hydraulic Engineering,                               %
% Hefei University of Technology, Hefei, China.                            %
% Please send your comments to: mengz@hfut.edu.cn                          %
% The code is intended for educational purposes and theoretical details    %
% are discussed in the paper "An 188-Line MATLAB Code for Single-Loop      %
% Reliability-Based Topology Optimization with Modified Chaos Control,     %
% Z. Meng and Z. Tian, 2026"                                               %                                                                       %
%                                                                          %
% Disclaimer:                                                              %
% The authors reserve all rights but do not guarantee that the code is     %
% free from errors. Furthermore, we shall not be liable in any event       %
% caused by the use of the program.                                        %
% =========================================================================