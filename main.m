% DATE 04/02/2025
% By IShfaq Zahoor Bht IISc
% periodic orbits near L1 point
% Working good for first correction 
clear all;clc;close all;
% !git init
% !git add .
% !git commit -m "Initial commit"
% !git remote add origin https://github.com/Ishza-1004/Eigenvalue.git
% !git push -u origin main

symbolic;
global mu FORWARD
FORWARD=1;
mu=0.0121505856;           % (m2/(m1+m2))  for moon
A_neta=15000;               % amplitude in neta direction  in Kms  
A_zeta=20000;

unit=385692.5;         % in Kms

A_neta=A_neta/unit;
A_zeta=A_zeta/unit;

%% Calculating L1 nad L2
L=1;
if L==1
  poly1 = [1  -1*(3-mu)  (3-2*mu)  -mu   2*mu  -mu ];         % for L1
else 
  poly1 = [1  +1*(3-mu)  (3-2*mu)  -mu   -2*mu  -mu ];        % for L2
end
rt1 = roots(poly1);
for k=1:5
    if isreal(rt1(k)) 
        gamma = rt1(k);
    end
end

xL1 = (1-mu)-gamma;           % L1= (xL1,0,0)
xL2 = (1-mu)+gamma;            % L1= (xL2,0,0)

x1=xL1;
y1=0;
z1=0;
mu1 = mu;
symbolic1;

%Uxx=U_X(xL1,0,0,0.0121505856);
Uxx  = U_X(x1,y1,z1,mu1);      % U|eq  evaluation of jacobian at eq pt(=L1)

U_xx = Uxx(1,1);
U_yy = Uxx(2,2);
U_zz = Uxx(3,3);

alpha=U_xx;beta=U_yy;

A = [ 0      0    1 0;
      0      0    0 1;
      alpha  0    0 2;
      0     beta -2 0];

[V,Lamda] = eig(A);
% v=[-0.2932 0.1349 -0.8598 0.3956]';

v=V(:,3);


Z0= 10*v;
     tol      = 1e-10;
                            opts     = odeset('AbsTol',3*tol,'RelTol',tol);
  t1=0;
  t2=2.7;
                            
                            rhs      = @(t,Z) myrhs(t,Z,alpha,beta);
                            solution = ode45(rhs, [t1 t2], Z0, opts) ;  
                            tspan    =linspace(t1,t2,100);
                            
                            Z        = deval(solution,tspan);

                            x1       = Z(1,:);    y1 = Z(2,:);    
                            xdot     = Z(3,:);  ydot=Z(4,:);   

new=sqrt(abs(U_zz));                      % frequency in z (zeta) direction
T_new=2*pi/new;

%---------------t vs tau relation-------------where t is normal time amy be
%in days
%    t           =   tau
%    27.32 days    =  28pi 
% therefore tau time= tau*(27.32/2pi) days


Time_n_period_in_days=T_new*27.322/(2*pi)

beta1=2-((U_xx+U_yy)/2);   
beta2_sq=-U_xx*U_yy;


s=sqrt(beta1+sqrt((beta1^2)+beta2_sq));    % freuency in x-y (eta-neta) plane 
T_s=2*pi/s;
Time_s_period_in_days=T_s*27.322/(2*pi)    

beta3=(s^2+U_xx)/2*s;


 phi=180;                          % initial phase angle in x-y  direction    
 sci=90;                           % initial phase angle in z direction                 
 phi=pi*phi/180; sci=pi*sci/180;   % change in radians

 
  tau=0:0.001*T_s:10*T_s;
  patch_time=0:(T_s/4):10*T_s;

 % if want some desired amplitudes in Eta and zeta direction then use these


% Eta=-A_eta*cos(s*tau+phi);                   
% neta=beta_3*A_eta*cos(s*tau+phi);
% Zeta=A_zeta*sin(s*new+sci);

%__________Otherwise  use ___________                   
                       
                            
                

figures;

function Zdot=myrhs(t,Z,alpha,beta)
    global mu
    mu=0.0121505856; 
    
    z=Z(1);eta=Z(2);
    rho=Z(3);theta=Z(4);
    % U=Uxyz(x1,y1,z1,mu);                % potential function defined in Symbolic
   
    A = [ 0     0     1 0 ;
          0     0     0 1 ;
         alpha  0     0 2 ;
          0     beta -2 0 ];
    
    Zdot  = A*[z; eta; rho; theta];   

end

function PHIdot=myrhsphi(t,phi)
    global mu FORWARD
    x=phi(37);y=phi(38);z=phi(39);             % we stack state vector at the end 
    xdot=phi(40);ydot=phi(41);zdot=phi(42);
    U=Uxyz(x,y,z,mu);
    Ux=U(1);
    Uy=U(2);
    Uz=U(3);
    xddot=2*ydot+Ux;
    yddot=-2*xdot+Uy;
    zddot=Uz;
    Zdot=[xdot;ydot;zdot;xddot;yddot;zddot];
    
    % to get PHI
    zero=[0 0 0;0 0 0;0 0 0];
    I=[1 0 0 ;0 1 0;0 0 1];
    uXX=U_XX(x, y ,z,mu);           % hessian of U wrt [x y z]
    
    Omega=[0 1 0;-1 0 0;0 0 0];     % see 3D per Halo orbit paper  Check this
    phi1  = reshape(phi(1:36), 6, 6);
    F=[zero I;uXX 2*Omega];         % dynamics of phi
    phidot=F*phi1;
    PHIdot        = zeros(42,1);
    PHIdot(1:36)  = reshape(phidot,36,1);
    
    PHIdot(37)=Zdot(1);PHIdot(38)=Zdot(2);PHIdot(39)=Zdot(3);PHIdot(40)=Zdot(4);PHIdot(41)=Zdot(5);PHIdot(42)=Zdot(6);
    PHIdot=PHIdot*FORWARD;

 end