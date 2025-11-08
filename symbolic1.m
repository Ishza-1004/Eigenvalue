%syms x y z mu m1 m2 xdot ydot zdot
syms x y z mu 
d1=(((x+mu)^2)+(y^2)+(z^2))^.5;
d2=(((x-1+mu)^2)+(y^2)+(z^2))^.5;
U=(1/2)*(x^2+y^2)+((1-mu)/d1)+(mu/d2);
%Xbar=[x,y,z,xdot,ydot,zdot]';
X=[x y z];
Uxyz=jacobian(U,X);
U_XX=hessian(U,X);
%pretty(U_XX);
%pretty(Uxyz);
matlabFunction(U_XX,'File', 'U_X','Vars',{x,  y, z ,mu });
%matlabFunction(Uxyz,'File', 'Uxyz','Vars',{x,  y, z, mu});
