
function f=rossler_ext(t,X)
% Extended Rössler system for Lyapunov exponent calculation.

% Model parameters
a=0.16;
b=0.1;
c=8.5;

global w1

% Original state variables
x=X(1);
y=X(2);
z=X(3);

% Variational matrix
Y=[X(4), X(7), X(10);
   X(5), X(8), X(11);
   X(6), X(9), X(12)];

% Original Rössler equations
f=zeros(12,1);

f(1)=-(w1*y+z);
f(2)=w1*x+a*y;
f(3)=b+z*(x-c);

% Jacobian matrix
Jac=[0,  -w1,   -1;
     w1,  a,     0;
     z,   0,   x-c];

% Variational equations
f(4:12)=reshape(Jac*Y,9,1);

end
