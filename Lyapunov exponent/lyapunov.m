
function [Texp,Lexp]=lyapunov(n,rhs_ext_fcn,fcn_integrator,tstart,stept,tend,ystart,ioutp)
% Calculate Lyapunov exponents using Gram-Schmidt orthonormalization.
%
% Inputs:
%   n             Number of system variables
%   rhs_ext_fcn   Extended system differential equations
%   fcn_integrator Numerical integration function
%   tstart        Initial time
%   stept         Integration interval
%   tend          Final time
%   ystart        Initial state
%   ioutp         Output parameter

n1=n;
n2=n1*(n1+1);

% Number of integration steps
nit=round((tend-tstart)/stept);

% Memory allocation
y=zeros(n2,1);
cum=zeros(n1,1);
y0=y;
gsc=cum;
znorm=cum;
lp=zeros(1,n1);

% Initial conditions
y(1:n)=ystart(:);

for i=1:n1
    y((n1+1)*i)=1.0;
end

t=tstart;

% Main integration loop
for ITERLYAP=1:nit

    % Integrate the extended ODE system
    [T,Y]=feval(fcn_integrator,rhs_ext_fcn,[t t+stept],y);
    t=t+stept;
    y=Y(size(Y,1),:);

    for i=1:n1
        for j=1:n1
            y0(n1*i+j)=y(n1*j+i);
        end
    end

    % Gram-Schmidt orthonormalization
    znorm(1)=0.0;

    for j=1:n1
        znorm(1)=znorm(1)+y0(n1*j+1)^2;
    end

    znorm(1)=sqrt(znorm(1));

    for j=1:n1
        y0(n1*j+1)=y0(n1*j+1)/znorm(1);
    end

    for j=2:n1

        for k=1:(j-1)
            gsc(k)=0.0;

            for l=1:n1
                gsc(k)=gsc(k)+y0(n1*l+j)*y0(n1*l+k);
            end
        end

        for k=1:n1
            for l=1:(j-1)
                y0(n1*k+j)=y0(n1*k+j)-gsc(l)*y0(n1*k+l);
            end
        end

        znorm(j)=0.0;

        for k=1:n1
            znorm(j)=znorm(j)+y0(n1*k+j)^2;
        end

        znorm(j)=sqrt(znorm(j));

        for k=1:n1
            y0(n1*k+j)=y0(n1*k+j)/znorm(j);
        end

    end

    % Update cumulative logarithmic norms
    for k=1:n1
        cum(k)=cum(k)+log(znorm(k));
    end

    % Calculate Lyapunov exponents
    for k=1:n1
        lp(k)=cum(k)/(t-tstart);
    end

    % Store results
    if ITERLYAP==1
        Lexp=lp;
        Texp=t;
    else
        Lexp=[Lexp; lp];
        Texp=[Texp; t];
    end

    % Update orthonormal basis
    for i=1:n1
        for j=1:n1
            y(n1*j+i)=y0(n1*i+j);
        end
    end

end

end
