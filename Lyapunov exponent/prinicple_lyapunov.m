
clear all
clc

% Initial conditions
wx=1.88*10^-3;
wy=-1.17*10^-2;
wz=1.17*10^-2;

Za=[wx,wy,wz];

aini=0;
bini=512;
h=0.1;

n=3;
rhs_ext_fcn=@rossler_ext;
fcn_integrator=@ode45;

tstart=aini;
stept=h;
tend=bini;
ystart=Za;
ioutp=0;

global w1

% Calculate Lyapunov exponents for each parameter value
for j=1:1:500

    w1=0.55+(j-1)*0.0050;
    j
    w_1(j)=w1;

    [Texp,Lexp]=lyapunov(n,rhs_ext_fcn,fcn_integrator,tstart,stept,tend,ystart,ioutp);

    ttTexp_couple1(j,:)=Texp;

    xx=Lexp(:,1);
    yy=Lexp(:,2);
    zz=Lexp(:,3);

    xxLexp_couple1(j,:)=xx;
    yyLexp_couple1(j,:)=yy;
    zzLexp_couple1(j,:)=zz;

end

% Save Lyapunov exponent data
save ttTexp_couple1.dat ttTexp_couple1 -ascii
save xxLexp_couple1.dat xxLexp_couple1 -ascii
save yyLexp_couple1.dat yyLexp_couple1 -ascii
save zzLexp_couple1.dat zzLexp_couple1 -ascii
