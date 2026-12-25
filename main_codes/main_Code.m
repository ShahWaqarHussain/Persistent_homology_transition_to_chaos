
clear all
clc

% Initial conditions
wx=1.88*10^-3;
wy=-1.17*10^-2;
wz=1.17*10^-2;

% Parameter sweep
for j=1:1:500
    
       w1=0.55+(j-1)*0.0050;
       state=[wx wy wz];
       tau=0.1;                 % Integration step size
       time=0;
       nstep=2^16;              % Number of integration steps

       for istep=1:nstep
            param=[w1];
            state=rk4(state,time,tau,'rossler_rhs',param);
            time=time+tau;

            xplot(istep,1:3)=state(1:3);
            tplot(istep)=time;
       end

       figure(1)
       clf

       plot3(xplot(:,1),xplot(:,2),xplot(:,3))
       grid on
       xlabel('x')
       ylabel('y')
       zlabel('z')
       title(['Rössler Phase Space: w = ',num2str(w1)])

       drawnow
       pause(0.1)
       xxplot1=xplot(:,1);
       yyplot1=xplot(:,2);
       zzplot1=xplot(:,3);

       xx1(j,:)=xxplot1;
       yy1(j,:)=yyplot1;
       zz1(j,:)=zzplot1;

end

% Arrange and save simulation data
xx1=xx1';
yy1=yy1';
zz1=zz1';

tplot=tplot';

save xx_500B.dat xx1 -ascii
save yy_500B.dat yy1 -ascii
save zz_500B.dat zz1 -ascii
save tplot_500.dat tplot -ascii
