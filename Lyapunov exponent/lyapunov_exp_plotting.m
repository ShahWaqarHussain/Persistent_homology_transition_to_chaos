
clear all
clc

% Load Lyapunov exponent data
load xxLexp_couple1.dat
load yyLexp_couple1.dat
load zzLexp_couple1.dat
load ttTexp_couple1.dat

for j=1:1:500

    j
    w1=0.55+(j-1)*0.0050;
    w_1(j)=w1;

    % Final Lyapunov exponent values
    lya_endX(j,:)=xxLexp_couple1(j,end);
    lya_endY(j,:)=yyLexp_couple1(j,end);
    lya_endZ(j,:)=zzLexp_couple1(j,end);

    % Plot Lyapunov exponent evolution
    figure(1)

    plot(ttTexp_couple1(j,:),xxLexp_couple1(j,:),'-')

    title(['w1=',num2str(w1),', j=',num2str(j)])
    xlabel('Time')
    ylabel('Largest Lyapunov exponent')
    grid on

    pause(0.1)

end

% Save final Lyapunov exponent values
save w_1.dat w_1 -ascii

save lya_endX.dat lya_endX -ascii
save lya_endY.dat lya_endY -ascii
save lya_endZ.dat lya_endZ -ascii

% Plot Lyapunov exponents versus natural frequency
figure(2)

subplot(3,1,1)
plot(w_1,lya_endX,'r.')
xlabel('w')
ylabel('Lyapunov exponent 1')
title('Lyapunov exponents versus natural frequency')
grid on

subplot(3,1,2)
plot(w_1,lya_endY,'b.')
xlabel('w')
ylabel('Lyapunov exponent 2')
grid on

subplot(3,1,3)
plot(w_1,lya_endZ,'k.')
xlabel('w')
ylabel('Lyapunov exponent 3')
grid on
