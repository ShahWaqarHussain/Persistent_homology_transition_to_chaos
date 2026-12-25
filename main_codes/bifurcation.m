
clear all
clc

% Load x-variable time series
load xx_500B.dat

% Preallocate bifurcation data
w_2=zeros(1,500);
bifx=NaN(500,101);

% Extract local maxima for each parameter value
for j=1:1:5

    j
    w1=0.55+(j-1)*0.0050;
    w_2(j)=w1;

    vx=xx_500B(:,j);

    % Local maxima of x-variable
    lmx=locmax(vx);
    vx=vx(lmx);

    % Store the last 101 local maxima
    for jv=0:1:min(100,max(size(vx))-1)
        bifx(j,jv+1)=vx(max(size(vx))-jv);
    end

end

% Plot bifurcation diagram
figure(2)
plot(w_2,bifx,'.')
xlabel('w parameter','FontWeight','bold')
ylabel('Local maxima','FontWeight','bold')
title('Bifurcation diagram','FontWeight','bold')
grid on
