
clear all
clc

% Given data
x = [1.198, 0.37, 0.0745, 0.019, 0.00067, 0.00098]';
y = [136.59065934065933, 236.22958057395144, ...
     1017.7754010695187, 1570.0746268656717, ...
     1630.857855361596, 1910.382]';
%y = [316.9368131868132,533.7516198704104,1095.7552083333333,1933.1004366812226,3789.3798767967146,3794.3166666666666]';

% Transformation 1: Y = 1/y and linear regression
Y = 1 ./ y;
p1 = polyfit(x, Y, 1);

a1 = p1(1);
b1 = p1(2);

Y_fit = polyval(p1, x);

SS_res1_transformed = sum((Y - Y_fit).^2);
SS_tot1_transformed = sum((Y - mean(Y)).^2);

R2_1_transformed = 1 - SS_res1_transformed/SS_tot1_transformed;

y_fit1 = 1 ./ (a1*x + b1);

SS_res1 = sum((y - y_fit1).^2);
SS_tot1 = sum((y - mean(y)).^2);

R2_1 = 1 - SS_res1/SS_tot1;

% Transformation 2: ln(y) and linear regression
ln_y = log(y);
p2 = polyfit(x, ln_y, 1);

B2 = p2(1);
ln_A2 = p2(2);
A2 = exp(ln_A2);

ln_y_fit = polyval(p2, x);

SS_res2_transformed = sum((ln_y - ln_y_fit).^2);
SS_tot2_transformed = sum((ln_y - mean(ln_y)).^2);

R2_2_transformed = 1 - SS_res2_transformed/SS_tot2_transformed;

y_fit2 = A2 * exp(B2*x);

SS_res2 = sum((y - y_fit2).^2);
SS_tot2 = sum((y - mean(y)).^2);

R2_2 = 1 - SS_res2/SS_tot2;

% Transformation 3: log(x) and log(y) and linear regression
log_x = log(x);
log_y = log(y);

p3 = polyfit(log_x, log_y, 1);

b3 = p3(1);
log_a3 = p3(2);
a3 = exp(log_a3);

y_fit3 = a3 * x.^b3;

SS_res3 = sum((y - y_fit3).^2);
SS_tot3 = sum((y - mean(y)).^2);

R2_3 = 1 - SS_res3/SS_tot3;

% Plotting all results in one figure
figure;
hold on;

% Plot 1: Reciprocal transformation
fplot(@(x) 1./(a1*x + b1), [min(x), max(x)], ...
    'r-', 'LineWidth', 2.5, ...
    'DisplayName', sprintf('1/(%.6f*x + %.6f), R^2 = %.4f', a1, b1, R2_1));

% Plot 2: Exponential transformation
fplot(@(x) A2*exp(B2*x), [min(x), max(x)], ...
    'g-', 'LineWidth', 2.5, ...
    'DisplayName', sprintf('%.4f*exp(%.4f*x), R^2 = %.4f', A2, B2, R2_2));

% Plot 3: Power-law transformation
fplot(@(x) a3*x.^b3, [min(x), max(x)], ...
    'b-', 'LineWidth', 2.5, ...
    'DisplayName', sprintf('%.4f*x^{%.4f}, R^2 = %.4f', a3, b3, R2_3));

% Plot original data points
plot(x, y, 'ko', 'MarkerSize', 8, 'LineWidth', 2, ...
    'DisplayName', 'Data points');

xlabel('Length of the control parameter (w)', 'FontWeight', 'bold');
ylabel('Norm of the Betti curve', 'FontWeight', 'bold');

legend('Location', 'northeast');
grid off;
hold off;

% Display reciprocal physical law
fprintf('Reciprocal physical law:\n');
fprintf('y = 1 / (%.8f*x + %.8f)\n', a1, b1);
fprintf('Transformed-space R^2 = %.6f\n', R2_1_transformed);
fprintf('Original-space R^2 = %.6f\n', R2_1);
