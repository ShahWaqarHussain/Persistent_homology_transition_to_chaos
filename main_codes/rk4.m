
function xout = rk4(x, t, tau, derivsRK, param)
% RK4: Fourth-order Runge-Kutta integration step.
%
% Inputs:
%   x        - Current state vector
%   t        - Current time
%   tau      - Integration time step
%   derivsRK - Function handle returning dx/dt
%   param    - Model parameters
%
% Output:
%   xout     - State vector after one integration step

half_tau = 0.5 * tau;

F1 = feval(derivsRK, x, t, param);

t_half = t + half_tau;
xtemp = x + half_tau * F1;
F2 = feval(derivsRK, xtemp, t_half, param);

xtemp = x + half_tau * F2;
F3 = feval(derivsRK, xtemp, t_half, param);

t_full = t + tau;
xtemp = x + tau * F3;
F4 = feval(derivsRK, xtemp, t_full, param);

xout = x + (tau / 6) * (F1 + 2*F2 + 2*F3 + F4);

end
