
function deriv = rossler_rhs(s, t, param)
% ROSSler system: Right-hand side of the governing ODEs.
%
% Inputs:
%   s     - State vector [x; y; z]
%   t     - Current time (unused)
%   param - Control parameter w
%
% Output:
%   deriv - State derivatives [dx/dt; dy/dt; dz/dt]

x = s(1);
y = s(2);
z = s(3);

w = param(1);

a = 0.16;
b = 0.1;
c = 8.5;

deriv = zeros(size(s));

deriv(1) = -(w*y + z);
deriv(2) = w*x + a*y;
deriv(3) = b + z*(x - c);

end
