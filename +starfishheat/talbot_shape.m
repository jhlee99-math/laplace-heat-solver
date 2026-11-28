function [shapeValues, shapeDerivatives] = talbot_shape(theta, a, b, c0, d)
%TALBOT_SHAPE  z(theta) = a*theta*cot(b*theta) - c0 + i*d*theta and dz/dtheta.
%
%   The removable singularity at theta = 0 is filled in explicitly.

scaledTheta = b * theta;
sinScaled = sin(scaledTheta);
cosScaled = cos(scaledTheta);

cotScaled = cosScaled ./ sinScaled;
csc2Scaled = 1 ./ (sinScaled.^2);

isSmall = abs(theta) < 1e-14;
cotScaled(isSmall) = 0;
csc2Scaled(isSmall) = 0;

thetaCot = theta .* cotScaled;
thetaCotDerivative = cotScaled - b * theta .* csc2Scaled;

thetaCot(isSmall) = 1 / b;
thetaCotDerivative(isSmall) = 0;

shapeValues = a * thetaCot - c0 + 1i * d * theta;
shapeDerivatives = a * thetaCotDerivative + 1i * d;
end
