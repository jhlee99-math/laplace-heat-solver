function kappa = principal_sqrt(s)
%PRINCIPAL_SQRT  kappa = sqrt(s) on the branch with real(kappa) >= 0.

kappa = sqrt(s);

if real(kappa) < 0 || (abs(real(kappa)) < 1e-14 && imag(kappa) < 0)
    kappa = -kappa;
end
end
