function values = evaluate_yukawa_from_distances(distanceMatrix, strengths, kappa, blockSize, normalCosines)
%EVALUATE_YUKAWA_FROM_DISTANCES  Volume potential (or its normal derivative) from cached geometry.
%
%   V(x_i)      = sum_j K0(kappa r_ij) / (2 pi) * q_j
%   dV/dn(x_i)  = sum_j -kappa K1(kappa r_ij) / (2 pi) * cos_ij * q_j   (if normalCosines given)

wantNormalDerivative = nargin >= 5 && ~isempty(normalCosines);
numTargets = size(distanceMatrix, 1);
values = zeros(numTargets, 1);
strengths = strengths(:);

for firstTarget = 1:blockSize:numTargets
    batch = firstTarget:min(numTargets, firstTarget + blockSize - 1);
    r = distanceMatrix(batch, :);

    if wantNormalDerivative
        kernelValues = (-kappa / (2*pi)) * besselk(1, kappa * r) .* normalCosines(batch, :);
    else
        kernelValues = (1 / (2*pi)) * besselk(0, kappa * r);
    end
    values(batch) = kernelValues * strengths;
end
end
