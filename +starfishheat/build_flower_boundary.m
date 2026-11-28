function boundary = build_flower_boundary(cfg)
%BUILD_FLOWER_BOUNDARY  Smooth "flower": a core disk with bulbs on narrow necks.
%
%   The shape is the zero level set of a soft union of signed distance
%   functions (core disk, bulb disks, neck capsules); the soft-min width
%   cfg.geometry.flower.fillet rounds every junction. The level set is
%   traced, resampled by arc length and replaced by a low-pass Fourier
%   series, so chunkie receives an analytic curve with exact derivatives.
%
%   A star-shaped polar curve r(theta) cannot have a bulb behind a neck
%   (its cross-sections only shrink outward), which is why this shape is
%   built differently from build_starfish_boundary.

geo = cfg.geometry.flower;

outline = trace_zero_level_set(geo);
coeffs  = fourier_fit(outline, geo.num_modes);

boundary = chunkerfunc(@(t) fourier_curve(coeffs, t), cfg.boundary.chunker_params);
end


%% ------------------------------------------------------------------------
function outline = trace_zero_level_set(geo)
[centers, radii] = starfishheat.flower_bulb_centers(geo);
reach = max(vecnorm(centers) + radii) + 4*geo.fillet;

gridAxis = -reach:geo.trace_spacing:reach;
[X, Y] = meshgrid(gridAxis, gridAxis);
F = reshape(flower_signed_distance(X(:), Y(:), geo, centers, radii), size(X));

% contourc returns [level, count; x..., y...] blocks; keep the longest loop.
C = contourc(gridAxis, gridAxis, F, [0 0]);
outline = [];
col = 1;
while col < size(C, 2)
    count = C(2, col);
    loop  = C(:, col+1:col+count);
    if size(loop, 2) > size(outline, 2)
        outline = loop;
    end
    col = col + count + 1;
end

% counter-clockwise => outward normals in chunkie
signedArea = 0.5 * sum(outline(1,:) .* circshift(outline(2,:), -1) ...
                     - circshift(outline(1,:), -1) .* outline(2,:));
if signedArea < 0
    outline = fliplr(outline);
end
end


function d = flower_signed_distance(x, y, geo, centers, radii)
numBulbs = size(centers, 2);
pieces = zeros(numel(x), 1 + 2*numBulbs);
pieces(:, 1) = hypot(x, y) - geo.core_radius;

for k = 1:numBulbs
    cx = centers(1, k);
    cy = centers(2, k);
    pieces(:, 1 + k) = hypot(x - cx, y - cy) - radii(k);

    % capsule around the segment from the origin to the bulb centre
    along = min(max((x*cx + y*cy) / (cx^2 + cy^2), 0), 1);
    pieces(:, 1 + numBulbs + k) = hypot(x - along*cx, y - along*cy) - geo.neck_width/2;
end

% soft minimum: smooth union with fillet radius ~ geo.fillet
hardMin = min(pieces, [], 2);
d = hardMin - geo.fillet * log(sum(exp(-(pieces - hardMin) / geo.fillet), 2));
end


%% ------------------------------------------------------------------------
function coeffs = fourier_fit(outline, numModes)
% Arc-length resample, FFT, and a smooth low-pass filter (no ringing).
closed  = [outline, outline(:, 1)];
segLen  = vecnorm(diff(closed, 1, 2));
closed  = closed(:, [true, segLen > 0]);          % drop repeated points
arcLen  = [0, cumsum(vecnorm(diff(closed, 1, 2)))];
numSamples = 8 * numModes;
sGrid   = linspace(0, arcLen(end), numSamples + 1);
sGrid(end) = [];

z = interp1(arcLen, closed(1,:), sGrid, 'pchip') + 1i*interp1(arcLen, closed(2,:), sGrid, 'pchip');
zHat = fft(z) / numSamples;

modes  = [0:numModes, -numModes:-1];
keep   = [1:numModes+1, numSamples-numModes+1:numSamples];
filter = exp(-36 * (abs(modes) / numModes).^8);

coeffs = struct('modes', modes(:), 'values', (zHat(keep) .* filter).');
end


function [r, d, d2] = fourier_curve(coeffs, t)
t = t(:).';
phase = exp(1i * coeffs.modes * t);
k = coeffs.modes;

z   = coeffs.values.' * phase;
dz  = (1i*k .* coeffs.values).' * phase;
d2z = (-(k.^2) .* coeffs.values).' * phase;

r  = [real(z);   imag(z)];
d  = [real(dz);  imag(dz)];
d2 = [real(d2z); imag(d2z)];
end
