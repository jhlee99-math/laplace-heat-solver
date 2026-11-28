function style = plot_style()
%PLOT_STYLE  Shared colours for every figure (single-hue sequential map + series colours).

% Pale cream at the low end and saturated orange at the high end.
ramp = [ ...
    252 252 251; 255 241 222; 255 229 199; 255 216 172; 255 203 143; ...
    255 187 112; 254 170  82; 251 151  62; 248 134  49; 244 120  38; ...
    239 109  32; 233  99  27; 227  91  23; 220  83  20] / 255;

style = struct();
style.colormap = interp1(linspace(0, 1, size(ramp, 1)), ramp, linspace(0, 1, 256));
style.series   = [42 120 214; 235 104 52; 27 175 122; 237 161 0] / 255;  % blue, orange, aqua, yellow
style.ink      = [11 11 11] / 255;
style.muted    = [137 135 129] / 255;
style.hot      = [235 104 52] / 255;
style.cold     = [27 175 122] / 255;
style.surface  = [252 252 251] / 255;
end
