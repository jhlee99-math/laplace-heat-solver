function field = make_initial_field(initialCfg)
%MAKE_INITIAL_FIELD  u0(x, y) = exp(-sharpness * |(x, y) - center|^2).

x0 = initialCfg.center(1);
y0 = initialCfg.center(2);
a  = initialCfg.sharpness;

field = @(x, y) exp(-a*((x - x0).^2 + (y - y0).^2));
end
