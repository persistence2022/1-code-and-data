function [totalDamage, contributions] = cycle_damage(cycles, m, intercept)
    if nargin < 3
        intercept = 1;
    end
    if ~isnumeric(cycles) || ~isreal(cycles) || size(cycles, 2) ~= 5 || ...
            any(~isfinite(cycles(:))) || any(cycles(:, 1) < 0) || ...
            any(cycles(:, 2) < 0)
        error('fatigue:InvalidCycles', 'Cycles must be a finite real N-by-5 matrix with nonnegative counts and ranges.');
    end
    if ~isnumeric(m) || ~isreal(m) || ~isscalar(m) || ~isfinite(m) || m <= 0
        error('fatigue:InvalidSlope', 'S-N slope must be a finite positive scalar.');
    end
    if ~isnumeric(intercept) || ~isreal(intercept) || ~isscalar(intercept) || ...
            ~isfinite(intercept) || intercept <= 0
        error('fatigue:InvalidIntercept', 'S-N intercept must be a finite positive scalar.');
    end
    contributions = double(cycles(:, 1)) .* double(cycles(:, 2)).^double(m) ./ double(intercept);
    if any(~isfinite(contributions))
        error('fatigue:DamageOverflow', 'Damage calculation overflowed; verify units and rescale.');
    end
    totalDamage = sum(contributions);
    if ~isfinite(totalDamage)
        error('fatigue:DamageOverflow', 'Summed damage overflowed; verify units and rescale.');
    end
end
