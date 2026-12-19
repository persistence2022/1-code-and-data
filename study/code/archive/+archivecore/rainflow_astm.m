function cycles = rainflow_astm(x)
    [reversals, originalIndices] = archivecore.turning_points(x);
    nr = numel(reversals);
    if nr < 2
        cycles = zeros(0, 5);
        return
    end
    if ~isfinite(max(reversals) - min(reversals))
        error('fatigue:RangeOverflow', ...
            'History range exceeds finite double precision; rescale the loads.');
    end
    stackValue = zeros(nr, 1);
    stackIndex = zeros(nr, 1);
    cycles = zeros(nr - 1, 5);
    top = 0;
    nc = 0;
    for k = 1:nr
        top = top + 1;
        stackValue(top) = reversals(k);
        stackIndex(top) = originalIndices(k);
        while top >= 3
            earlierRange = abs(stackValue(top - 1) - stackValue(top - 2));
            laterRange = abs(stackValue(top) - stackValue(top - 1));
            if earlierRange > laterRange
                break
            end
            nc = nc + 1;
            pairMean = stackValue(top - 2) / 2 + stackValue(top - 1) / 2;
            if top == 3
                cycles(nc, :) = [0.5, earlierRange, pairMean, ...
                    stackIndex(1), stackIndex(2)];
                stackValue(1:2) = stackValue(2:3);
                stackIndex(1:2) = stackIndex(2:3);
                top = 2;
            else
                cycles(nc, :) = [1, earlierRange, pairMean, ...
                    stackIndex(top - 2), stackIndex(top - 1)];
                stackValue(top - 2) = stackValue(top);
                stackIndex(top - 2) = stackIndex(top);
                top = top - 2;
            end
        end
    end
    for k = 1:top - 1
        nc = nc + 1;
        cycles(nc, :) = [0.5, abs(stackValue(k + 1) - stackValue(k)), ...
            stackValue(k) / 2 + stackValue(k + 1) / 2, ...
            stackIndex(k), stackIndex(k + 1)];
    end
    cycles = cycles(1:nc, :);
end
