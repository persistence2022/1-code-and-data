function [values, indices] = turning_points(x)
    if ~isnumeric(x) || ~isreal(x) || (~isempty(x) && ~isvector(x))
        error('fatigue:InvalidHistory', 'History must be a real numeric vector.');
    end
    x = double(x(:));
    if any(~isfinite(x))
        error('fatigue:NonfiniteHistory', 'History must contain only finite values.');
    end
    n = numel(x);
    if n == 0
        values = zeros(0, 1);
        indices = zeros(0, 1);
        return
    end
    runIndices = find([true; x(2:end) ~= x(1:end-1)]);
    runValues = x(runIndices);
    nr = numel(runValues);
    if nr == 1
        values = x(1);
        indices = 1;
        return
    end
    runIndices(end) = n;
    if nr == 2
        values = runValues;
        indices = runIndices;
        return
    end
    rises = runValues(2:end) > runValues(1:end-1);
    keep = [true; rises(1:end-1) ~= rises(2:end); true];
    values = runValues(keep);
    indices = runIndices(keep);
end
