function report = test_archive_rainflow(outputDirectory)
    if nargin < 1
        outputDirectory = '';
    end
    oldRng = rng;
    restoreRng = onCleanup(@() rng(oldRng));
    rng(20260910, 'twister');
    report = struct;
    report.matlab_version = version;
    report.release = version('-release');
    report.generated_local = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    report.algorithm = 'Independent ASTM three-point stack; finite-record residual count 0.5';
    report.official_available = exist('rainflow', 'file') == 2 && ...
        license('test', 'Signal_Toolbox');
    report.seed = 20260910;
    report.failures = {};
    report.case_results = struct('name', {}, 'samples', {}, 'cycle_rows', {}, ...
        'cycle_weight', {}, 'moments_m3_m5', {}, 'official_compared', {}, 'passed', {});
    astmX = [-2, 1, -3, 5, -1, 3, -4, 4, -3, 1, -2, 3, 2, 6];
    astmExpected = [ ...
        .5, 3, -.5, 1, 2; .5, 4, -1, 2, 3; 1, 4, 1, 5, 6; ...
        .5, 8, 1, 3, 4; 1, 3, -.5, 10, 11; 1, 1, 2.5, 12, 13; ...
        1, 7, .5, 8, 9; .5, 9, .5, 4, 7; .5, 10, 1, 7, 14];
    cases = { ...
        'ASTM_documented_reversals', astmX, astmExpected; ...
        'nested_closed_record', [0, 3, 1, 4, 0], [1,2,2,2,3; .5,4,2,1,4; .5,4,2,4,5]; ...
        'descending_ranges_are_residual', [0,3,1,2], [.5,3,1.5,1,2; .5,2,2,2,3; .5,1,1.5,3,4]; ...
        'single_closed_triangle', [0,1,0], [.5,1,.5,1,2; .5,1,.5,2,3]; ...
        'monotonic_rise', 1:8, [.5,7,4.5,1,8]; ...
        'monotonic_fall', 8:-1:1, [.5,7,4.5,1,8]; ...
        'two_points', [2,7], [.5,5,4.5,1,2]; ...
        'plateau_nested', [0,0,3,3,1,1,4,4], [1,2,2,3,5; .5,4,2,1,8]; ...
        'plateau_closed', [0,0,2,2,0,0], [.5,2,1,1,3; .5,2,1,3,6]; ...
        'constant_zero', zeros(1,12), zeros(0,5); ...
        'constant_nonzero', 9*ones(1,7), zeros(0,5); ...
        'singleton_extension', 5, zeros(0,5); ...
        'empty_extension', [], zeros(0,5); ...
        'column_orientation', astmX(:), astmExpected};
    for k = 1:size(cases, 1)
        runCase(cases{k,1}, cases{k,2}, cases{k,3});
    end
    for k = 1:64
        n = 50 + 13*k;
        x = cumsum(randn(n,1)) + 0.8*randn(n,1);
        if mod(k,4) == 0
            x = round(3*x)/3;
        end
        if mod(k,7) == 0
            x(end) = x(1);
        end
        runCase(sprintf('seeded_random_%02d',k), x, []);
    end
    runCase('periodic_sinusoid', sin((0:2048)'*2*pi/256), []);
    runCase('asymmetric_multifrequency', 3*sin((0:3000)'*.013) + ...
        sin((0:3000)'*.071) + .2*cos((0:3000)'*.23), []);
    try
        c = archivecore.rainflow_astm(astmX);
        shifted = archivecore.rainflow_astm(astmX + 16);
        target = c;
        target(:,3) = target(:,3) + 16;
        assertCyclesEqual(shifted, target, 'translation');
        scaled = archivecore.rainflow_astm(-2*astmX);
        target = c;
        target(:,2) = 2*target(:,2);
        target(:,3) = -2*target(:,3);
        assertCyclesEqual(scaled, target, 'negative scaling');
        assertClose(archivecore.cycle_damage(scaled,3), ...
            8*archivecore.cycle_damage(c,3), 'm3 scaling');
        assertClose(archivecore.cycle_damage(c,3,10), ...
            archivecore.cycle_damage(c,3)/10, 'S-N intercept');
        assert(archivecore.cycle_damage(zeros(0,5),3) == 0);
        mustReject(@() archivecore.rainflow_astm([0,NaN,1]), 'fatigue:NonfiniteHistory');
        mustReject(@() archivecore.rainflow_astm([0,Inf,1]), 'fatigue:NonfiniteHistory');
        mustReject(@() archivecore.rainflow_astm([1,2;3,4]), 'fatigue:InvalidHistory');
        mustReject(@() archivecore.rainflow_astm([1,1i]), 'fatigue:InvalidHistory');
        mustReject(@() archivecore.rainflow_astm([-realmax,realmax]), 'fatigue:RangeOverflow');
        mustReject(@() archivecore.cycle_damage(c,0), 'fatigue:InvalidSlope');
        mustReject(@() archivecore.cycle_damage(c,3,-1), 'fatigue:InvalidIntercept');
        report.invariance_and_validation_passed = true;
    catch err
        report.invariance_and_validation_passed = false;
        report.failures{end+1} = ['invariance/input validation: ' err.message];
    end
    largeX = randn(250000,1);
    startTime = tic;
    largeC = archivecore.rainflow_astm(largeX);
    report.large_history = struct('samples', numel(largeX), ...
        'cycle_rows', size(largeC,1), 'elapsed_seconds', toc(startTime));
    report.case_count = numel(report.case_results);
    report.official_comparison_count = sum([report.case_results.official_compared]);
    report.passed = isempty(report.failures);
    if ~isempty(outputDirectory)
        if ~isfolder(outputDirectory)
            mkdir(outputDirectory);
        end
        outputFile = fullfile(outputDirectory, 'rainflow_validation.json');
        fid = fopen(outputFile, 'w', 'n', 'UTF-8');
        if fid < 0
            error('fatigue:CannotWriteValidation', 'Cannot write %s', outputFile);
        end
        closeFile = onCleanup(@() fclose(fid));
        fprintf(fid, '%s\n', jsonencode(report, 'PrettyPrint', true));
        clear closeFile
    end
    fprintf('Rainflow tests: %d cases, %d official comparisons, passed=%d\n', ...
        report.case_count, report.official_comparison_count, report.passed);
    if ~report.passed
        error('fatigue:TestFailure', '%s', strjoin(report.failures, newline));
    end
    function runCase(name, x, expected)
        item = struct('name', name, 'samples', numel(x), 'cycle_rows', 0, ...
            'cycle_weight', 0, 'moments_m3_m5', [0,0], ...
            'official_compared', false, 'passed', false);
        try
            computed = archivecore.rainflow_astm(x);
            item.cycle_rows = size(computed,1);
            item.cycle_weight = sum(computed(:,1));
            item.moments_m3_m5 = [archivecore.cycle_damage(computed,3), ...
                archivecore.cycle_damage(computed,5)];
            if ~isempty(expected) || isempty(computed)
                assertCyclesEqual(computed, expected, [name ' expected']);
            end
            checkEndpoints(computed, x);
            [v,~] = archivecore.turning_points(x);
            assertClose(sum(computed(:,1)), max(0,(numel(v)-1)/2), ...
                [name ' reversal weight conservation']);
            if report.official_available && numel(x) >= 3
                official = rainflow(double(x(:)));
                assertCyclesEqual(computed, official, [name ' official']);
                item.official_compared = true;
            end
            item.passed = true;
        catch err
            report.failures{end+1} = [name ': ' err.message];
        end
        report.case_results(end+1) = item;
    end
end
function assertCyclesEqual(a, b, name)
    aa = aggregateCycles(a);
    bb = aggregateCycles(b);
    assert(isequal(size(aa),size(bb)), '%s: different aggregated shapes.', name);
    assertClose(aa,bb,[name ' weighted range/mean histogram']);
    for m = [3,5]
        assertClose(archivecore.cycle_damage(a,m),archivecore.cycle_damage(b,m), ...
            sprintf('%s damage m=%d',name,m));
    end
end
function result = aggregateCycles(c)
    if isempty(c)
        result = zeros(0,3);
        return
    end
    [pairs,~,group] = unique(c(:,2:3),'rows','sorted');
    weights = accumarray(group,c(:,1),[],@sum);
    result = [pairs,weights];
end
function checkEndpoints(c,x)
    if isempty(c)
        return
    end
    x = double(x(:));
    indices = c(:,4:5);
    assert(all(indices(:) == floor(indices(:))) && all(indices(:) >= 1) && ...
        all(indices(:) <= numel(x)), 'Cycle indices must reference original samples.');
    assert(all(c(:,4) < c(:,5)), 'Cycle endpoints must be time ordered.');
    assert(all(c(:,1) == 0.5 | c(:,1) == 1), 'Unexpected cycle weight.');
    assert(all(c(:,2) > 0), 'Zero-range cycles must not be emitted.');
    assertClose(c(:,2),abs(x(c(:,5))-x(c(:,4))), 'range endpoint consistency');
    assertClose(c(:,3),x(c(:,4))/2+x(c(:,5))/2, 'mean endpoint consistency');
end
function assertClose(a,b,name)
    assert(isequal(size(a),size(b)), '%s: shape mismatch.',name);
    if isempty(a)
        return
    end
    scale = max(1,max(abs(b(:))));
    assert(all(abs(a(:)-b(:)) <= 5e-11*scale), '%s: tolerance exceeded.',name);
end
function mustReject(fun,identifier)
    try
        fun();
    catch err
        assert(strcmp(err.identifier,identifier), 'Wrong error identifier: %s',err.identifier);
        return
    end
    error('fatigue:MissingValidation', 'Expected rejection %s.', identifier);
end
