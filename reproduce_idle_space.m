% REPRODUCE_IDLE_SPACE Reproduce the main numerical result of the paper.
%
% Run from MATLAB:
%   run('reproduce_idle_space.m')
%
% Or from a terminal:
%   matlab -batch "run('reproduce_idle_space.m')"
%
% The script is self-contained. It computes the exact AoI-throughput
% frontiers, validates selected points with independent renewal simulations,
% and regenerates every file in figures/ and data/. It never loads the
% precomputed outputs shipped with the repository.

clearvars;
close all;
clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('reproduce_idle_space:ScriptLocation', ...
        'Run this file with run() so MATLAB can resolve its location.');
end
if ~isfile(scriptPath) && isfile([scriptPath, '.m'])
    scriptPath = [scriptPath, '.m'];
end
repoRoot = fileparts(scriptPath);
fastMode = strcmp(getenv('IDLESPACE_FAST'), '1');
cfg = make_config(repoRoot, fastMode);
ensure_directory(cfg.figureDir);
ensure_directory(cfg.dataDir);
rng(cfg.seed, 'twister');

fprintf('Idle Space main-result reproduction\n');
fprintf('Mode: %s\n', upper(cfg.mode));
fprintf('Seed: %d; simulation: %d replications x %d cycles/checkpoint\n', ...
    cfg.seed, cfg.numReplications, cfg.numCycles);

distributions = make_update_distributions(cfg);
for i = 1:numel(distributions)
    dist = distributions(i);
    seedOffset = 1000000 * (i - 1);

    zeroPrice = solve_zero_price(dist, cfg);
    zeroPrice.distribution = string(dist.shortName);
    equalAoI = solve_zero_wait_equal_aoi(zeroPrice, dist, cfg);
    equalAoI.distribution = string(dist.shortName);
    equalAoI.distributionName = string(dist.name);
    equalAoI.updateVariance_ms2 = dist.variance;
    equalAoI.updateSCV = dist.scv;

    [theoryPart, replicationsPart, summaryPart] = ...
        evaluate_frontier(dist, zeroPrice, ...
        equalAoI.R_ZW_equal_AoI_Mbps, cfg, seedOffset);

    if i == 1
        zeroPriceSolutions = zeroPrice;
        equalAoISolutions = equalAoI;
        frontierTheory = theoryPart;
        simulationReplications = replicationsPart;
        simulationSummary = summaryPart;
    else
        zeroPriceSolutions(i) = zeroPrice; %#ok<SAGROW>
        equalAoISolutions(i) = equalAoI; %#ok<SAGROW>
        frontierTheory = [frontierTheory; theoryPart]; %#ok<AGROW>
        simulationReplications = [simulationReplications; replicationsPart]; %#ok<AGROW>
        simulationSummary = [simulationSummary; summaryPart]; %#ok<AGROW>
    end
end

% Fixed HE2 counts are a transparent negative control: assigning the same
% packet count every cycle cannot exploit the observed cycle-start age.
he2Index = find(string({distributions.shortName}) == "HE_2", 1, 'first');
fixedControls = evaluate_fixed_controls( ...
    distributions(he2Index), zeroPriceSolutions(he2Index), cfg);

[rzwWithinCI95, maxRelativeError] = validate_results( ...
    frontierTheory, simulationSummary, zeroPriceSolutions, ...
    equalAoISolutions, cfg);

keyResults = make_key_results(distributions, zeroPriceSolutions, ...
    equalAoISolutions, simulationSummary, rzwWithinCI95, cfg);

make_main_figure(frontierTheory, simulationSummary, ...
    fixedControls, zeroPriceSolutions, equalAoISolutions, cfg);

writetable(frontierTheory, fullfile(cfg.dataDir, 'frontier_theory.csv'));
writetable(simulationReplications, ...
    fullfile(cfg.dataDir, 'simulation_replications.csv'));
writetable(simulationSummary, ...
    fullfile(cfg.dataDir, 'simulation_summary.csv'));
writetable(fixedControls, ...
    fullfile(cfg.dataDir, 'fixed_count_controls.csv'));
writetable(keyResults, fullfile(cfg.dataDir, 'key_results.csv'));

results = struct();
results.config = rmfield(cfg, {'repoRoot', 'figureDir', 'dataDir'});
results.distributions = rmfield(distributions, ...
    {'cdf', 'truncatedFirstMoment', 'sample'});
results.zeroPriceSolutions = zeroPriceSolutions;
results.equalAoISolutions = equalAoISolutions;
results.frontierTheory = frontierTheory;
results.simulationReplications = simulationReplications;
results.simulationSummary = simulationSummary;
results.fixedControls = fixedControls;
results.keyResults = keyResults;
results.RzwWithinCI95 = rzwWithinCI95;
results.maxRelativeAoIError = maxRelativeError;
results.figureArtifacts = struct( ...
    'pdf', fullfile('figures', 'idle_space_main_result.pdf'), ...
    'png', fullfile('figures', 'idle_space_main_result.png'), ...
    'fig', fullfile('figures', 'idle_space_main_result.fig'));
save(fullfile(cfg.dataDir, 'main_results.mat'), 'results');

write_validation_report(fullfile(cfg.dataDir, 'validation_report.txt'), ...
    keyResults, simulationSummary, cfg);

fprintf('\nKey results\n');
for i = 1:height(keyResults)
    fprintf(['  %-4s: rho=%.6f ms, R_sym=%.6f Mbps, ' ...
        'R_ZW=%.6f Mbps at zero-wait AoI %.6f ms\n'], ...
        char(keyResults.distribution(i)), ...
        keyResults.unconstrained_AoI_ms(i), ...
        keyResults.R_sym_Mbps(i), keyResults.R_ZW_Mbps(i), ...
        keyResults.zero_wait_AoI_ms(i));
end
fprintf('  Max absolute theory-simulation AoI error: %.4f%%\n', ...
    100 * maxRelativeError);
fprintf('Generated figures and data under:\n  %s\n', repoRoot);

%% Exact model and solver functions

function cfg = make_config(repoRoot, fastMode)
    cfg = struct();
    cfg.repoRoot = repoRoot;
    cfg.figureDir = fullfile(repoRoot, 'figures');
    cfg.dataDir = fullfile(repoRoot, 'data');
    cfg.mode = 'paper';

    % Physical parameters. Times are in ms and packet sizes are in bits.
    cfg.muY = 1.0;
    cfg.muX = 0.75;
    cfg.varX = cfg.muX^2;
    cfg.L = 8000;
    cfg.bitsPerMsPerMbps = 1000;
    cfg.RceilMbps = (cfg.L / cfg.muX) / cfg.bitsPerMsPerMbps;

    % Equal-weight balanced HE2 rates. These preserve E[Y]=1 and c_Y^2=2.
    cfg.he2Weights = [0.5, 0.5];
    cfg.he2Rates = [1 / (1 - 1 / sqrt(2)), ...
        1 / (1 + 1 / sqrt(2))];

    cfg.lambdaTol = 1e-11;
    cfg.xiTol = 1e-11;
    cfg.countTol = 2e-9;
    cfg.residualTolerance = 2e-9;
    cfg.numericalTolerance = 1e-10;
    cfg.maxBisectionIterations = 200;
    cfg.maxBracketDoublings = 100;
    cfg.policyGridPoints = 20001;
    cfg.equalAoIRateToleranceMbps = 1e-8;
    cfg.equalAoIAoIToleranceMs = 1e-9;
    cfg.frontierMaxFraction = 0.85;
    cfg.numFrontierPoints = 91;
    cfg.numCycles = 1e5;
    cfg.numReplications = 20;
    cfg.seed = 20260723;
    cfg.fixedBaselineCounts = 0:3;
    cfg.maxAcceptedRelativeAoIError = 0.004;
    cfg.pngResolution = 600;

    if fastMode
        cfg.mode = 'fast';
        cfg.numFrontierPoints = 41;
        cfg.numCycles = 2e4;
        cfg.numReplications = 4;
        cfg.maxAcceptedRelativeAoIError = 0.03;
    end
end

function distributions = make_update_distributions(cfg)
    mu = cfg.muY;
    expDist = struct();
    expDist.name = 'Exponential';
    expDist.shortName = 'Exp';
    expDist.mean = mu;
    expDist.secondMoment = 2 * mu^2;
    expDist.variance = mu^2;
    expDist.scv = 1;
    expDist.weights = [];
    expDist.rates = [];
    expDist.cdf = @(d) exponential_cdf(d, mu);
    expDist.truncatedFirstMoment = ...
        @(d) exponential_truncated_first_moment(d, mu);
    expDist.sample = @(stream, sz) sample_exponential(stream, sz, mu);

    weights = cfg.he2Weights(:).';
    rates = cfg.he2Rates(:).';
    heMean = sum(weights ./ rates);
    heSecondMoment = sum(2 * weights ./ (rates .^ 2));
    heDist = struct();
    heDist.name = 'Balanced HE_2';
    heDist.shortName = 'HE_2';
    heDist.mean = heMean;
    heDist.secondMoment = heSecondMoment;
    heDist.variance = heSecondMoment - heMean^2;
    heDist.scv = heDist.variance / heMean^2;
    heDist.weights = weights;
    heDist.rates = rates;
    heDist.cdf = @(d) mixture_exponential_cdf(d, weights, rates);
    heDist.truncatedFirstMoment = ...
        @(d) mixture_exponential_truncated_first_moment(d, weights, rates);
    heDist.sample = ...
        @(stream, sz) sample_mixture_exponential(stream, sz, weights, rates);

    distributions = [expDist, heDist];
end

function sol = solve_zero_price(dist, cfg)
    lambdaLo = 0;
    lambdaHi = cfg.muY + dist.secondMoment / (2 * cfg.muY);
    loStats = evaluate_staircase(lambdaLo, 0, dist, cfg);
    hiStats = evaluate_staircase(lambdaHi, 0, dist, cfg);
    evaluations = 2;
    if loStats.dinkelbachResidual < -cfg.residualTolerance ...
            || hiStats.dinkelbachResidual > cfg.residualTolerance
        error('solve_zero_price:InvalidBracket', ...
            'The zero-price AoI root is not bracketed.');
    end

    for iteration = 1:cfg.maxBisectionIterations
        lambdaMid = 0.5 * (lambdaLo + lambdaHi);
        midStats = evaluate_staircase(lambdaMid, 0, dist, cfg);
        evaluations = evaluations + 1;
        if midStats.dinkelbachResidual > 0
            lambdaLo = lambdaMid;
            loStats = midStats;
        else
            lambdaHi = lambdaMid;
            hiStats = midStats;
        end
        if lambdaHi - lambdaLo <= cfg.lambdaTol
            break;
        end
    end
    if lambdaHi - lambdaLo > cfg.lambdaTol
        error('solve_zero_price:NoConvergence', ...
            'Zero-price lambda bisection did not converge.');
    end

    rootStats = evaluate_staircase(0.5 * (lambdaLo + lambdaHi), ...
        0, dist, cfg);
    candidates = [loStats, hiStats, rootStats];
    [~, bestIndex] = min(abs([candidates.dinkelbachResidual]));
    rootStats = candidates(bestIndex);
    if abs(rootStats.dinkelbachResidual) > cfg.residualTolerance
        error('solve_zero_price:Residual', ...
            'Zero-price residual exceeds the configured tolerance.');
    end

    tailSumCount = sum(dist.cdf(rootStats.delta));
    if abs(tailSumCount - rootStats.meanCount) > cfg.countTol
        error('solve_zero_price:TailSumMismatch', ...
            'Tail-sum and staircase mean counts disagree.');
    end

    sol = struct();
    sol.rho = rootStats.lambda;
    sol.lambda = rootStats.lambda;
    sol.beta = 0;
    sol.xi = rootStats.lambda;
    sol.stats = rootStats;
    sol.meanCount = rootStats.meanCount;
    sol.RsymMbps = rootStats.rateMbps;
    sol.tailSumCount = tailSumCount;
    sol.lambdaBracket = [lambdaLo, lambdaHi];
    sol.evaluations = evaluations + 1;
    sol.iterations = iteration;
end

function sol = solve_competitive_phase(RminMbps, zeroPrice, dist, cfg)
    if ~isscalar(RminMbps) || ~isfinite(RminMbps) || RminMbps < 0 ...
            || RminMbps >= cfg.RceilMbps
        error('solve_competitive_phase:InvalidRate', ...
            'R_min must lie in [0, physical ceiling).');
    end
    RminBitsPerMs = RminMbps * cfg.bitsPerMsPerMbps;
    nbar = RminBitsPerMs * cfg.muY ...
        / (cfg.L - RminBitsPerMs * cfg.muX);

    if nbar <= zeroPrice.meanCount + cfg.countTol
        sol = package_solution('symbiotic', RminMbps, nbar, ...
            zeroPrice.rho, 0, zeroPrice.rho, zeroPrice.stats, ...
            [zeroPrice.rho, zeroPrice.rho], cfg);
        return;
    end

    xiLo = zeroPrice.rho;
    loStats = evaluate_staircase(xiLo, 0, dist, cfg);
    xiHi = max(xiLo + cfg.muX, ...
        xiLo + cfg.muX * (nbar - loStats.meanCount + 1));
    hiStats = evaluate_staircase(xiHi, 0, dist, cfg);
    for doubling = 1:cfg.maxBracketDoublings
        if hiStats.meanCount >= nbar
            break;
        end
        xiHi = xiLo + 2 * (xiHi - xiLo);
        hiStats = evaluate_staircase(xiHi, 0, dist, cfg);
    end
    if hiStats.meanCount < nbar
        error('solve_competitive_phase:UnbracketedXi', ...
            'Failed to bracket the competitive xi root.');
    end

    for iteration = 1:cfg.maxBisectionIterations
        xiMid = 0.5 * (xiLo + xiHi);
        midStats = evaluate_staircase(xiMid, 0, dist, cfg);
        if midStats.meanCount >= nbar
            xiHi = xiMid;
            hiStats = midStats;
        else
            xiLo = xiMid;
            loStats = midStats;
        end
        if xiHi - xiLo <= cfg.xiTol ...
                && abs(hiStats.meanCount - nbar) <= cfg.countTol
            break;
        end
    end
    if xiHi - xiLo > cfg.xiTol ...
            || abs(hiStats.meanCount - nbar) > cfg.countTol
        error('solve_competitive_phase:NoConvergence', ...
            'Competitive xi search did not meet its tolerances.');
    end

    xi = xiHi;
    lambda = hiStats.cycleArea / hiStats.cycleTime;
    beta = cfg.muX * (xi - lambda);
    sol = package_solution('competitive', RminMbps, nbar, ...
        lambda, beta, xi, hiStats, [xiLo, xiHi], cfg);
    sol.bracketLowerCount = loStats.meanCount;
    sol.bracketUpperCount = hiStats.meanCount;

    if beta <= 0 || lambda <= zeroPrice.rho + cfg.numericalTolerance
        error('solve_competitive_phase:InvalidSolution', ...
            'Competitive solution did not recover a positive premium.');
    end
    verify_staircase_invariance(lambda, beta, xi, dist, cfg);
end

function sol = package_solution(phase, RminMbps, nbar, lambda, beta, ...
        xi, stats, bracket, cfg)
    sol = struct();
    sol.phase = string(phase);
    sol.RminMbps = RminMbps;
    sol.nbar = nbar;
    sol.lambda = lambda;
    sol.beta = max(0, beta);
    sol.xi = xi;
    sol.stats = stats;
    sol.meanCount = stats.meanCount;
    sol.optimalAoI = stats.cycleArea / stats.cycleTime;
    sol.achievedRateMbps = stats.rateMbps;
    sol.residual = stats.cycleArea - lambda * stats.cycleTime;
    sol.bracket = bracket;
    sol.isFeasible = stats.meanCount >= nbar - cfg.countTol;
end

function verify_staircase_invariance(lambda, beta, xi, dist, cfg)
    left = evaluate_staircase(lambda, beta, dist, cfg);
    right = evaluate_staircase(xi, 0, dist, cfg);
    upperAge = max([10 * cfg.muY; left.delta; right.delta; 1]);
    ages = linspace(0, upperAge, cfg.policyGridPoints).';
    if any(staircase_counts(ages, left.delta) ...
            ~= staircase_counts(ages, right.delta))
        error('solve_competitive_phase:InvarianceFailure', ...
            'Recovered and xi-form staircases differ.');
    end
end

function result = solve_zero_wait_equal_aoi(zeroPrice, dist, cfg)
    zeroWait = evaluate_fixed_count(0, dist, cfg);
    targetAoI = zeroWait.aoi;
    xiLo = zeroPrice.rho;
    statsLo = evaluate_staircase(xiLo, 0, dist, cfg);
    residualLo = statsLo.aoi - targetAoI;
    if residualLo > cfg.equalAoIAoIToleranceMs
        error('solve_zero_wait_equal_aoi:Baseline', ...
            'The zero-price optimum is worse than zero-wait.');
    end

    xiHi = xiLo + cfg.muX;
    statsHi = evaluate_staircase(xiHi, 0, dist, cfg);
    residualHi = statsHi.aoi - targetAoI;
    expansions = 0;
    while residualHi < 0 && expansions < cfg.maxBracketDoublings
        xiHi = xiLo + 2 * (xiHi - xiLo);
        statsHi = evaluate_staircase(xiHi, 0, dist, cfg);
        residualHi = statsHi.aoi - targetAoI;
        expansions = expansions + 1;
    end
    if residualHi < 0
        error('solve_zero_wait_equal_aoi:Unbracketed', ...
            'The xi search did not reach the zero-wait AoI.');
    end

    for iteration = 1:cfg.maxBisectionIterations
        xiMid = 0.5 * (xiLo + xiHi);
        statsMid = evaluate_staircase(xiMid, 0, dist, cfg);
        residualMid = statsMid.aoi - targetAoI;
        if residualMid <= 0
            xiLo = xiMid;
            statsLo = statsMid;
            residualLo = residualMid;
        else
            xiHi = xiMid;
            statsHi = statsMid;
            residualHi = residualMid;
        end
        if xiHi - xiLo <= cfg.xiTol
            break;
        end
    end
    if xiHi - xiLo > cfg.xiTol
        error('solve_zero_wait_equal_aoi:NoConvergence', ...
            'Equal-AoI xi bisection did not converge.');
    end

    xiRoot = 0.5 * (xiLo + xiHi);
    statsRoot = evaluate_staircase(xiRoot, 0, dist, cfg);
    rateRoot = statsRoot.rateMbps;
    solRoot = solve_competitive_phase(rateRoot, zeroPrice, dist, cfg);
    directResidual = statsRoot.aoi - targetAoI;
    residual = solRoot.optimalAoI - targetAoI;
    rateResidual = solRoot.achievedRateMbps - rateRoot;
    if abs(residual) > cfg.equalAoIAoIToleranceMs ...
            || abs(directResidual) > cfg.equalAoIAoIToleranceMs ...
            || abs(rateResidual) > cfg.equalAoIRateToleranceMbps
        error('solve_zero_wait_equal_aoi:CrossCheck', ...
            'The equal-AoI root failed its independent cross-check.');
    end

    result = struct();
    result.zeroWaitAoI_ms = zeroWait.aoi;
    result.zeroWaitThroughput_Mbps = zeroWait.rateMbps;
    result.R_sym_Mbps = zeroPrice.RsymMbps;
    result.R_ZW_equal_AoI_Mbps = rateRoot;
    result.extraThroughputVsZeroWait_Mbps = ...
        rateRoot - zeroWait.rateMbps;
    result.normalizedByPhysicalCeiling = rateRoot / cfg.RceilMbps;
    result.intersectionAoI_ms = solRoot.optimalAoI;
    result.AoIResidual_ms = residual;
    result.directAoIResidual_ms = directResidual;
    result.achievedRateResidual_Mbps = rateResidual;
    result.phase = string(solRoot.phase);
    result.meanCount = solRoot.meanCount;
    result.xi_ms = xiRoot;
    result.beta_ms2 = cfg.muX * (xiRoot - statsRoot.aoi);
    result.rateBracket_Mbps = sort([statsLo.rateMbps, statsHi.rateMbps]);
    result.xiBracket_ms = [xiLo, xiHi];
    result.iterations = iteration;
end

function fixed = evaluate_fixed_count(count, dist, cfg)
    n = round(double(count));
    meanCount = n;
    meanCountSquared = n^2;
    meanAgeCount = n * dist.mean;
    cycleTime = cfg.muX * meanCount + cfg.muY;
    cycleArea = cfg.muX * meanAgeCount + cfg.muY^2 + 0.5 * ( ...
        cfg.muX^2 * meanCountSquared + dist.secondMoment ...
        + (cfg.varX + 2 * cfg.muX * cfg.muY) * meanCount);
    fixed = struct();
    fixed.count = n;
    fixed.aoi = cycleArea / cycleTime;
    fixed.rateMbps = (cfg.L * meanCount / cycleTime) ...
        / cfg.bitsPerMsPerMbps;
    fixed.cycleTime = cycleTime;
end

function controls = evaluate_fixed_controls(dist, zeroPrice, cfg)
    counts = cfg.fixedBaselineCounts(:);
    controls = table('Size', [numel(counts), 8], ...
        'VariableTypes', {'string', 'double', 'double', 'double', ...
        'double', 'double', 'double', 'string'}, ...
        'VariableNames', {'distribution', 'fixed_count', 'R_fixed_Mbps', ...
        'fixed_AoI_ms', 'cycle_time_ms', 'optimal_AoI_at_R_fixed_ms', ...
        'age_aware_AoI_advantage_ms', 'age_aware_phase'});
    for i = 1:numel(counts)
        fixed = evaluate_fixed_count(counts(i), dist, cfg);
        ageAware = solve_competitive_phase( ...
            fixed.rateMbps, zeroPrice, dist, cfg);
        controls(i, :) = table(string(dist.shortName), fixed.count, ...
            fixed.rateMbps, fixed.aoi, fixed.cycleTime, ...
            ageAware.optimalAoI, fixed.aoi - ageAware.optimalAoI, ...
            string(ageAware.phase), ...
            'VariableNames', controls.Properties.VariableNames);
    end
end

function [theory, replications, summary] = evaluate_frontier( ...
        dist, zeroPrice, extraRateMbps, cfg, seedOffset)
    label = string(dist.shortName);
    baseGrid = linspace(0, cfg.frontierMaxFraction * cfg.RceilMbps, ...
        cfg.numFrontierPoints).';
    rates = unique([baseGrid; zeroPrice.RsymMbps; extraRateMbps], 'sorted');
    theory = table('Size', [numel(rates), 10], ...
        'VariableTypes', {'string', 'double', 'double', 'double', ...
        'double', 'double', 'double', 'double', 'double', 'string'}, ...
        'VariableNames', {'distribution', 'R_min_Mbps', 'nbar', ...
        'optimal_AoI_ms', 'lambda', 'beta', 'xi', 'mean_count', ...
        'R_sym_Mbps', 'phase'});
    for i = 1:numel(rates)
        sol = solve_competitive_phase(rates(i), zeroPrice, dist, cfg);
        theory(i, :) = table(label, rates(i), sol.nbar, sol.optimalAoI, ...
            sol.lambda, sol.beta, sol.xi, sol.meanCount, ...
            zeroPrice.RsymMbps, string(sol.phase), ...
            'VariableNames', theory.Properties.VariableNames);
    end

    targets = unique([0; 0.5 * zeroPrice.RsymMbps; ...
        zeroPrice.RsymMbps; 1.2 * zeroPrice.RsymMbps; ...
        0.5 * cfg.RceilMbps; 0.75 * cfg.RceilMbps; extraRateMbps], ...
        'sorted');
    targets = targets(targets < cfg.RceilMbps ...
        - 10 * eps(cfg.RceilMbps));
    replications = table('Size', [0, 7], ...
        'VariableTypes', {'string', 'double', 'double', 'double', ...
        'double', 'double', 'double'}, ...
        'VariableNames', {'distribution', 'R_min_Mbps', 'replication', ...
        'simulated_AoI_ms', 'achieved_rate_Mbps', 'num_cycles', 'seed'});
    summary = table('Size', [0, 9], ...
        'VariableTypes', {'string', 'double', 'double', 'double', ...
        'double', 'double', 'double', 'double', 'logical'}, ...
        'VariableNames', {'distribution', 'R_min_Mbps', 'theory_AoI_ms', ...
        'simulation_AoI_ms', 'simulation_AoI_CI95_ms', ...
        'achieved_rate_Mbps', 'achieved_rate_CI95_Mbps', ...
        'relative_AoI_error', 'mean_meets_target'});

    for i = 1:numel(targets)
        sol = solve_competitive_phase(targets(i), zeroPrice, dist, cfg);
        baseSeed = cfg.seed + seedOffset + 700000 + 1000 * i;
        simulation = simulate_renewal_cycles(sol, dist, cfg, baseSeed);
        replication = (1:cfg.numReplications).';
        replications = [replications; table( ...
            repmat(label, cfg.numReplications, 1), ...
            repmat(targets(i), cfg.numReplications, 1), replication, ...
            simulation.aoiReplications, simulation.rateReplicationsMbps, ...
            repmat(cfg.numCycles, cfg.numReplications, 1), simulation.seeds, ...
            'VariableNames', replications.Properties.VariableNames)]; %#ok<AGROW>
        summary = [summary; table(label, targets(i), sol.optimalAoI, ...
            simulation.aoiMean, simulation.aoiCI95, ...
            simulation.rateMeanMbps, simulation.rateCI95, ...
            simulation.relativeAoIError, simulation.meanMeetsTarget, ...
            'VariableNames', summary.Properties.VariableNames)]; %#ok<AGROW>
    end
end

function simulation = simulate_renewal_cycles(sol, dist, cfg, baseSeed)
    nCycles = cfg.numCycles;
    nRep = cfg.numReplications;
    aoi = nan(nRep, 1);
    rate = nan(nRep, 1);
    seeds = nan(nRep, 1);
    for rep = 1:nRep
        seed = baseSeed + rep;
        seeds(rep) = seed;
        stream = RandStream('mt19937ar', 'Seed', seed);
        Ysequence = dist.sample(stream, [nCycles + 1, 1]);
        D = Ysequence(1:end-1);
        Y = Ysequence(2:end);
        counts = staircase_counts(D, sol.stats.delta);
        payloadTime = zeros(nCycles, 1);
        for packetIndex = 1:max(counts)
            active = counts >= packetIndex;
            payloadTime(active) = payloadTime(active) ...
                - cfg.muX * log(max(rand(stream, nnz(active), 1), ...
                realmin('double')));
        end
        T = payloadTime + Y;
        Q = D .* T + 0.5 * T .^ 2;
        aoi(rep) = sum(Q) / sum(T);
        rate(rep) = (cfg.L * sum(counts) / sum(T)) ...
            / cfg.bitsPerMsPerMbps;
    end

    tcrit = t_critical_95(nRep);
    simulation = struct();
    simulation.aoiReplications = aoi;
    simulation.rateReplicationsMbps = rate;
    simulation.seeds = seeds;
    simulation.aoiMean = mean(aoi);
    simulation.aoiCI95 = tcrit * std(aoi, 0) / sqrt(nRep);
    simulation.rateMeanMbps = mean(rate);
    simulation.rateCI95 = tcrit * std(rate, 0) / sqrt(nRep);
    simulation.relativeAoIError = ...
        abs(simulation.aoiMean - sol.optimalAoI) / sol.optimalAoI;
    simulation.meanMeetsTarget = simulation.rateMeanMbps >= sol.RminMbps;
end

function stats = evaluate_staircase(lambda, beta, dist, cfg)
    delta = staircase_breakpoints(lambda, beta, cfg);
    F = min(max(dist.cdf(delta), 0), 1);
    H = max(dist.truncatedFirstMoment(delta), 0);
    n = (1:numel(delta)).';
    meanCount = sum(F);
    meanCountSquared = sum((2 * n - 1) .* F);
    meanAgeCount = sum(H);
    cycleTime = cfg.muX * meanCount + cfg.muY;
    cycleArea = cfg.muX * meanAgeCount + cfg.muY^2 + 0.5 * ( ...
        cfg.muX^2 * meanCountSquared + dist.secondMoment ...
        + (cfg.varX + 2 * cfg.muX * cfg.muY) * meanCount);

    stats = struct();
    stats.lambda = lambda;
    stats.beta = beta;
    stats.delta = delta;
    stats.meanCount = meanCount;
    stats.meanCountSquared = meanCountSquared;
    stats.meanAgeCount = meanAgeCount;
    stats.cycleTime = cycleTime;
    stats.cycleArea = cycleArea;
    stats.aoi = cycleArea / cycleTime;
    stats.rateMbps = (cfg.L * meanCount / cycleTime) ...
        / cfg.bitsPerMsPerMbps;
    stats.dinkelbachResidual = cycleArea - lambda * cycleTime;
end

function delta = staircase_breakpoints(lambda, beta, cfg)
    beta = max(beta, 0);
    base = lambda - cfg.muY + beta / cfg.muX ...
        - cfg.varX / (2 * cfg.muX);
    upper = (base + 0.5 * cfg.muX) / cfg.muX;
    if upper < -cfg.numericalTolerance
        delta = zeros(0, 1);
        return;
    end
    K = floor(max(0, upper) + 32 * eps(max(1, abs(upper))));
    if K == 0
        delta = zeros(0, 1);
        return;
    end
    n = (1:K).';
    delta = base - (n - 0.5) * cfg.muX;
    delta = delta(delta >= -cfg.numericalTolerance);
    delta(abs(delta) <= cfg.numericalTolerance) = 0;
end

function counts = staircase_counts(ages, delta)
    counts = zeros(size(ages));
    for i = 1:numel(delta)
        counts = counts + (ages <= delta(i));
    end
end

%% Validation and output functions

function [rzwWithinCI95, maxRelativeError] = validate_results( ...
        theory, summary, zeroPrice, equalAoI, cfg)
    expected = [ ...
        1.98138569149887, 1.43085738472183, 2.56975368419889; ...
        2.33982443002333, 3.23084425531229, 5.73649435595472];
    actual = [[zeroPrice.rho].', [zeroPrice.RsymMbps].', ...
        [equalAoI.R_ZW_equal_AoI_Mbps].'];
    if max(abs(actual - expected), [], 'all') > 5e-8
        error('validate_results:AnchorMismatch', ...
            'Computed anchors do not match the paper configuration.');
    end

    maxRelativeError = max(summary.relative_AoI_error);
    if maxRelativeError > cfg.maxAcceptedRelativeAoIError
        error('validate_results:SimulationMismatch', ...
            'A theory-simulation AoI discrepancy exceeds %.2f%%.', ...
            100 * cfg.maxAcceptedRelativeAoIError);
    end

    rzwWithinCI95 = false(numel(equalAoI), 1);
    for i = 1:numel(equalAoI)
        label = string(equalAoI(i).distribution);
        mask = summary.distribution == label ...
            & abs(summary.R_min_Mbps ...
            - equalAoI(i).R_ZW_equal_AoI_Mbps) ...
            <= cfg.equalAoIRateToleranceMbps;
        row = find(mask, 1, 'first');
        if isempty(row)
            error('validate_results:MissingRzwCheckpoint', ...
                'The R_ZW simulation checkpoint is missing for %s.', label);
        end
        rzwWithinCI95(i) = abs(summary.simulation_AoI_ms(row) ...
            - equalAoI(i).zeroWaitAoI_ms) ...
            <= summary.simulation_AoI_CI95_ms(row);
    end
    if strcmp(cfg.mode, 'paper') && ~all(rzwWithinCI95)
        error('validate_results:RzwConfidenceInterval', ...
            'A paper-mode R_ZW confidence interval misses zero-wait AoI.');
    end

    for i = 1:numel(zeroPrice)
        label = string(zeroPrice(i).distribution);
        plateau = theory.distribution == label ...
            & theory.R_min_Mbps <= zeroPrice(i).RsymMbps ...
            + cfg.equalAoIRateToleranceMbps;
        if max(abs(theory.optimal_AoI_ms(plateau) ...
                - zeroPrice(i).rho)) > 20 * cfg.residualTolerance
            error('validate_results:NonFlatPlateau', ...
                'The computed symbiotic segment is not flat.');
        end
    end
end

function keyResults = make_key_results(distributions, zeroPrice, ...
        equalAoI, summary, rzwWithinCI95, cfg)
    n = numel(distributions);
    keyResults = table('Size', [n, 11], ...
        'VariableTypes', {'string', 'double', 'double', 'double', ...
        'double', 'double', 'double', 'double', 'double', ...
        'double', 'logical'}, ...
        'VariableNames', {'distribution', 'update_variance_ms2', ...
        'update_scv', 'unconstrained_AoI_ms', 'R_sym_Mbps', ...
        'zero_wait_AoI_ms', 'R_ZW_Mbps', 'R_ZW_over_ceiling', ...
        'physical_ceiling_Mbps', ...
        'max_abs_relative_AoI_error_percent', 'R_ZW_within_95pct_CI'});
    for i = 1:n
        label = string(distributions(i).shortName);
        maxErrorPercent = 100 * max(summary.relative_AoI_error( ...
            summary.distribution == label));
        keyResults(i, :) = table(label, distributions(i).variance, ...
            distributions(i).scv, zeroPrice(i).rho, ...
            zeroPrice(i).RsymMbps, equalAoI(i).zeroWaitAoI_ms, ...
            equalAoI(i).R_ZW_equal_AoI_Mbps, ...
            equalAoI(i).normalizedByPhysicalCeiling, cfg.RceilMbps, ...
            maxErrorPercent, rzwWithinCI95(i), ...
            'VariableNames', keyResults.Properties.VariableNames);
    end
end

function artifacts = make_main_figure(theory, summary, fixedControls, ...
        zeroPrice, equalAoI, cfg)
    style = figure_style();
    labels = string({zeroPrice.distribution});
    expIndex = find(labels == "Exp", 1, 'first');
    he2Index = find(labels == "HE_2", 1, 'first');
    expTheory = sortrows(theory(theory.distribution == "Exp", :), ...
        'R_min_Mbps');
    he2Theory = sortrows(theory(theory.distribution == "HE_2", :), ...
        'R_min_Mbps');
    highCheckpoint = 0.75 * cfg.RceilMbps;
    expSummary = select_checkpoints(summary(summary.distribution == "Exp", :), ...
        [zeroPrice(expIndex).RsymMbps, ...
        equalAoI(expIndex).R_ZW_equal_AoI_Mbps, highCheckpoint], cfg);
    he2Summary = select_checkpoints(summary(summary.distribution == "HE_2", :), ...
        [zeroPrice(he2Index).RsymMbps, ...
        equalAoI(he2Index).R_ZW_equal_AoI_Mbps, highCheckpoint], cfg);
    fixedN0 = fixedControls(fixedControls.fixed_count == 0, :);
    fixedN1 = fixedControls(fixedControls.fixed_count == 1, :);

    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', ...
        'Position', [1, 1, 7.15, 3.35], 'Renderer', 'painters');
    ax1 = axes(fig, 'Position', [0.075, 0.18, 0.53, 0.62]);
    ax2 = axes(fig, 'Position', [0.69, 0.18, 0.285, 0.62]);
    hold(ax1, 'on');
    hold(ax2, 'on');
    apply_axes_style(ax1, style);
    apply_axes_style(ax2, style);

    expTheoryHandle = plot(ax1, expTheory.R_min_Mbps, ...
        expTheory.optimal_AoI_ms, ':', 'Color', style.vermillion, ...
        'LineWidth', 1.55);
    he2TheoryHandle = plot(ax1, he2Theory.R_min_Mbps, ...
        he2Theory.optimal_AoI_ms, '-', 'Color', style.blue, ...
        'LineWidth', 1.65);
    expSimulationHandle = plot(ax1, expSummary.R_min_Mbps, ...
        expSummary.simulation_AoI_ms, 's', ...
        'Color', style.vermillion, 'MarkerFaceColor', style.vermillion, ...
        'MarkerSize', 5.0, 'LineStyle', 'none');
    he2SimulationHandle = plot(ax1, he2Summary.R_min_Mbps, ...
        he2Summary.simulation_AoI_ms, 'o', ...
        'Color', style.blue, 'MarkerFaceColor', style.blue, ...
        'MarkerSize', 5.4, 'LineStyle', 'none');

    yLimits = [1.88, 3.92];
    plot(ax1, [zeroPrice(expIndex).RsymMbps, ...
        zeroPrice(expIndex).RsymMbps], yLimits, '--', ...
        'Color', lighten(style.vermillion, 0.58), 'LineWidth', 0.65, ...
        'HandleVisibility', 'off');
    plot(ax1, [zeroPrice(he2Index).RsymMbps, ...
        zeroPrice(he2Index).RsymMbps], yLimits, '--', ...
        'Color', lighten(style.blue, 0.58), 'LineWidth', 0.65, ...
        'HandleVisibility', 'off');
    plot(ax1, [0, equalAoI(he2Index).R_ZW_equal_AoI_Mbps], ...
        [equalAoI(he2Index).zeroWaitAoI_ms, ...
        equalAoI(he2Index).zeroWaitAoI_ms], ':', ...
        'Color', style.midGray, 'LineWidth', 0.75, ...
        'HandleVisibility', 'off');
    plot(ax1, [fixedN1.R_fixed_Mbps, fixedN1.R_fixed_Mbps], ...
        [fixedN1.optimal_AoI_at_R_fixed_ms, fixedN1.fixed_AoI_ms], ...
        '--', 'Color', style.midGray, 'LineWidth', 0.75, ...
        'HandleVisibility', 'off');
    fixedHandle = plot(ax1, fixedN1.R_fixed_Mbps, fixedN1.fixed_AoI_ms, ...
        'd', 'Color', style.purple, 'MarkerFaceColor', style.purple, ...
        'MarkerSize', 6.2, 'LineStyle', 'none');
    zeroWaitHandle = plot(ax1, fixedN0.R_fixed_Mbps, fixedN0.fixed_AoI_ms, ...
        'd', 'Color', style.charcoal, 'MarkerFaceColor', 'w', ...
        'MarkerSize', 6.2, 'LineStyle', 'none', 'LineWidth', 0.9);

    arrowY = 2.94;
    plot(ax1, [0.18, zeroPrice(he2Index).RsymMbps - 0.12], ...
        [arrowY, arrowY], '-', 'Color', style.blue, 'LineWidth', 0.85, ...
        'HandleVisibility', 'off');
    plot(ax1, 0.18, arrowY, '<', 'Color', style.blue, ...
        'MarkerFaceColor', style.blue, 'MarkerSize', 4.0, ...
        'HandleVisibility', 'off');
    plot(ax1, zeroPrice(he2Index).RsymMbps - 0.12, arrowY, '>', ...
        'Color', style.blue, 'MarkerFaceColor', style.blue, ...
        'MarkerSize', 4.0, 'HandleVisibility', 'off');
    text(ax1, 0.5 * zeroPrice(he2Index).RsymMbps, arrowY + 0.08, ...
        'Symbiotic', 'Color', style.blue, 'FontName', style.fontName, ...
        'FontSize', style.noteFontSize, 'HorizontalAlignment', 'center');
    text(ax1, zeroPrice(expIndex).RsymMbps - 0.06, 3.78, ...
        sprintf('R_{sym}^{Exp}=%.2f', zeroPrice(expIndex).RsymMbps), ...
        'Color', style.vermillion, 'FontName', style.fontName, ...
        'FontSize', style.noteFontSize, 'HorizontalAlignment', 'right', ...
        'Interpreter', 'tex');
    text(ax1, zeroPrice(he2Index).RsymMbps + 0.06, 3.78, ...
        sprintf('R_{sym}^{HE_2}=%.2f', zeroPrice(he2Index).RsymMbps), ...
        'Color', style.blue, 'FontName', style.fontName, ...
        'FontSize', style.noteFontSize, 'HorizontalAlignment', 'left', ...
        'Interpreter', 'tex');
    text(ax1, equalAoI(expIndex).R_ZW_equal_AoI_Mbps + 0.08, ...
        equalAoI(expIndex).zeroWaitAoI_ms + 0.07, ...
        sprintf('+%.2f', equalAoI(expIndex).R_ZW_equal_AoI_Mbps), ...
        'Color', style.vermillion, 'FontName', style.fontName, ...
        'FontSize', style.noteFontSize);
    text(ax1, equalAoI(he2Index).R_ZW_equal_AoI_Mbps + 0.08, ...
        equalAoI(he2Index).zeroWaitAoI_ms + 0.07, ...
        sprintf('+%.2f', equalAoI(he2Index).R_ZW_equal_AoI_Mbps), ...
        'Color', style.blue, 'FontName', style.fontName, ...
        'FontSize', style.noteFontSize);

    xlim(ax1, [0, 8.55]);
    ylim(ax1, yLimits);
    xticks(ax1, 0:2:8);
    xlabel(ax1, 'Source-B throughput requirement, R_{min} (Mbps)', ...
        'FontName', style.fontName, 'FontSize', style.labelFontSize, ...
        'Interpreter', 'tex');
    ylabel(ax1, 'Average AoI, \Delta_A (ms)', ...
        'FontName', style.fontName, 'FontSize', style.labelFontSize, ...
        'Interpreter', 'tex');
    text(ax1, 0.75, 0.97, '(a)', 'Units', 'normalized', ...
        'FontName', style.fontName, 'FontSize', style.panelFontSize, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top');

    plot_residuals(ax2, expSummary, -0.035, 's', ...
        style.vermillion, cfg);
    plot_residuals(ax2, he2Summary, 0.035, 'o', style.blue, cfg);
    plot(ax2, [0, 8.3], [0, 0], '-', 'Color', style.midGray, ...
        'LineWidth', 0.65, 'HandleVisibility', 'off');
    allSummary = [expSummary; he2Summary];
    signedPct = 100 * (allSummary.simulation_AoI_ms ...
        - allSummary.theory_AoI_ms) ./ allSummary.theory_AoI_ms;
    ciPct = 100 * allSummary.simulation_AoI_CI95_ms ...
        ./ allSummary.theory_AoI_ms;
    residualLimit = max(0.4, 1.15 * max(abs([signedPct - ciPct; ...
        signedPct + ciPct])));
    residualLimit = ceil(10 * residualLimit) / 10;
    xlim(ax2, [0, 8.3]);
    ylim(ax2, [-residualLimit, residualLimit]);
    xticks(ax2, 0:2:8);
    xlabel(ax2, 'R_{min} (Mbps)', 'FontName', style.fontName, ...
        'FontSize', style.labelFontSize, 'Interpreter', 'tex');
    ylabel(ax2, 'Relative AoI error (%)', 'FontName', style.fontName, ...
        'FontSize', style.labelFontSize);
    text(ax2, 0.025, 0.97, '(b)', 'Units', 'normalized', ...
        'FontName', style.fontName, 'FontSize', style.panelFontSize, ...
        'FontWeight', 'bold', 'VerticalAlignment', 'top');

    lgd = legend(ax1, [expTheoryHandle, he2TheoryHandle, fixedHandle, ...
        expSimulationHandle, he2SimulationHandle, zeroWaitHandle], ...
        {'Exp theory', 'HE_2 theory', 'HE_2 fixed N=1', ...
        'Exp simulation', 'HE_2 simulation', 'HE_2 zero-wait N=0'}, ...
        'NumColumns', 3, 'Box', 'on', 'Color', 'w', ...
        'EdgeColor', style.charcoal, 'FontName', style.fontName, ...
        'FontSize', style.legendFontSize, 'Interpreter', 'tex');
    lgd.Units = 'normalized';
    lgd.Position = [0.17, 0.825, 0.67, 0.145];

    artifacts = struct();
    artifacts.pdf = fullfile(cfg.figureDir, 'idle_space_main_result.pdf');
    artifacts.png = fullfile(cfg.figureDir, 'idle_space_main_result.png');
    artifacts.fig = fullfile(cfg.figureDir, 'idle_space_main_result.fig');
    set(fig, 'PaperUnits', 'inches', 'PaperPositionMode', 'manual', ...
        'PaperSize', [7.15, 3.35], 'PaperPosition', [0, 0, 7.15, 3.35]);
    print(fig, artifacts.pdf, '-dpdf', '-vector');
    print(fig, artifacts.png, '-dpng', sprintf('-r%d', cfg.pngResolution));

    % Save the editable FIG as visible so double-clicking it opens normally.
    set(fig, 'Visible', 'on');
    drawnow;
    savefig(fig, artifacts.fig);
    set(fig, 'Visible', 'off');
    close(fig);
end

function selected = select_checkpoints(summary, targets, cfg)
    indices = zeros(numel(targets), 1);
    for i = 1:numel(targets)
        [distance, indices(i)] = min(abs(summary.R_min_Mbps - targets(i)));
        if distance > cfg.equalAoIRateToleranceMbps
            error('make_main_figure:MissingCheckpoint', ...
                'A required simulation checkpoint is missing.');
        end
    end
    selected = sortrows(summary(indices, :), 'R_min_Mbps');
end

function plot_residuals(ax, summary, xOffset, marker, color, cfg)
    signedPct = 100 * (summary.simulation_AoI_ms ...
        - summary.theory_AoI_ms) ./ summary.theory_AoI_ms;
    ciPct = 100 * summary.simulation_AoI_CI95_ms ...
        ./ summary.theory_AoI_ms;
    errorbar(ax, summary.R_min_Mbps + xOffset, signedPct, ciPct, ...
        'LineStyle', 'none', 'Color', lighten(color, 0.32), ...
        'Marker', marker, 'MarkerFaceColor', color, ...
        'MarkerEdgeColor', color, 'MarkerSize', 5.0, ...
        'LineWidth', 0.8, 'CapSize', 4, 'HandleVisibility', 'off');
    if strcmp(cfg.mode, 'paper') ...
            && any(abs(signedPct) + ciPct > 0.4 + 1e-12)
        error('make_main_figure:ResidualRange', ...
            'A paper-mode confidence interval exceeds +/-0.4 percent.');
    end
end

function style = figure_style()
    style = struct();
    available = listfonts();
    candidates = {'Times New Roman', 'Times', 'Helvetica'};
    style.fontName = candidates{end};
    for i = 1:numel(candidates)
        if any(strcmpi(available, candidates{i}))
            style.fontName = candidates{i};
            break;
        end
    end
    style.axisFontSize = 8.0;
    style.labelFontSize = 9.0;
    style.noteFontSize = 7.5;
    style.legendFontSize = 7.4;
    style.panelFontSize = 9.0;
    style.vermillion = [213, 94, 0] / 255;
    style.blue = [0, 114, 178] / 255;
    style.purple = [170, 80, 230] / 255;
    style.charcoal = [70, 70, 70] / 255;
    style.midGray = [150, 150, 150] / 255;
end

function apply_axes_style(ax, style)
    set(ax, 'FontName', style.fontName, 'FontSize', style.axisFontSize, ...
        'LineWidth', 0.65, 'TickDir', 'out', 'Layer', 'top', ...
        'Box', 'on', 'Color', 'w', 'XColor', style.charcoal, ...
        'YColor', style.charcoal);
    grid(ax, 'on');
    ax.GridColor = [0.87, 0.87, 0.87];
    ax.GridAlpha = 0.65;
end

function colorOut = lighten(colorIn, fraction)
    colorOut = colorIn + fraction * (1 - colorIn);
end

function write_validation_report(path, keyResults, summary, cfg)
    fid = fopen(path, 'w');
    if fid < 0
        error('write_validation_report:Open', ...
            'Could not open the validation report.');
    end
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid, 'Idle Space main-result validation report\n');
    fprintf(fid, 'Mode: %s\n', upper(cfg.mode));
    fprintf(fid, 'MATLAB seed: %d\n', cfg.seed);
    fprintf(fid, 'Simulation: %d replications x %d cycles/checkpoint\n', ...
        cfg.numReplications, cfg.numCycles);
    fprintf(fid, 'muY = %.6f ms; muX = %.6f ms; L = %.0f bits\n', ...
        cfg.muY, cfg.muX, cfg.L);
    fprintf(fid, 'Physical payload ceiling = %.12f Mbps\n', ...
        cfg.RceilMbps);
    fprintf(fid, 'Scope: cycle-start commitment class; zero-wait means N == 0\n');

    for i = 1:height(keyResults)
        fprintf(fid, '\nDistribution: %s\n', ...
            char(keyResults.distribution(i)));
        fprintf(fid, 'Update variance = %.12f ms^2; cY^2 = %.12f\n', ...
            keyResults.update_variance_ms2(i), keyResults.update_scv(i));
        fprintf(fid, 'Unconstrained AoI = %.12f ms\n', ...
            keyResults.unconstrained_AoI_ms(i));
        fprintf(fid, 'R_sym = %.12f Mbps\n', keyResults.R_sym_Mbps(i));
        fprintf(fid, 'Zero-wait AoI = %.12f ms\n', ...
            keyResults.zero_wait_AoI_ms(i));
        fprintf(fid, 'R_ZW = %.12f Mbps\n', keyResults.R_ZW_Mbps(i));
        fprintf(fid, 'R_ZW / physical ceiling = %.12f\n', ...
            keyResults.R_ZW_over_ceiling(i));
        fprintf(fid, 'Max absolute relative simulation error = %.8f percent\n', ...
            keyResults.max_abs_relative_AoI_error_percent(i));
        fprintf(fid, 'R_ZW zero-wait target within 95%% CI = %d\n', ...
            keyResults.R_ZW_within_95pct_CI(i));
    end
    fprintf(fid, '\nAll stored simulation checkpoints: %d\n', height(summary));
    fprintf(fid, 'Acceptance threshold = %.4f percent\n', ...
        100 * cfg.maxAcceptedRelativeAoIError);
    fprintf(fid, 'STATUS: PASS\n');
end

function ensure_directory(path)
    if ~isfolder(path)
        [ok, message] = mkdir(path);
        if ~ok
            error('reproduce_idle_space:Directory', ...
                'Could not create %s: %s', path, message);
        end
    end
end

%% Distribution helpers

function F = exponential_cdf(d, mu)
    F = zeros(size(d));
    keep = d >= 0;
    F(keep) = -expm1(-d(keep) ./ mu);
end

function H = exponential_truncated_first_moment(d, mu)
    H = zeros(size(d));
    keep = d >= 0;
    z = d(keep);
    H(keep) = mu - (z + mu) .* exp(-z ./ mu);
end

function F = mixture_exponential_cdf(d, weights, rates)
    F = zeros(size(d));
    keep = d >= 0;
    z = d(keep);
    survival = zeros(size(z));
    for i = 1:numel(weights)
        survival = survival + weights(i) * exp(-rates(i) * z);
    end
    F(keep) = 1 - survival;
end

function H = mixture_exponential_truncated_first_moment(d, weights, rates)
    H = zeros(size(d));
    keep = d >= 0;
    z = d(keep);
    value = zeros(size(z));
    for i = 1:numel(weights)
        r = rates(i);
        value = value + weights(i) ...
            * (1 / r - (z + 1 / r) .* exp(-r * z));
    end
    H(keep) = value;
end

function y = sample_exponential(stream, sz, mu)
    u = max(rand(stream, sz), realmin('double'));
    y = -mu * log(u);
end

function y = sample_mixture_exponential(stream, sz, weights, rates)
    component = 1 + (rand(stream, sz) > weights(1));
    u = max(rand(stream, sz), realmin('double'));
    y = zeros(sz);
    y(component == 1) = -log(u(component == 1)) / rates(1);
    y(component == 2) = -log(u(component == 2)) / rates(2);
end

function tcrit = t_critical_95(nRep)
    degreesFreedom = nRep - 1;
    table95 = [12.706205, 4.302653, 3.182446, 2.776445, 2.570582, ...
        2.446912, 2.364624, 2.306004, 2.262157, 2.228139, 2.200985, ...
        2.178813, 2.160369, 2.144787, 2.131450, 2.119905, 2.109816, ...
        2.100922, 2.093024, 2.085963, 2.079614, 2.073873, 2.068658, ...
        2.063899, 2.059539, 2.055529, 2.051831, 2.048407, 2.045230, ...
        2.042272];
    if exist('tinv', 'file') == 2
        try
            tcrit = tinv(0.975, degreesFreedom);
            return;
        catch
        end
    end
    if degreesFreedom <= numel(table95)
        tcrit = table95(degreesFreedom);
    else
        tcrit = 1.959964;
    end
end
