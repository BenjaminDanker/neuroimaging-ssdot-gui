% CHECKSRCARIRLS Equivalence of the app's noise models "arscale" (G1) and "arirls" (G) with the research
% implementation (arIrls in research/benchmark of the research/g-arirls worktree, Addenda 18 and 20).
% Problems are built as research/benchmark/checkArIrls.m builds them (benchmark inputs from bench.mat). The
% research fits solve with benchMethod("blockscale"); the app fits use penaltyScaling "block" and reconstructImage.
% Coefficients and vertex maps are compared relative to each fit's largest absolute value; target 1e-9.
% Usage (one thread): checkSrcArIrls(researchBenchmarkFolder, benchmarkResultsRoot)
function checkSrcArIrls(researchFolder, resultsRoot)
    if nargin < 1 || isempty(researchFolder)
        researchFolder = fullfile(getenv('HOME'), 'ssdot', 'worktrees', 'g', 'research', 'benchmark');
    end
    if nargin < 2 || isempty(resultsRoot)
        resultsRoot = fullfile(getenv('HOME'), 'repos', 'neuroimaging-ssdot-gui', 'results', 'experiments');
    end
    repoRoot = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(repoRoot, 'src'));
    ssdot.app.initializeEnvironment(repoRoot);
    addpath(researchFolder);
    bench = load(fullfile(resultsRoot, 'phase9-benchmark-nofilter', 'bench.mat'));
    phase5 = fullfile(resultsRoot, 'phase5-public-gao-20261110');
    geometry = load(fullfile(phase5, 'model', 'geometry.mat'));
    nominal = load(fullfile(phase5, 'model', 'nominal', 'forward-model.mat'));
    config = bench.cfg;
    unitResponses = bench.unit;

    % Each problem: background index, planted amplitude case (HbO, HbR scale), level index, location, model.
    problems = {find(string({bench.backgrounds.subject}) == "sub-170", 1), 4, 3, 1, 1; ...
                find(string({bench.backgrounds.subject}) == "sub-170", 1), 2, 2, 2, 1; ...
                2, 5, 4, 1, 1};
    amplitudeCases = [1 0; 0 -0.4; 1 -0.25; 1 -0.4; 1 -0.6];
    levels = [1 3 10 30];
    worst = struct('G1', 0, 'G', 0);
    compared = struct('G1', 0, 'G', 0);
    relativeDifference = @(a, b) max(abs(a(:) - b(:)))/max(max(abs(a(:))), max(abs(b(:))));

    for problemIndex = 1:size(problems, 1)
        [backgroundIndex, caseIndex, levelIndex, location, modelIndex] = problems{problemIndex, :};
        recording = bench.taskRecording;
        recording.od = bench.backgrounds(backgroundIndex).od;
        recording.activeMeasurements = {double(bench.backgrounds(backgroundIndex).active)};
        prepared = ssdot.validation.prepareModel(recording, nominal.rawModel, geometry.atlas, config, ...
            @(~,~,~)[], []);
        factors = ssdot.recon.factorDesign(prepared.model, 'cpu');
        amplitude = amplitudeCases(caseIndex, :)*levels(levelIndex);
        generated = recording;
        generated.od = recording.od + amplitude(1)*unitResponses{location, modelIndex, 1} ...
            + amplitude(2)*unitResponses{location, modelIndex, 2};
        observations = ssdot.recon.buildObservations(generated, prepared.sensitivity, prepared.probe, ...
            prepared.model.temporalBasis, config);
        system = ssdot.recon.compressDesign(factors, observations, config);
        fprintf('problem %d: %s, HbO %g HbR %g, location %d\n', problemIndex, ...
            char(bench.backgrounds(backgroundIndex).subject), amplitude(1), amplitude(2), location);

        srcConfig = config;
        srcConfig.penaltyScaling = "block";
        for noiseModel = ["arscale", "arirls"]
            label = ["G1", "G"]; label = label(noiseModel == ["arscale", "arirls"]);
            researchMethod = ["blockscale_arscale", "blockscale_arirls"];
            researchMethod = researchMethod(noiseModel == ["arscale", "arirls"]);
            tic;
            [coefficientsResearch, infoResearch] = arIrls(researchMethod, system, factors, config, observations, ...
                struct());
            timeResearch = toc;
            srcConfig.noiseModel = noiseModel;
            tic;
            result = ssdot.recon.reconstructImage(prepared.model, observations, srcConfig);
            timeSrc = toc;
            diagnostics = result.solverDiagnostics;

            % The app caps AR poles at radius 0.999; the benchmark code that produced the adopted results did not.
            % A capped filter changes the whitening, so differences on such a problem are not an implementation
            % mismatch.
            if diagnostics.arCappedFilters > 0
                fprintf(['  %-2s %d AR filter(s) capped in the app: filters differ from the benchmark code; ' ...
                    'not compared\n'], label, diagnostics.arCappedFilters);
                continue
            end
            imageColumns = factors.imageColumns;
            coefficientsSrc = result.coefficients(:);
            coefficientsResearchSrcLayout = toSrcLayout(coefficientsResearch, factors, observations);
            [hboResearch, hbrResearch] = coefficientMaps(prepared.model, coefficientsResearch);
            [hboSrc, hbrSrc] = coefficientMaps(prepared.model, coefficientsSrc);
            differences = [relativeDifference(coefficientsSrc(1:imageColumns), ...
                coefficientsResearch(1:imageColumns)), relativeDifference(coefficientsSrc, ...
                coefficientsResearchSrcLayout), ...
                relativeDifference(hboSrc, hboResearch), relativeDifference(hbrSrc, hbrResearch)];
            worst.(label) = max(worst.(label), max(differences));
            compared.(label) = compared.(label) + 1;
            fprintf(['  %-2s image coeff %.2e, all coeff %.2e, HbO map %.2e, HbR map %.2e; ' ...
                'objective rel %.2e; sigma rel %.2e; time research %.1f s, src %.1f s\n'], label, ...
                differences, abs(diagnostics.objective - infoResearch.originalObjective) ...
                /infoResearch.originalObjective, ...
                relativeDifference(diagnostics.channelNoiseScale, infoResearch.sigma), timeResearch, timeSrc);
            if label == "G"
                fprintf(['     iterations %d/%d, zero-weight share %.4f/%.4f, mean weight %.4f/%.4f, fallbacks ' ...
                    'rank %d/%d scale %d/%d condition %d/%d pool %d/%d\n'], diagnostics.reweightIterations, ...
                    infoResearch.iterations, diagnostics.zeroWeightShare, infoResearch.zeroWeightShare, ...
                    diagnostics.meanWeight, infoResearch.meanWeight, diagnostics.rankFallbacks, ...
                    infoResearch.rankFallbacks, diagnostics.scaleFallbacks, infoResearch.scaleFallbacks, ...
                    diagnostics.conditionFallbacks, infoResearch.conditionFallbacks, diagnostics.poolFallbacks, ...
                    infoResearch.poolFallbacks);
            end
            fprintf('     src checks: objective agreement %.2e, compressed normal residual %.2e, original %.2e\n', ...
                diagnostics.objectiveAgreement, diagnostics.whitenedNormalResidual, ...
                diagnostics.originalNormalResidual);
        end
    end

    if compared.G1 == 0 || compared.G == 0
        verdict = "inconclusive (no comparison for a method)";
    else
        verdict = string(max(worst.G1, worst.G) < 1e-9);
    end
    fprintf('worst relative difference over %d G1 and %d G comparisons: G1 %.3e, G %.3e (target 1e-9): %s\n', ...
        compared.G1, compared.G, worst.G1, worst.G, char(verdict));
end

function coefficientsSrc = toSrcLayout(coefficients, factors, observations)
    % The research whitened systems order nuisance coefficients per channel as [short, drift]; the app's order
    % (nuisanceLayout) lists every short coefficient, then every drift coefficient. One short regressor assumed.
    imageColumns = factors.imageColumns;
    nChannels = factors.channels;
    nDrift = size(observations.nuisanceTemporal.drift, 2);
    layout = ssdot.recon.nuisanceLayout(observations.nuisanceTemporal, nChannels);
    assert(size(layout.short{1}, 1) == 1, 'checkSrcArIrls:Layout', 'One short-separation regressor is assumed.');
    nuisancePerChannel = 1 + nDrift;
    coefficientsSrc = zeros(size(coefficients));
    coefficientsSrc(1:imageColumns) = coefficients(1:imageColumns);
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            base = imageColumns + (wavelength - 1)*nChannels*nuisancePerChannel ...
                + (channelIndex - 1)*nuisancePerChannel;
            coefficientsSrc(imageColumns + layout.short{wavelength}(1, channelIndex)) = coefficients(base + 1);
            coefficientsSrc(imageColumns + layout.drift{wavelength}(:, channelIndex)) = ...
                coefficients(base + 1 + (1:nDrift));
        end
    end
end
