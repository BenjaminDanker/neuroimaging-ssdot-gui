function tests = testCompression()
    tests = functiontests(localfunctions);
end

function setupOnce(~)
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'src'));
    ssdot.app.initializeEnvironment();
end

function testOperatorAndWeightedCompressionMatchPhysicalModel(t)
    [model, observations, config] = fixture();
    config.regularization = 2;
    factors = ssdot.recon.factorDesign(model, 'cpu');
    compressed = ssdot.recon.compressDesign(factors, observations, config);

    H = [expandedDesign(model) full(observations.shortRegressors) full(observations.driftRegressors)];

    rng(14);
    x = randn(size(H, 2), 1);
    z = randn(size(H, 1), 1);

    verifyEqual(t, ssdot.recon.applyFactorizedDesign(factors, observations, x, false), H * x, 'AbsTol', 1e-12);
    verifyEqual(t, ssdot.recon.applyFactorizedDesign(factors, observations, z, true), H' * z, 'AbsTol', 1e-12);

    R = ssdot.recon.measurementPrecision(observations.od.w1, observations.od.w2, config);
    C = [compressed.image compressed.nuisance];
    verifyLessThan(t, norm(C' * C - H' * R * H, 'fro') / norm(H' * R * H, 'fro'), 1e-12);
    verifyLessThan(t, norm(C' * compressed.response - H' * R * observations.response) ...
        / norm(H' * R * observations.response), 1e-12);
    verifyLessThan(t, compressed.subspaceResidual, 1e-12);
end

function testAllInverseObjectivesMatchReference(t)
    [model, observations, config] = fixture();
    % CPU only: GPU start-up costs seconds; the GPU path is checked with Log > Check GPU in the app.
    config.device = "cpu";

    for mode = [1 2 3]
        for beta = [0 0.03]
            config.regularization = mode;
            config.beta = beta;
            optimized = ssdot.recon.reconstructImage(model, observations, config);
            verifyEqual(t, optimized.coefficients, referenceCoefficients(model, observations, config), ...
                'AbsTol', 1e-10, 'RelTol', 1e-9);
            verifyEqual(t, optimized.solverDiagnostics.device, "cpu");
            verifyLessThan(t, optimized.solverDiagnostics.objectiveAgreement, 1e-12);
        end
    end
end

function testLegacySinglePenaltyAndZeroAlpha(t)
    [model, observations, config] = fixture();
    for variant = 1:2
        if variant == 1
            config = rmfield(config, 'beta');
        else
            config.alpha = 0;
            config.beta = 0;
        end

        optimized = ssdot.recon.reconstructImage(model, observations, config);
        verifyEqual(t, optimized.coefficients, referenceCoefficients(model, observations, config), ...
            'AbsTol', 1e-9, 'RelTol', 1e-8);
    end
end

function testPenaltyScalingImageIsUnchanged(t)
    [model, observations, config] = fixture();
    for mode = [1 2]
        config.regularization = mode;
        explicit = config;
        explicit.penaltyScaling = 'image';
        withField = ssdot.recon.reconstructImage(model, observations, explicit);
        withoutField = ssdot.recon.reconstructImage(model, observations, rmfield(config, 'penaltyScaling'));
        verifyEqual(t, withField.coefficients, withoutField.coefficients);
        verifyEqual(t, withField.hbo, withoutField.hbo);
        verifyEqual(t, withField.solverDiagnostics.imagePenalty, withoutField.solverDiagnostics.imagePenalty);
    end
end

function testBlockPenaltyMatchesReferenceSolve(t)
    [model, observations, config] = fixture();
    config.penaltyScaling = "block";
    for mode = [1 2]
        for beta = [0 0.03]
            config.regularization = mode;
            config.beta = beta;
            optimized = ssdot.recon.reconstructImage(model, observations, config);
            reference = referenceCoefficients(model, observations, config);
            difference = norm(optimized.coefficients - reference) / norm(reference);
            verifyLessThan(t, difference, 1e-10, sprintf('mode %d, beta %g', mode, beta));
            verifyLessThan(t, optimized.solverDiagnostics.objectiveAgreement, 1e-12);
            % Brain and scalp image penalties differ, so the two blocks really are penalized separately.
            verifyNotEqual(t, optimized.solverDiagnostics.imagePenalty(1), ...
                optimized.solverDiagnostics.imagePenalty(end));
        end
    end
end

function testBlockPenaltyRejectsTruncatedSvd(t)
    [model, observations, config] = fixture();
    config.penaltyScaling = "block";
    config.regularization = 3;
    verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'SSDOT:PenaltyScaling');
end

function testBlockPenaltyWithSilentTissueKeepsItsCoefficientsZero(t)
    [model, observations, config] = fixture();
    config.penaltyScaling = "block";
    for name = ["w1_HbO", "w2_HbO", "w1_HbR", "w2_HbR"]
        model.forwardMatrix.Amatrix_brain.(name) = zeros(size(model.forwardMatrix.Amatrix_brain.(name)));
    end
    nBrain = size(model.spatialBasis.G_brain, 1) * ...
        (size(model.temporalBasis.T_HbO_brain, 2) + size(model.temporalBasis.T_HbR_brain, 2));
    for beta = [0 0.03]
        config.beta = beta;
        result = ssdot.recon.reconstructImage(model, observations, config);
        verifyTrue(t, all(isfinite(result.coefficients)));
        % Brain columns have no effect on the data, so their penalized minimizer is exactly zero.
        verifyEqual(t, result.coefficients(1:nBrain), zeros(1, nBrain));
        verifyLessThan(t, result.solverDiagnostics.originalNormalResidual, 1e-10);
    end
end

function testNoLargeNormalMatrixIsRequired(t)
    [model, observations, config] = fixture();
    config.normalMatrixLimitBytes = 0;

    result = ssdot.recon.reconstructImage(model, observations, config);
    verifyEmpty(t, result.normalMatrix);
    verifyFalse(t, result.solverDiagnostics.normalMatrixRetained);
    verifyLessThan(t, result.solverDiagnostics.originalNormalResidual, 1e-10);
end

function testInconsistentNuisanceMetadataIsRejected(t)
    [model, observations, config] = fixture();
    observations.nuisanceTemporal.short{1} = flipud(observations.nuisanceTemporal.short{1});

    verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'SSDOT:InverseAccuracy');
end

function testObjectiveAgreementUsesScaleAwareRoundoffAndRejectsCorruption(t)
    for scale = [1e-12 1 1e12]
        check = ssdot.recon.verifyObjectiveAgreement(1e-30 * scale^2, 2e-30 * scale^2, scale, scale, 1000, 1e-15);
        verifyLessThanOrEqual(t, check.normDifference, check.normTolerance);
        verifyError(t, @() ssdot.recon.verifyObjectiveAgreement(1e-8 * scale^2, 1.1e-8 * scale^2, ...
            scale, scale, 1000, 1e-15), 'SSDOT:CompressionAccuracy');
        % A near-zero objective must not conceal a discrepancy of 1e-8 of
        % the data norm, even across very different measurement scales.
        verifyError(t, @() ssdot.recon.verifyObjectiveAgreement(0, 1e-16 * scale^2, scale, scale, 1000, 1e-15), ...
            'SSDOT:CompressionAccuracy');
    end

    check = ssdot.recon.verifyObjectiveAgreement(0, 0, 0, 0, 10, 0);
    verifyEqual(t, check.normDifference, 0);
    verifyEqual(t, check.normTolerance, 0);
    verifyError(t, @() ssdot.recon.verifyObjectiveAgreement(1, NaN, 1, 1, 10, 0), 'MATLAB:expectedFinite');
end

function testCorruptedCompressedOperatorsAreRejected(t)
    [model, observations, config] = fixture();
    factors = ssdot.recon.factorDesign(model, 'cpu');
    original = ssdot.recon.compressDesign(factors, observations, config);

    for variant = 1:3
        altered = original;
        if variant == 1
            altered.image(:, 1) = -altered.image(:, 1);
        elseif variant == 2
            altered.nuisance(:, 1) = altered.nuisance(:, 1) + 0.2 * altered.image(:, 1);
        else
            altered.response(1) = altered.response(1) + 0.2;
        end

        [coefficients, ~, ~, diagnostics] = ssdot.recon.solveCompressed(altered, config);
        prediction = ssdot.recon.applyFactorizedDesign(factors, observations, coefficients(:), false);
        residual = prediction - observations.response;
        penalties = [diagnostics.imagePenalty * ones(factors.imageColumns, 1); ...
            diagnostics.nuisancePenalty * ones(numel(coefficients) - factors.imageColumns, 1)];
        objective = sum(residual.^2) + sum(penalties .* coefficients(:).^2);
        operationLength = max([factors.timeCount, factors.channels, [factors.parts.kernelCount], ...
            [factors.parts.width]]);

        verifyError(t, @() ssdot.recon.verifyObjectiveAgreement(objective, diagnostics.objective, ...
            norm(observations.response), norm(prediction), operationLength, original.subspaceResidual), ...
            'SSDOT:CompressionAccuracy');
    end
end

function testZeroAndNearlyExactObservations(t)
    [model, observations, config] = fixture();
    factors = ssdot.recon.factorDesign(model, 'cpu');

    for scale = [0 1e-12 1 1e12]
        % A nuisance-only observation is exactly representable; no signal or
        % model equations are altered by the objective comparison.
        columnCount = factors.imageColumns + size(observations.shortRegressors, 2) ...
            + size(observations.driftRegressors, 2);
        coefficients = zeros(columnCount, 1);
        coefficients(factors.imageColumns + 1) = scale;
        observations.response = ssdot.recon.applyFactorizedDesign(factors, observations, coefficients, false);
        perWavelength = factors.channels * factors.timeCount;
        observations.od.w1 = reshape(observations.response(1:perWavelength), factors.channels, factors.timeCount);
        observations.od.w2 = reshape(observations.response(perWavelength + 1:end), factors.channels, factors.timeCount);

        result = ssdot.recon.reconstructImage(model, observations, config);
        diagnostics = result.solverDiagnostics;
        verifyLessThanOrEqual(t, diagnostics.objectiveNormDifference, diagnostics.objectiveNormTolerance);
        if scale == 0
            verifyEqual(t, result.hbo, zeros(size(result.hbo)));
            verifyEqual(t, result.hbr, zeros(size(result.hbr)));
        end
    end
end

function testNormalizedProjectionUsesLastWavelengthScalingOnce(t)
    [model, observations, config] = fixture();
    config.spatialRegularization = false;
    original = ssdot.recon.reconstructImage(model, observations, config);

    model.brainScaling = [0.5 2 3 7];
    config.spatialRegularization = true;
    scaled = ssdot.recon.reconstructImage(model, observations, config);

    verifyEqual(t, scaled.coefficients, original.coefficients, 'AbsTol', 1e-10);
    verifyEqual(t, scaled.hbo, original.hbo ./ model.brainScaling(:), 'AbsTol', 1e-12);
    verifyEqual(t, scaled.hbr, original.hbr ./ model.brainScaling(:), 'AbsTol', 1e-12);
    verifyEqual(t, scaled.concentrations.intensity_HbO{1}, ...
        original.concentrations.intensity_HbO{1} ./ model.brainScaling(:), 'AbsTol', 1e-12);

    broken = rmfield(model, 'brainScaling');
    verifyError(t, @() ssdot.recon.reconstructImage(broken, observations, config), 'SSDOT:MissingOutputScaling');
    model.brainScaling(1) = 0;
    verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'MATLAB:expectedPositive');
end

function testWhiteNoiseModelIsTheDefault(t)
    [model, observations, config] = fixture();
    for scaling = ["image", "block"]
        config.penaltyScaling = scaling;
        config.regularization = 1;
        absent = ssdot.recon.reconstructImage(model, observations, rmfield(config, 'noiseModel'));
        config.noiseModel = "white";
        explicit = ssdot.recon.reconstructImage(model, observations, config);
        % Bit-identical: the white path is the paper's solve, with no second pass.
        verifyEqual(t, explicit.coefficients, absent.coefficients);
        verifyEqual(t, explicit.hbo, absent.hbo);
        verifyEqual(t, explicit.hbr, absent.hbr);
        verifyFalse(t, isfield(explicit.solverDiagnostics, 'arOrders'));
    end
end

function testArWithIdentityFiltersMatchesWhiteSystem(t)
    % Filters [1] and no dropped samples make the whitened system the original one, so both solve alike.
    [model, observations, config] = fixture();
    config.regularization = 1;
    config.beta = 0;
    factors = ssdot.recon.factorDesign(model, 'cpu');
    white = ssdot.recon.compressDesign(factors, observations, config);
    identity = {repmat({1}, 1, 3), repmat({1}, 1, 3)};  % filters{wavelength}{channel}, three channels
    whitened = ssdot.recon.compressWhitened(factors, observations, config, identity, 0);
    verifyEqual(t, size(whitened.image, 2), size(white.image, 2));
    verifyEqual(t, whitened.precisionWeights, ones(whitened.originalRows, 1));

    for scaling = ["image", "block"]
        config.penaltyScaling = scaling;
        [expected, ~, ~, expectedDiagnostics] = ssdot.recon.solveCompressed(white, config);
        [actual, ~, ~, actualDiagnostics] = ssdot.recon.solveCompressed(whitened, config);
        % Whole vectors: image and nuisance coefficients share one layout with the white system.
        verifyLessThan(t, norm(actual - expected) / norm(expected), 1e-10);
        verifyLessThan(t, abs(actualDiagnostics.objective - expectedDiagnostics.objective) / ...
            expectedDiagnostics.objective, 1e-10);
    end
end

function testArWithoutShortSeparationRegressors(t)
    % SS_flag 0 in the historical simulation: no short-separation columns at all.
    [model, observations, config] = fixture();
    nTime = size(observations.nuisanceTemporal.drift, 1);
    observations.shortRegressors = sparse(size(observations.shortRegressors, 1), 0);
    observations.nuisanceTemporal.short = {zeros(nTime, 0), zeros(nTime, 0)};
    config.noiseModel = "ar";
    config.regularization = 1;
    result = ssdot.recon.reconstructImage(model, observations, config);

    factors = ssdot.recon.factorDesign(model, 'cpu');
    nDrift = size(observations.nuisanceTemporal.drift, 2);
    verifyEqual(t, numel(result.coefficients), factors.imageColumns + 2*factors.channels*nDrift);
    verifyTrue(t, all(isfinite(result.coefficients)));
    verifyLessThan(t, result.solverDiagnostics.objectiveAgreement, 1e-12);
    verifyTrue(t, all(result.solverDiagnostics.arOrders(:) >= 1));
end

function testArRejectsWhitenedSystemWithoutStandardRegularization(t)
    [model, observations, config] = fixture();
    config.noiseModel = "ar";
    for mode = [2 3]
        config.regularization = mode;
        verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'SSDOT:NoiseModel');
    end
    config.regularization = 1;
    config.noiseModel = "bogus";
    verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'SSDOT:NoiseModel');
end

function testArFilterRecoversAr1Coefficient(t)
    % A known AR(1) series y_t = 0.7 y_{t-1} + e_t: BIC picks order 1 and the fitted coefficient is near 0.7.
    rng(21);
    series = filter(1, [1 -0.7], randn(4000, 1));
    [whiteningFilter, order] = ssdot.recon.arFilter(series, 20);
    verifyEqual(t, order, 1);
    verifyEqual(t, numel(whiteningFilter), 2);
    verifyLessThan(t, abs(whiteningFilter(2) + 0.7), 0.05);
    verifyEqual(t, whiteningFilter(1), 1);
end

function testArFilterKeepsPolesInsideTheUnitCircle(t)
    % A random walk has an AR pole on the unit circle, which would make the filter annihilate drift regressors.
    rng(22);
    randomWalk = cumsum(randn(4000, 1));
    whiteningFilter = ssdot.recon.arFilter(randomWalk, 20);
    verifyLessThanOrEqual(t, max(abs(roots(whiteningFilter))), 0.999 + 1e-9);
    verifyEqual(t, whiteningFilter(1), 1);
    verifyTrue(t, isreal(whiteningFilter));

    stricter = ssdot.recon.arFilter(randomWalk, 20, 0.9);
    verifyLessThanOrEqual(t, max(abs(roots(stricter))), 0.9 + 1e-9);
    for invalidLimit = {1, 1.2, NaN, Inf, -0.1, [0.5 0.6]}
        verifyError(t, @() ssdot.recon.arFilter(randomWalk, 20, invalidLimit{1}), ?MException);
    end
end

function testArPrewhiteningEndToEnd(t)
    [model, observations, config] = fixture();
    config.noiseModel = "ar";
    config.regularization = 1;
    white = ssdot.recon.reconstructImage(model, observations, rmfield(config, 'noiseModel'));
    for scaling = ["image", "block"]
        config.penaltyScaling = scaling;
        result = ssdot.recon.reconstructImage(model, observations, config);
        diagnostics = result.solverDiagnostics;
        verifyTrue(t, all(isfinite(result.coefficients)));
        verifyTrue(t, all(isfinite(result.hbo), 'all') && all(isfinite(result.hbr), 'all'));
        verifyEqual(t, size(diagnostics.arOrders), [2, 3]);
        verifyTrue(t, all(diagnostics.arOrders(:) >= 1 & diagnostics.arOrders(:) <= 20));
        verifyTrue(t, diagnostics.arOrderMax >= diagnostics.arOrderMedian);
        verifyLessThan(t, diagnostics.whitenedNormalResidual, 1e-8);
        verifyLessThan(t, diagnostics.subspaceResidual, 1e-11);
        % The second pass solves a different (whitened) problem, so it must not reproduce the white answer.
        verifyGreaterThan(t, norm(result.coefficients - white.coefficients) / norm(white.coefficients), 1e-6);
    end
end

function testWeightedCompressionWithUnitScalesAndWeightsMatchesWhitened(t)
    [model, observations, config] = fixture();
    config.regularization = 1;
    factors = ssdot.recon.factorDesign(model, 'cpu');
    filters = {{[1; -0.5], [1; -0.3; 0.1], 1}, {[1; 0.2], 1, [1; -0.4]}};
    expected = ssdot.recon.compressWhitened(factors, observations, config, filters, 4);
    kept = factors.timeCount - 4;
    unitScale = {ones(1, 3), ones(1, 3)};
    unitWeights = {repmat({ones(kept, 1)}, 1, 3), repmat({ones(kept, 1)}, 1, 3)};
    for weights = {{}, unitWeights}
        actual = ssdot.recon.compressWhitenedWeighted(factors, observations, config, filters, unitScale, ...
            weights{1}, 4);
        verifyEqual(t, fieldnames(actual), fieldnames(expected));
        for name = ["image", "nuisance", "response"]
            difference = norm(actual.(name)(:) - expected.(name)(:));
            verifyLessThan(t, difference/max(norm(expected.(name)(:)), realmin), 1e-12);
        end
        verifyEqual(t, actual.orthogonalResidualEnergy, expected.orthogonalResidualEnergy, 'RelTol', 1e-10, ...
            'AbsTol', 1e-14);
        verifyEqual(t, actual.originalRows, expected.originalRows);
    end
end

function testWeightedCompressionMatchesExplicitWeightedWhitenedDesign(t)
    % The compressed Gram matrix and normal vector equal those of the filtered, weighted, scaled full design.
    [model, observations, config] = fixture();
    config.regularization = 1;
    factors = ssdot.recon.factorDesign(model, 'cpu');
    nChannels = factors.channels;
    nTime = factors.timeCount;
    startupSamples = 6;
    keep = startupSamples + 1:nTime;
    filters = {{[1; -0.5], [1; -0.3; 0.1], 1}, {[1; 0.2], 1, [1; -0.4]}};
    rng(31);
    scale = {0.5 + rand(1, nChannels), 0.5 + rand(1, nChannels)};
    weights = {cell(1, nChannels), cell(1, nChannels)};
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            weights{wavelength}{channelIndex} = rand(numel(keep), 1);
        end
    end
    weights{1}{2}(3:5) = 0;  % zero weights are allowed
    system = ssdot.recon.compressWhitenedWeighted(factors, observations, config, filters, scale, weights, ...
        startupSamples);

    designMatrix = [expandedDesign(model) full(observations.shortRegressors) full(observations.driftRegressors)];
    response = observations.response(:);
    explicitDesign = [];
    explicitResponse = [];
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            index = (wavelength - 1)*nChannels*nTime + channelIndex + nChannels*((1:nTime) - 1);
            filteredDesign = filter(filters{wavelength}{channelIndex}, 1, designMatrix(index, :));
            filteredResponse = filter(filters{wavelength}{channelIndex}, 1, response(index));
            factor = scale{wavelength}(channelIndex)*sqrt(weights{wavelength}{channelIndex});
            explicitDesign = [explicitDesign; filteredDesign(keep, :).*factor]; %#ok<AGROW>
            explicitResponse = [explicitResponse; filteredResponse(keep).*factor]; %#ok<AGROW>
        end
    end
    compressedDesign = [system.image system.nuisance];
    verifyLessThan(t, norm(compressedDesign'*compressedDesign - explicitDesign'*explicitDesign, 'fro') ...
        / norm(explicitDesign'*explicitDesign, 'fro'), 1e-11);
    verifyLessThan(t, norm(compressedDesign'*system.response - explicitDesign'*explicitResponse) ...
        / norm(explicitDesign'*explicitResponse), 1e-11);
    verifyEqual(t, system.orthogonalResidualEnergy + norm(system.response)^2, norm(explicitResponse)^2, ...
        'RelTol', 1e-11);
    verifyLessThan(t, system.subspaceResidual, 1e-11);
end

function testFixedPenaltiesAreUsedAsGiven(t)
    [model, observations, config] = fixture();
    config.regularization = 1;
    config.penaltyScaling = "block";
    factors = ssdot.recon.factorDesign(model, 'cpu');
    system = ssdot.recon.compressDesign(factors, observations, config);
    [~, ~, ~, first] = ssdot.recon.solveCompressed(system, config);
    other = system;
    other.response = 2*system.response;
    other.image = 3*system.image;
    [~, ~, ~, fresh] = ssdot.recon.solveCompressed(other, config);
    verifyGreaterThan(t, norm(fresh.imagePenalty - first.imagePenalty), 0);
    config.fixedPenalties = struct('image', first.imagePenalty, 'nuisance', first.nuisancePenalty, ...
        'imageScale', first.imageSpectralScale, 'nuisanceScale', first.nuisanceSpectralScale);
    [~, ~, ~, fixed] = ssdot.recon.solveCompressed(other, config);
    verifyEqual(t, fixed.imagePenalty, first.imagePenalty);
    verifyEqual(t, fixed.nuisancePenalty, first.nuisancePenalty);
end

function testArScaleAndArIrlsEndToEnd(t)
    [model, observations, config] = fixture();
    config.regularization = 1;
    for scaling = ["image", "block"]
        config.penaltyScaling = scaling;
        config.noiseModel = "ar";
        ar = ssdot.recon.reconstructImage(model, observations, config);
        for noiseModel = ["arscale", "arirls"]
            config.noiseModel = noiseModel;
            result = ssdot.recon.reconstructImage(model, observations, config);
            diagnostics = result.solverDiagnostics;
            verifyTrue(t, all(isfinite(result.coefficients)));
            verifyTrue(t, all(isfinite(result.hbo), 'all') && all(isfinite(result.hbr), 'all'));
            verifyEqual(t, size(diagnostics.channelNoiseScale), [2, 3]);
            verifyTrue(t, all(diagnostics.channelNoiseScale(:) > 0));
            verifyEqual(t, size(diagnostics.arOrders), [2, 3]);
            verifyLessThan(t, diagnostics.objectiveAgreement, 1e-11);
            verifyLessThan(t, diagnostics.whitenedNormalResidual, 1e-8);
            verifyLessThan(t, diagnostics.originalNormalResidual, 1e-5);
            verifyGreaterThan(t, diagnostics.pass1Objective, 0);
            verifyEqual(t, diagnostics.noiseModel, char(noiseModel));
            verifyEqual(t, diagnostics.noiseModelUsed, char(noiseModel));
            verifyEqual(t, diagnostics.scaleFallbackChannels, 0);
            verifyGreaterThan(t, norm(result.coefficients - ar.coefficients) / norm(ar.coefficients), 1e-6);
            if noiseModel == "arscale"
                verifyEqual(t, diagnostics.reweightIterations, 0);
                verifyTrue(t, isnan(diagnostics.meanWeight));
            else
                verifyEqual(t, diagnostics.reweightIterations, 5);
                verifyTrue(t, diagnostics.meanWeight > 0 && diagnostics.meanWeight <= 1);
                verifyTrue(t, diagnostics.zeroWeightShare >= 0 && diagnostics.zeroWeightShare < 1);
                verifyTrue(t, all([diagnostics.rankFallbacks diagnostics.scaleFallbacks ...
                    diagnostics.conditionFallbacks diagnostics.poolFallbacks] >= 0));
                verifyClass(t, diagnostics.finalPoolFallback, 'logical');
            end
        end
    end
end

function testArIrlsWithoutShortSeparationRegressors(t)
    [model, observations, config] = fixture();
    nTime = size(observations.nuisanceTemporal.drift, 1);
    observations.shortRegressors = sparse(size(observations.shortRegressors, 1), 0);
    observations.nuisanceTemporal.short = {zeros(nTime, 0), zeros(nTime, 0)};
    config.regularization = 1;
    for noiseModel = ["arscale", "arirls"]
        config.noiseModel = noiseModel;
        result = ssdot.recon.reconstructImage(model, observations, config);
        verifyTrue(t, all(isfinite(result.coefficients)));
        verifyLessThan(t, result.solverDiagnostics.objectiveAgreement, 1e-11);
    end
end

function testZeroNoiseLevelChannelsFallBackToOtherScales(t)
    % A channel whose MAD is zero takes the standard deviation of its whitened residual; when that is zero too,
    % the median of the other channels' scales. With identity filters and zero coefficients the whitened
    % residual of a channel is its optical density after the first 20 samples.
    startup = 20;
    flatColumn = 2; % wavelength 1, channel 2: exactly flat
    spikedColumn = 6; % wavelength 2, channel 3: mostly one value with three spikes
    function od = editOd(od)
        od(:, flatColumn) = 0;
        od(:, spikedColumn) = 1;
        od([30 35 40], spikedColumn) = [5 -3 8];
    end
    [model, observations, config] = fixture([], @editOd);
    config.regularization = 1;
    factors = ssdot.recon.factorDesign(model, 'cpu');
    filters = {{1, 1, 1}, {1, 1, 1}};
    coefficients = zeros(size(ssdot.recon.reconstructImage(model, observations, config).coefficients));

    for noiseModel = ["arscale", "arirls"]
        fit = ssdot.recon.arIrls(noiseModel, factors, observations, config, filters, coefficients);
        scale = fit.diagnostics.channelNoiseScale;
        verifyEqual(t, fit.diagnostics.scaleFallbackChannels, 2);
        verifyTrue(t, all(isfinite(scale(:)) & scale(:) > 0));
        verifyTrue(t, all(isfinite(fit.b)));

        spikedSd = std(observations.od.w2(3, startup + 1:end));
        verifyEqual(t, scale(2, 3), spikedSd);
        others = scale;
        others(1, 2) = NaN;
        verifyEqual(t, scale(1, 2), median(others(~isnan(others))));
    end

    % Channels with a positive MAD are not counted, and nothing is substituted.
    [model, observations, config] = fixture();
    config.regularization = 1;
    config.noiseModel = "arirls";
    result = ssdot.recon.reconstructImage(model, observations, config);
    verifyEqual(t, result.solverDiagnostics.scaleFallbackChannels, 0);
end

function testRecordingTooShortForTheArFitUsesWhiteNoise(t)
    % arFilter needs more than twice the maximum AR order in samples (41); a shorter recording reconstructs with
    % white noise, as the white-noise solver does, and the diagnostics say so.
    minimum = ssdot.recon.arMinimumSamples();
    verifyEqual(t, minimum, 41);
    for noiseModel = ["ar", "arscale", "arirls"]
        [model, observations, config] = fixture(minimum - 1);
        config.regularization = 1;
        white = ssdot.recon.reconstructImage(model, observations, config);
        verifyEqual(t, white.solverDiagnostics.noiseModelUsed, 'white');
        verifyFalse(t, white.solverDiagnostics.noiseModelShortFallback);

        config.noiseModel = noiseModel;
        short = ssdot.recon.reconstructImage(model, observations, config);
        verifyEqual(t, short.solverDiagnostics.noiseModelRequested, char(noiseModel));
        verifyEqual(t, short.solverDiagnostics.noiseModelUsed, 'white');
        verifyTrue(t, short.solverDiagnostics.noiseModelShortFallback);
        verifyFalse(t, isfield(short.solverDiagnostics, 'arOrders'));
        verifyEqual(t, short.coefficients, white.coefficients);
        verifyEqual(t, short.hbo, white.hbo);

        % The shortest recording the AR fit accepts still uses the model.
        [model, observations, config] = fixture(minimum);
        config.regularization = 1;
        config.noiseModel = noiseModel;
        enough = ssdot.recon.reconstructImage(model, observations, config);
        verifyEqual(t, enough.solverDiagnostics.noiseModelUsed, char(noiseModel));
        verifyFalse(t, enough.solverDiagnostics.noiseModelShortFallback);
        verifyEqual(t, size(enough.solverDiagnostics.arOrders), [2, 3]);
    end

    % The unwhitened solver itself still rejects a series that is too short for the AR fit.
    verifyError(t, @() ssdot.recon.arFilter(randn(minimum - 1, 1), 20), 'SSDOT:ArWhiten');
    verifyEqual(t, numel(ssdot.recon.arFilter(randn(minimum, 1), 20)) >= 2, true);
end

function testArScaleAndArIrlsNeedStandardRegularizationAndKnownModel(t)
    [model, observations, config] = fixture();
    for noiseModel = ["arscale", "arirls"]
        config.noiseModel = noiseModel;
        for mode = [2 3]
            config.regularization = mode;
            verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'SSDOT:NoiseModel');
            verifyError(t, @() ssdot.app.validateConfig(config), 'SSDOT:NoiseModel');
        end
        config.regularization = 1;
        ssdot.app.validateConfig(config);
    end
    config.noiseModel = "arirls2";
    verifyError(t, @() ssdot.recon.reconstructImage(model, observations, config), 'SSDOT:NoiseModel');
    verifyError(t, @() ssdot.app.validateConfig(config), 'SSDOT:NoiseModel');
end

function [model, observations, config] = fixture(nSamples, editOd)
    % editOd changes the optical density (time x measurements) before the observations are built.
    if nargin < 1 || isempty(nSamples)
        nSamples = 48;
    end
    if nargin < 2
        editOd = @(od) od;
    end
    rng(8);
    nChannels = 3;
    G = struct('G_brain', rand(2, 4), 'G_scalp', rand(2, 3));
    A = struct('Amatrix_brain', optics(nChannels, 4), 'Amatrix_scalp', optics(nChannels, 3));
    T = ssdot.recon.buildTemporalMatrix(randn(nSamples, 4, 2), randn(10, 2, 2));
    T.time = (1:10)';
    T.conditionNames = {'fixture A', 'fixture B'};
    masks = struct('mask_brain', (1:4)', 'mask_scalp', (1:3)');
    model = struct('forwardMatrix', A, 'spatialBasis', G, 'temporalBasis', T, 'masks', masks, 'vertexCount', 4);

    channels = (1:nChannels)';
    measurementList = [channels channels ones(nChannels, 1) ones(nChannels, 1); ...
        channels channels ones(nChannels, 1) 2 * ones(nChannels, 1)];
    probe = struct('measurementList', measurementList, 'active', ones(2 * nChannels, 1), ...
        'sourcePositions', [zeros(nChannels, 1) channels zeros(nChannels, 1)], ...
        'detectorPositions', [10 * ones(nChannels, 1) channels zeros(nChannels, 1)]);
    recording = struct('time', (1:nSamples)', 'od', editOd(randn(nSamples, 2 * nChannels)), ...
        'activeMeasurements', {{ones(2 * nChannels, 1)}});

    config = ssdot.app.paperConfig();
    config.noiseVariance = (1:2 * nChannels)';
    config.alpha = 0.01;
    config.driftOrder = 2;
    observations = ssdot.recon.buildObservations(recording, struct('channels', channels), probe, T, config);
end

function A = optics(nChannels, nVertices)
    % Random optical sensitivities for both wavelengths and chromophores.
    A = struct('w1_HbO', rand(nChannels, nVertices), 'w2_HbO', rand(nChannels, nVertices), ...
        'w1_HbR', rand(nChannels, nVertices), 'w2_HbR', rand(nChannels, nVertices));
end

function coefficients = referenceCoefficients(model, observations, config)
    % The regularized least-squares solution written out from its definition, on the full design:
    %   minimize (H*x - y)' * R * (H*x - y) + sum(penalty .* x.^2),
    % with penalties alpha (image columns) and beta (nuisance columns) times the largest eigenvalue
    % of the matching block of H'*R*H, or alpha times that of the whole matrix when beta is absent.
    % Truncated SVD (regularization 3) keeps singular values above alpha times the largest one.
    H = [expandedDesign(model) full(observations.shortRegressors) full(observations.driftRegressors)];
    y = observations.response(:);
    nImage = size(H, 2) - size(observations.shortRegressors, 2) - size(observations.driftRegressors, 2);
    % Brain image columns come first: HbO then HbR, each kernels x temporal basis columns.
    nBrain = size(model.spatialBasis.G_brain, 1) * ...
        (size(model.temporalBasis.T_HbO_brain, 2) + size(model.temporalBasis.T_HbR_brain, 2));

    if config.regularization == 3
        [U, S, V] = svd(H, 'econ');
        singular = diag(S);
        keep = singular > config.alpha * max(singular);
        coefficients = (V(:, keep) * ((U(:, keep)' * y) ./ singular(keep)))';
        return
    end

    R = ssdot.recon.measurementPrecision(observations.od.w1, observations.od.w2, config);
    if isempty(R)
        R = speye(numel(y));
    end
    normalMatrix = H' * R * H;
    normalVector = H' * R * y;

    if isfield(config, 'beta')
        image = 1:nImage;
        nuisance = nImage + 1:size(H, 2);
        if isfield(config, 'penaltyScaling') && string(config.penaltyScaling) == "block"
            brain = 1:nBrain;
            scalp = nBrain + 1:nImage;
            imagePenalties = [config.alpha * largestEigenvalue(normalMatrix(brain, brain)) * ones(nBrain, 1); ...
                config.alpha * largestEigenvalue(normalMatrix(scalp, scalp)) * ones(nImage - nBrain, 1)];
        else
            imagePenalties = config.alpha * largestEigenvalue(normalMatrix(image, image)) * ones(nImage, 1);
        end
        penalties = [imagePenalties; ...
            config.beta * largestEigenvalue(normalMatrix(nuisance, nuisance)) * ones(numel(nuisance), 1)];
    else
        penalties = config.alpha * largestEigenvalue(normalMatrix) * ones(size(H, 2), 1);
    end
    coefficients = ((normalMatrix + diag(penalties)) \ normalVector)';
end

function H = expandedDesign(model)
    % The image design matrix written out from the physical model. Each column is the change in every
    % measurement (channel x time, wavelength 1 then 2) caused by one coefficient: a spatial kernel times
    % one column of the temporal design, for one chromophore; brain before scalp, HbO before HbR.
    spatial = model.spatialBasis;
    optical = model.forwardMatrix;
    temporal = model.temporalBasis;
    tissues = {spatial.G_brain, optical.Amatrix_brain, {temporal.T_HbO_brain, temporal.T_HbR_brain}; ...
        spatial.G_scalp, optical.Amatrix_scalp, {temporal.T_HbO_scalp, temporal.T_HbR_scalp}};
    chromophores = ["HbO", "HbR"];

    H = [];
    for tissue = 1:2
        [kernels, sensitivity, designs] = tissues{tissue, :};
        for chromophore = 1:2
            design = designs{chromophore};
            for kernel = 1:size(kernels, 1)
                for basis = 1:size(design, 2)
                    change = zeros(size(sensitivity.w1_HbO, 1), size(design, 1), 2);
                    for wavelength = 1:2
                        name = sprintf('w%d_%s', wavelength, chromophores(chromophore));
                        change(:, :, wavelength) = sensitivity.(name) * kernels(kernel, :)' * design(:, basis)';
                    end
                    H(:, end + 1) = change(:); %#ok<AGROW>
                end
            end
        end
    end
end

function value = largestEigenvalue(M)
    % Largest eigenvalue of the symmetric part of M; 0 for an empty matrix.
    value = 0;
    if ~isempty(M)
        value = max(eig((M + M') / 2));
    end
end
