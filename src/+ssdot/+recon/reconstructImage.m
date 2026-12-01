function result = reconstructImage(model, observations, config, progress)
    %RECONSTRUCTIMAGE Reconstruct HbO/HbR maps with the exact temporally compressed solver.
    % The result is verified against the uncompressed objective before it is returned. With noiseModel "ar"
    % (method E) a second, whitened solve replaces it, and that solve is verified in its own coordinates.
    % "arscale" (G1) and "arirls" (G) go on from E with channel noise scales and Tukey bisquare time-point weights
    % (arIrls), and are verified against their weighted, scaled whitened objective (verifyWeightedWhitened).
    % A recording with too few samples for the AR fit (arMinimumSamples) uses white noise instead; the diagnostics
    % report the noise model used (noiseModelUsed) and whether it was this fallback (noiseModelShortFallback).
    if nargin < 4 || isempty(progress)
        progress = @(varargin) [];
    end
    config.device = ssdot.recon.resolveDevice(config.device);
    assert(isfield(observations, 'nuisanceTemporal'), 'SSDOT:Observations', ...
        'Observations must come from buildObservations (they carry the nuisance temporal factors).');

    [b, normalVector, normalMatrix, diagnostics, times] = solveCompressedBackend(model, observations, config, progress);

    phase = tic;
    concentrations = ssdot.recon.reconstructConcentrations(model.spatialBasis, ...
        model.temporalBasis, b, 1, false, config.device);
    concentrations = ssdot.recon.applyOutputScaling(concentrations, model, config);
    projection = struct("T", model.temporalBasis, "M", model.masks, "Conc", concentrations);
    mapTimePoint = "hboPeak";
    if isfield(config, 'mapTimePoint')
        mapTimePoint = config.mapTimePoint;
    end
    [hbo, hbr] = ssdot.recon.projectToVertices(projection, model.vertexCount, mapTimePoint);
    times.recoveryAndProjection = toc(phase);

    diagnostics.timings = times;
    result = struct("hbo", hbo, "hbr", hbr, "coefficients", b, ...
        "normalVector", normalVector, "normalMatrix", normalMatrix, ...
        "concentrations", concentrations, "solverDiagnostics", diagnostics);
end

function [b, normalVector, normalMatrix, diagnostics, times] = solveCompressedBackend(model, observations, ...
        config, progress)
    requestedNoiseModel = noiseModelOf(config);

    phase = tic;
    factors = ssdot.recon.factorDesign(model, config.device, progress);
    times.opticalFactors = toc(phase);

    % A recording too short for the AR fit uses white noise, like the solver does without an AR model.
    noiseModel = requestedNoiseModel;
    if noiseModel ~= "white" && factors.timeCount < ssdot.recon.arMinimumSamples()
        noiseModel = "white";
    end
    usesAr = noiseModel ~= "white";

    phase = tic;
    system = ssdot.recon.compressDesign(factors, observations, config, progress);
    times.compression = toc(phase);

    phase = tic;
    [b, normalVector, normalMatrix, diagnostics] = ssdot.recon.solveCompressed(system, config, progress);
    times.inverse = toc(phase);

    phase = tic;
    if usesAr
        % Method E: the first pass's residual gives per-channel AR filters; the whitened system is solved again.
        pass1Objective = diagnostics.objective;
        % The first pass's compressed design is no longer needed; release it before the whitened one is built.
        system = [];
        [system, filters, arInfo] = whitenedSystem(factors, observations, config, b);
        [b, normalVector, normalMatrix, diagnostics] = ssdot.recon.solveCompressed(system, config, progress);
        diagnostics.pass1Objective = pass1Objective;
        diagnostics.arOrders = arInfo.orders;
        diagnostics.arOrderMedian = arInfo.arOrderMedian;
        diagnostics.arOrderMax = arInfo.arOrderMax;
        diagnostics.arCappedFilters = arInfo.cappedFilters; % filters whose poles were moved to radius 0.999
        times.arPrewhitening = toc(phase);

        phase = tic;
        if noiseModel == "ar"
            diagnostics = verifyWhitenedSystem(factors, observations, system, filters, b, diagnostics);
        else
            % Methods G1 and G: channel scales, and for G the reweighting, on top of E's filters and fit.
            diagnostics.eObjective = diagnostics.objective;
            arDiagnostics = diagnostics;
            system = [];
            fit = ssdot.recon.arIrls(noiseModel, factors, observations, config, filters, b, progress);
            b = fit.b;
            normalVector = fit.normalVector;
            normalMatrix = fit.normalMatrix;

            % The final fit reports its own solve; keep E's statistics next to it.
            for fieldName = ["pass1Objective", "arOrders", "arOrderMedian", "arOrderMax", "arCappedFilters", ...
                    "eObjective"]
                fit.diagnostics.(fieldName) = arDiagnostics.(fieldName);
            end
            times.arPrewhitening = times.arPrewhitening + toc(phase);

            phase = tic;
            diagnostics = ssdot.recon.verifyWeightedWhitened(factors, observations, fit, filters);
        end
    else
        diagnostics = verifyOriginalSpace(factors, observations, system, b, normalVector, diagnostics, config, ...
            progress);
    end
    diagnostics.noiseModelRequested = char(requestedNoiseModel);
    diagnostics.noiseModelUsed = char(noiseModel);
    diagnostics.noiseModelShortFallback = noiseModel ~= requestedNoiseModel;
    times.accuracyCheck = toc(phase);
end

function noiseModel = noiseModelOf(config)
    % noiseModel is "white" (the paper, default), "ar" (E), "arscale" (G1) or "arirls" (G); missing means "white".
    noiseModel = "white";
    if isfield(config, 'noiseModel')
        noiseModel = string(config.noiseModel);
        assert(isscalar(noiseModel) && any(noiseModel == ["white", "ar", "arscale", "arirls"]), 'SSDOT:NoiseModel', ...
            'Choose white (paper), ar, arscale or arirls (AR prewhitening) for the noise model.');
    end
    if noiseModel ~= "white"
        assert(config.regularization == 1, 'SSDOT:NoiseModel', ...
            ['AR prewhitening needs standard regularization (1). Noise weighted (2) and truncated SVD (3) ' ...
            'have no per-channel form here.']);
    end
end

function [system, filters, info] = whitenedSystem(factors, observations, config, firstPassCoefficients)
    % Filters from the first pass's residual (its coefficients are a row vector), then the exact compressed
    % whitened system.
    [filters, info] = ssdot.recon.arWhiten(factors, observations, firstPassCoefficients(:));
    system = ssdot.recon.compressWhitened(factors, observations, config, filters);
end

function diagnostics = verifyWhitenedSystem(factors, observations, system, filters, solution, diagnostics)
    % Independent check of the whitened solve. The uncompressed design is filtered channel by channel with the
    % same filters, the startup samples are dropped, and the penalized objective of that residual must agree
    % with the compressed objective within the usual roundoff bound. The penalized normal equations of the
    % compressed system must also hold.
    diagnostics.whitenedNormalResidual = diagnostics.relativeNormalResidual;
    assert(diagnostics.whitenedNormalResidual < 1e-8, 'SSDOT:InverseAccuracy', ...
        'Whitened normal residual %.3g exceeds 1e-8. No result was published.', diagnostics.whitenedNormalResidual);

    coefficients = solution(:);
    prediction = ssdot.recon.applyFactorizedDesign(factors, observations, coefficients, false);

    nChannels = factors.channels;
    nTime = factors.timeCount;
    keep = system.startupSamples + 1:nTime;
    residualEnergy = 0;
    responseEnergy = 0;
    predictionEnergy = 0;
    for wavelength = 1:2
        rows = (wavelength - 1)*nChannels*nTime + (1:nChannels*nTime);
        response = reshape(observations.response(rows), nChannels, nTime);
        predicted = reshape(prediction(rows), nChannels, nTime);
        for channelIndex = 1:nChannels
            whitenedResponse = filterSeries(filters{wavelength}{channelIndex}, response(channelIndex, :)', keep);
            whitenedPrediction = filterSeries(filters{wavelength}{channelIndex}, predicted(channelIndex, :)', keep);
            residualEnergy = residualEnergy + sum((whitenedResponse - whitenedPrediction).^2);
            responseEnergy = responseEnergy + sum(whitenedResponse.^2);
            predictionEnergy = predictionEnergy + sum(whitenedPrediction.^2);
        end
    end

    % The same penalties as the solve: one image penalty (or one per image column), then the nuisance penalty.
    imagePenalty = diagnostics.imagePenalty;
    if isscalar(imagePenalty)
        imagePenalty = imagePenalty*ones(factors.imageColumns, 1);
    end
    penalties = [imagePenalty; diagnostics.nuisancePenalty*ones(numel(coefficients) - factors.imageColumns, 1)];
    whitenedObjective = residualEnergy + sum(penalties.*coefficients.^2);

    % Same roundoff bound as the original-space check.
    operationLength = max([factors.timeCount, factors.channels, [factors.parts.kernelCount], ...
        [factors.parts.width]]);
    agreement = ssdot.recon.verifyObjectiveAgreement(whitenedObjective, diagnostics.objective, ...
        sqrt(responseEnergy), sqrt(predictionEnergy), operationLength, system.subspaceResidual);
    diagnostics.originalObjective = whitenedObjective;
    diagnostics.objectiveAgreement = agreement.relativeObjectiveDifference;
    diagnostics.objectiveNormDifference = agreement.normDifference;
    diagnostics.objectiveNormTolerance = agreement.normTolerance;
    diagnostics.objectiveRoundoffNormBound = agreement.roundoffNormBound;
end

function value = filterSeries(whiteningFilter, series, keep)
    % The series filtered with one channel's AR filter, without the startup samples.
    value = filter(whiteningFilter, 1, series);
    value = value(keep);
end

function diagnostics = verifyOriginalSpace(factors, observations, system, b, normalVector, diagnostics, config, ...
        progress)
    % Re-evaluate the compressed solution with the uncompressed design before publishing it.
    progress("Original-space accuracy check", 0, 0);
    prediction = ssdot.recon.applyFactorizedDesign(factors, observations, b(:), false);
    residual = prediction - observations.response;

    % The image penalty is a scalar, or one value per image column for block scaling.
    imagePenalty = diagnostics.imagePenalty;
    if isscalar(imagePenalty)
        imagePenalty = imagePenalty*ones(factors.imageColumns, 1);
    end
    nuisanceColumns = numel(b) - factors.imageColumns;
    penalties = [imagePenalty; diagnostics.nuisancePenalty*ones(nuisanceColumns, 1)];

    if config.regularization == 3
        % Truncated SVD does not solve the penalized normal equations; only its objective is compared.
        penalties(:) = 0;
    else
        objectiveGradient = ssdot.recon.applyFactorizedDesign(factors, observations, ...
            system.precisionWeights.*residual, true) + penalties.*b(:);
        diagnostics.originalNormalResidual = norm(objectiveGradient)/max(norm(normalVector), realmin);
        assert(diagnostics.originalNormalResidual < 1e-8, 'SSDOT:InverseAccuracy', ...
            'Original-space normal residual %.3g exceeds 1e-8. No result was published.', ...
            diagnostics.originalNormalResidual);
    end
    diagnostics.originalObjective = sum(system.precisionWeights.*residual.^2) + sum(penalties.*b(:).^2);

    weights = sqrt(system.precisionWeights);
    responseNorm = norm(weights.*observations.response);
    predictionNorm = norm(weights.*prediction);
    operationLength = max([factors.timeCount, factors.channels, [factors.parts.kernelCount], ...
        [factors.parts.width]]);
    agreement = ssdot.recon.verifyObjectiveAgreement(diagnostics.originalObjective, diagnostics.objective, ...
        responseNorm, predictionNorm, operationLength, system.subspaceResidual);
    diagnostics.objectiveAgreement = agreement.relativeObjectiveDifference;
    diagnostics.objectiveNormDifference = agreement.normDifference;
    diagnostics.objectiveNormTolerance = agreement.normTolerance;
    diagnostics.objectiveRoundoffNormBound = agreement.roundoffNormBound;
end
