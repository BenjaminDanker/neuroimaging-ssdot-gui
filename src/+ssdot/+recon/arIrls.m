function fit = arIrls(method, factors, observations, config, filters, coefficientsE, progress)
    %ARIRLS Methods G1 ("arscale") and G ("arirls") on top of the AR-prewhitened fit E.
    % E (the "ar" noise model) has already filtered every channel with its own AR filter and solved the
    % whitened system; coefficientsE is that solution (row or column vector, the layout arWhiten reads).
    %   G1: each channel's whitened residual in E gives a robust noise scale sigma (MAD/0.6745). The whitened
    %       channels are divided by their sigma and the system is solved again with fresh penalties.
    %   G:  G1, then 5 Tukey bisquare reweighting passes (c = 4.685) of single time points. The weights come
    %       from the whitened residual of the previous fit over its own robust SD; the filters, channel scales
    %       and the image and nuisance penalties of G1 are kept.
    % A channel whose robust noise level is zero or not finite takes the standard deviation of its whitened
    % residual, or failing that the median of the other channels' levels (scaleFallbackChannels counts them).
    % Safeguards of G, all counted in the diagnostics:
    %   scaleFallbacks      a channel with zero or nonfinite robust SD keeps unit weights for the pass;
    %   rankFallbacks       a channel whose reweighted nuisance block (rows scaled by sqrt(weight)) has rank
    %                       below its column count keeps unit weights for the pass;
    %   conditionFallbacks  a channel whose reweighted nuisance block fails the solver's own conditioning test
    %                       (rcond(R) > eps*max(size(N)), N the stacked nuisance matrix) keeps unit weights;
    %   poolFallbacks       if the solver still rejects the stacked nuisance matrix (SSDOT:NuisanceRank), the
    %                       whole pass uses unit weights, i.e. G1's system and fit (finalPoolFallback marks a
    %                       fit whose last pass did).
    % The result fit has b (row vector), normalVector, normalMatrix and diagnostics of the final solve, the
    % channel scales and the final row weights (for the independent check in verifyWeightedWhitened), and
    % check.startupSamples and check.subspaceResidual of the final system.
    if nargin < 7 || isempty(progress)
        progress = @(varargin) [];
    end
    method = string(method);
    assert(any(method == ["arscale", "arirls"]), 'SSDOT:ArIrls', 'Unknown AR-IRLS method %s.', method);
    nIterations = 5;
    if method == "arscale"
        nIterations = 0;
    end
    biweightConstant = 4.685;
    startupSamples = 20; % the largest AR order; the filters leave these samples unwhitened
    nChannels = factors.channels;
    nTime = factors.timeCount;
    keep = startupSamples + 1:nTime;
    nKept = numel(keep);
    temporal = nuisanceTemporalOf(observations);
    layout = ssdot.recon.nuisanceLayout(temporal, nChannels);

    % Robust SD per channel and wavelength of E's whitened residual (filtered with E's own filters). A channel
    % whose MAD is zero or not finite (a flat or mostly repeated residual) takes the standard deviation of its
    % whitened residual instead; if that is no usable scale either, the median of the other channels' scales.
    residualE = timeResidual(factors, observations, layout, coefficientsE(:));
    noiseSd = zeros(2, nChannels);
    madUsable = false(2, nChannels);
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            whitened = whitenedResidual(filters{wavelength}{channelIndex}, residualE{wavelength}(:, channelIndex), ...
                keep);
            noiseSd(wavelength, channelIndex) = robustSd(whitened);
            madUsable(wavelength, channelIndex) = isUsableScale(noiseSd(wavelength, channelIndex));
            if ~madUsable(wavelength, channelIndex)
                noiseSd(wavelength, channelIndex) = std(whitened);
            end
        end
    end
    scaleFallbackChannels = nnz(~madUsable);
    usable = isUsableScale(noiseSd);
    if any(usable(:)) && ~all(usable(:))
        noiseSd(~usable) = median(noiseSd(usable));
    end
    assert(all(isUsableScale(noiseSd(:))), 'SSDOT:ArIrls', 'Non-positive channel noise estimate.');
    channelScale = {1./noiseSd(1, :), 1./noiseSd(2, :)};

    % G1: the whitened, channel-scaled system with fresh penalties.
    progress("Scaled whitened system", 0, 0);
    system = ssdot.recon.compressWhitenedWeighted(factors, observations, config, filters, channelScale, {}, ...
        startupSamples);
    [coefficients, normalVector, normalMatrix, diagnostics] = ssdot.recon.solveCompressed(system, config, progress);
    scaledFit = struct('b', coefficients, 'normalVector', normalVector, 'normalMatrix', {normalMatrix}, ...
        'diagnostics', diagnostics, ...
        'check', struct('startupSamples', system.startupSamples, 'subspaceResidual', system.subspaceResidual));
    check = scaledFit.check;
    system = [];

    % The penalties of G1 stay fixed through the reweighting passes.
    fixedConfig = config;
    fixedConfig.fixedPenalties = struct('image', diagnostics.imagePenalty, 'nuisance', diagnostics.nuisancePenalty, ...
        'imageScale', diagnostics.imageSpectralScale, 'nuisanceScale', diagnostics.nuisanceSpectralScale);

    % Filtered nuisance columns (short + drift) per channel, unweighted, for the rank guard.
    nuisanceFiltered = cell(1, 2);
    for wavelength = 1:2
        nuisanceFiltered{wavelength} = cell(1, nChannels);
        for channelIndex = 1:nChannels
            filtered = filter(filters{wavelength}{channelIndex}, 1, [temporal.short{wavelength}, temporal.drift]);
            nuisanceFiltered{wavelength}{channelIndex} = filtered(keep, :);
        end
    end

    rankFallbacks = 0;
    scaleFallbacks = 0;
    conditionFallbacks = 0;
    poolFallbacks = 0;
    finalPoolFallback = false;
    rowWeights = {};

    % G: reweighting passes, each solving the weighted system with the penalties of G1.
    for iteration = 1:nIterations
        progress("Reweighting", iteration - 1, nIterations);
        residual = timeResidual(factors, observations, layout, coefficients(:));
        rowWeights = cell(1, 2);
        finalPoolFallback = false;
        for wavelength = 1:2
            rowWeights{wavelength} = cell(1, nChannels);
            for channelIndex = 1:nChannels
                whitened = whitenedResidual(filters{wavelength}{channelIndex}, ...
                    residual{wavelength}(:, channelIndex), keep);

                % Scale-invariant: the whitened residual over its own robust SD equals the scaled residual over
                % its robust SD.
                residualSd = robustSd(whitened);
                if ~(isfinite(residualSd) && residualSd > 0)
                    % No usable scale (e.g. most residuals exactly equal): unit weights for this pass.
                    weight = ones(nKept, 1);
                    scaleFallbacks = scaleFallbacks + 1;
                else
                    standardized = whitened/(biweightConstant*residualSd);
                    weight = (1 - standardized.^2).^2;
                    weight(abs(standardized) >= 1) = 0;
                    channelNuisance = nuisanceFiltered{wavelength}{channelIndex};
                    if rank(channelNuisance.*sqrt(weight)) < size(channelNuisance, 2)
                        weight = ones(nKept, 1);
                        rankFallbacks = rankFallbacks + 1;
                    end
                end
                rowWeights{wavelength}{channelIndex} = weight;
            end
        end

        progress("Reweighted whitened system", iteration - 1, nIterations);
        system = ssdot.recon.compressWhitenedWeighted(factors, observations, config, filters, channelScale, ...
            rowWeights, startupSamples);
        illConditioned = illConditionedChannels(system.nuisance, layout);
        if any(illConditioned(:))
            for wavelength = 1:2
                for channelIndex = find(illConditioned(wavelength, :))
                    rowWeights{wavelength}{channelIndex} = ones(nKept, 1);
                end
            end
            conditionFallbacks = conditionFallbacks + nnz(illConditioned);
            system = []; % release the rejected system before building its replacement
            system = ssdot.recon.compressWhitenedWeighted(factors, observations, config, filters, channelScale, ...
                rowWeights, startupSamples);
        end

        try
            [coefficients, normalVector, normalMatrix, diagnostics] = ssdot.recon.solveCompressed(system, ...
                fixedConfig, progress);
            check = struct('startupSamples', system.startupSamples, 'subspaceResidual', system.subspaceResidual);
        catch err
            if ~strcmp(err.identifier, 'SSDOT:NuisanceRank')
                rethrow(err);
            end

            % Pool fallback: every channel keeps unit weights for this pass, i.e. the G1 system and its fit.
            for wavelength = 1:2
                for channelIndex = 1:nChannels
                    rowWeights{wavelength}{channelIndex} = ones(nKept, 1);
                end
            end
            poolFallbacks = poolFallbacks + 1;
            finalPoolFallback = true;
            coefficients = scaledFit.b;
            normalVector = scaledFit.normalVector;
            normalMatrix = scaledFit.normalMatrix;
            diagnostics = scaledFit.diagnostics;
            check = scaledFit.check;
        end
        system = [];

        % Weight statistics of this pass, pooled over channels and wavelengths.
        weightSum = 0;
        weightCount = 0;
        zeroCount = 0;
        for wavelength = 1:2
            for channelIndex = 1:nChannels
                channelWeights = rowWeights{wavelength}{channelIndex};
                weightSum = weightSum + sum(channelWeights);
                weightCount = weightCount + numel(channelWeights);
                zeroCount = zeroCount + nnz(channelWeights == 0);
            end
        end
    end

    diagnostics.noiseModel = char(method);
    diagnostics.channelNoiseScale = noiseSd;
    diagnostics.channelNoiseScaleMedian = median(noiseSd(:));
    diagnostics.channelNoiseScaleRatio = max(noiseSd(:))/min(noiseSd(:));
    diagnostics.scaleFallbackChannels = scaleFallbackChannels;
    diagnostics.reweightIterations = nIterations;
    diagnostics.zeroWeightShare = NaN;
    diagnostics.meanWeight = NaN;
    if nIterations > 0
        % Weights of the last reweighting pass.
        diagnostics.zeroWeightShare = zeroCount/weightCount;
        diagnostics.meanWeight = weightSum/weightCount;
    end
    diagnostics.rankFallbacks = rankFallbacks;
    diagnostics.scaleFallbacks = scaleFallbacks;
    diagnostics.conditionFallbacks = conditionFallbacks;
    diagnostics.poolFallbacks = poolFallbacks;
    diagnostics.finalPoolFallback = finalPoolFallback;
    diagnostics.scaledObjective = scaledFit.diagnostics.objective;

    fit = struct('b', coefficients, 'normalVector', normalVector, 'normalMatrix', {normalMatrix}, ...
        'diagnostics', diagnostics, 'channelScale', {channelScale}, 'rowWeights', {rowWeights}, 'check', check);
end

function temporal = nuisanceTemporalOf(observations)
    assert(isfield(observations, 'nuisanceTemporal'), 'SSDOT:Observations', ...
        'Observations must come from buildObservations (they carry the nuisance temporal factors).');
    temporal = observations.nuisanceTemporal;
end

function residual = timeResidual(factors, observations, layout, coefficients)
    % Time-domain residual of a fit per wavelength (time x channel): arWhiten's residual computation without
    % its AR model search, which the reweighting passes do not repeat (they keep E's filters).
    nChannels = factors.channels;
    nTime = factors.timeCount;
    temporal = observations.nuisanceTemporal;
    imageCoefficients = coefficients(1:factors.imageColumns);
    nuisanceCoefficients = coefficients(factors.imageColumns + 1:end);
    assert(numel(nuisanceCoefficients) == layout.count, 'SSDOT:ArIrls', 'Unexpected nuisance coefficient layout.');

    residual = cell(1, 2);
    for wavelength = 1:2
        % The image part of the fit, summed over the four design parts (time x channels).
        imageFit = zeros(nTime, nChannels);
        for part = 1:4
            designPart = factors.parts(part);
            columns = factors.offsets(part) + (1:designPart.width);
            partCoefficients = reshape(imageCoefficients(columns), size(designPart.time, 2), designPart.kernelCount);
            imageFit = imageFit + designPart.time*(partCoefficients*designPart.optical{wavelength}.');
        end

        % Coefficients in the layout's shape (regressors x channels); indexing a column vector would transpose it.
        shortCoefficients = reshape(nuisanceCoefficients(layout.short{wavelength}), size(layout.short{wavelength}));
        driftCoefficients = reshape(nuisanceCoefficients(layout.drift{wavelength}), size(layout.drift{wavelength}));
        fitted = imageFit + temporal.short{wavelength}*shortCoefficients + temporal.drift*driftCoefficients;
        residual{wavelength} = observations.od.(sprintf('w%d', wavelength)).' - fitted;
    end
end

function whitened = whitenedResidual(whiteningFilter, residual, keep)
    % AR-whitened time-domain residual on the kept samples.
    whitened = filter(whiteningFilter, 1, residual);
    whitened = whitened(keep);
end

function usable = isUsableScale(scale)
    % A noise scale that can divide a channel: finite and positive.
    usable = isfinite(scale) & scale > 0;
end

function sd = robustSd(values)
    % Median absolute deviation scaled to a Gaussian standard deviation.
    sd = median(abs(values - median(values)))/0.6745;
end

function illConditioned = illConditionedChannels(nuisanceMatrix, layout)
    % Channels (wavelength x channel logical) whose nuisance block fails the solver's own test, rcond(R) >
    % eps*max(size(N)) with N the stacked nuisance matrix. Each channel's columns are its own and its rows are
    % disjoint from the other channels', so each block is tested alone on its nonzero rows (zero-weight rows
    % add nothing to R).
    nChannels = size(layout.drift{1}, 2);
    illConditioned = false(2, nChannels);
    limit = eps*max(size(nuisanceMatrix));
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            columns = [layout.short{wavelength}(:, channelIndex); layout.drift{wavelength}(:, channelIndex)]';
            if isempty(columns)
                continue
            end
            block = nuisanceMatrix(any(nuisanceMatrix(:, columns) ~= 0, 2), columns);
            if size(block, 1) < numel(columns)
                illConditioned(wavelength, channelIndex) = true;
            else
                [~, upperFactor] = qr(block, 0); % R of the thin QR
                illConditioned(wavelength, channelIndex) = ~(rcond(upperFactor) > limit);
            end
        end
    end
end
