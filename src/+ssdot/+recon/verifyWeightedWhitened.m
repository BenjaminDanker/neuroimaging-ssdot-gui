function diagnostics = verifyWeightedWhitened(factors, observations, fit, filters)
    %VERIFYWEIGHTEDWHITENED Independent check of an AR-IRLS (arscale or arirls) solve from the uncompressed design.
    % Every channel's data and prediction are filtered with its own AR filter, the startup samples are dropped,
    % and the squared whitened residual is weighted by scale^2 times the row weight. Then
    %   1. the penalized objective of that residual must agree with the compressed objective (the usual
    %      roundoff-bounded verifyObjectiveAgreement), and
    %   2. the penalized normal equations must hold in the original space, with the adjoint of the filter, the
    %      weights and the design applied to the residual (a coarse check, below 1e-5; see the comment there), and
    %      in the compressed system, below 1e-8 (diagnostics.relativeNormalResidual).
    % fit comes from arIrls; filters are the AR filters it was built with.
    diagnostics = fit.diagnostics;
    coefficients = fit.b(:);
    diagnostics.whitenedNormalResidual = diagnostics.relativeNormalResidual;
    assert(diagnostics.whitenedNormalResidual < 1e-8, 'SSDOT:InverseAccuracy', ...
        'Whitened normal residual %.3g exceeds 1e-8. No result was published.', diagnostics.whitenedNormalResidual);

    nChannels = factors.channels;
    nTime = factors.timeCount;
    keep = fit.check.startupSamples + 1:nTime;
    prediction = ssdot.recon.applyFactorizedDesign(factors, observations, coefficients, false);
    residualEnergy = 0;
    responseEnergy = 0;
    predictionEnergy = 0;

    % Weighted whitened residual and data, back in the design's time grid, for the adjoint.
    weightedResidual = zeros(2*nChannels*nTime, 1);
    weightedData = zeros(2*nChannels*nTime, 1);
    for wavelength = 1:2
        rows = (wavelength - 1)*nChannels*nTime + (1:nChannels*nTime);
        response = reshape(observations.response(rows), nChannels, nTime);
        predicted = reshape(prediction(rows), nChannels, nTime);
        residualGrid = zeros(nChannels, nTime);
        dataGrid = zeros(nChannels, nTime);
        for channelIndex = 1:nChannels
            weight = channelWeight(fit.rowWeights, wavelength, channelIndex, numel(keep));
            scaleSquared = fit.channelScale{wavelength}(channelIndex)^2;
            whiteningFilter = filters{wavelength}{channelIndex};
            whitenedResponse = filterSeries(whiteningFilter, response(channelIndex, :)', keep);
            whitenedPrediction = filterSeries(whiteningFilter, predicted(channelIndex, :)', keep);
            whitenedResidual = whitenedResponse - whitenedPrediction;
            residualEnergy = residualEnergy + scaleSquared*sum(weight.*whitenedResidual.^2);
            responseEnergy = responseEnergy + scaleSquared*sum(weight.*whitenedResponse.^2);
            predictionEnergy = predictionEnergy + scaleSquared*sum(weight.*whitenedPrediction.^2);

            % Prediction minus data, the sign of the objective's gradient with respect to the prediction.
            residualGrid(channelIndex, :) = transposeFilter(whiteningFilter, nTime, keep, ...
                -scaleSquared*weight.*whitenedResidual);
            dataGrid(channelIndex, :) = transposeFilter(whiteningFilter, nTime, keep, ...
                scaleSquared*weight.*whitenedResponse);
        end
        weightedResidual(rows) = residualGrid(:);
        weightedData(rows) = dataGrid(:);
    end

    % The same penalties as the solve: one image penalty (or one per image column), then the nuisance penalty.
    imagePenalty = diagnostics.imagePenalty;
    if isscalar(imagePenalty)
        imagePenalty = imagePenalty*ones(factors.imageColumns, 1);
    end
    penalties = [imagePenalty; diagnostics.nuisancePenalty*ones(numel(coefficients) - factors.imageColumns, 1)];

    % Original-space normal equations of the weighted whitened problem.
    dataTerm = ssdot.recon.applyFactorizedDesign(factors, observations, weightedResidual, true);
    penaltyTerm = penalties.*coefficients;
    dataVector = ssdot.recon.applyFactorizedDesign(factors, observations, weightedData, true);

    % The residual is relative to the largest of the three vectors. Its limit is looser than the compressed one:
    % the temporal basis of each channel preserves its subspace only to 1e-11 (the compression's own check), and
    % the gradient nearly cancels at the solution, so the original-space gradient is good to about 1e-7 here, not
    % to roundoff. It catches a wrong sign, filter, weight or layout (all O(1)); the objective agreement and the
    % compressed normal residual are the strict checks.
    gradientScale = max([norm(dataVector), norm(dataTerm), norm(penaltyTerm), realmin]);
    diagnostics.originalNormalResidual = norm(dataTerm + penaltyTerm)/gradientScale;
    assert(diagnostics.originalNormalResidual < 1e-5, 'SSDOT:InverseAccuracy', ...
        'Original-space normal residual %.3g exceeds 1e-5. No result was published.', ...
        diagnostics.originalNormalResidual);

    % Same roundoff bound as the original-space check.
    weightedObjective = residualEnergy + sum(penalties.*coefficients.^2);
    operationLength = max([factors.timeCount, factors.channels, [factors.parts.kernelCount], ...
        [factors.parts.width]]);
    agreement = ssdot.recon.verifyObjectiveAgreement(weightedObjective, diagnostics.objective, ...
        sqrt(responseEnergy), sqrt(predictionEnergy), operationLength, fit.check.subspaceResidual);
    diagnostics.originalObjective = weightedObjective;
    diagnostics.objectiveAgreement = agreement.relativeObjectiveDifference;
    diagnostics.objectiveNormDifference = agreement.normDifference;
    diagnostics.objectiveNormTolerance = agreement.normTolerance;
    diagnostics.objectiveRoundoffNormBound = agreement.roundoffNormBound;
end

function weight = channelWeight(rowWeights, wavelength, channelIndex, nKept)
    % The final weights of one channel; ones when the fit used none (G1).
    weight = ones(nKept, 1);
    if ~isempty(rowWeights) && ~isempty(rowWeights{wavelength}) && ~isempty(rowWeights{wavelength}{channelIndex})
        weight = rowWeights{wavelength}{channelIndex}(:);
    end
end

function value = filterSeries(whiteningFilter, series, keep)
    % The series filtered with one channel's AR filter, without the startup samples.
    value = filter(whiteningFilter, 1, series);
    value = value(keep);
end

function value = transposeFilter(whiteningFilter, nTime, keep, keptValues)
    % F'*v for the FIR filter F with the rows outside keep dropped: v is zero there and F' flips the filter.
    series = zeros(nTime, 1);
    series(keep) = keptValues;
    value = flip(filter(whiteningFilter, 1, flip(series)))';
end
