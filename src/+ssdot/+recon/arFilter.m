function [whiteningFilter, order, capped] = arFilter(series, maxOrder, rootLimit)
    %ARFILTER Least-squares AR(p) whitening filter [1 -a1 ... -ap] of a series, with p = 1..maxOrder chosen by BIC.
    % Every order is scored on the same samples maxOrder+1..T, so BIC compares like with like.
    if nargin < 2 || isempty(maxOrder)
        maxOrder = 20;
    end
    if nargin < 3 || isempty(rootLimit)
        rootLimit = 0.999;
    end
    validateattributes(rootLimit, {'numeric'}, {'scalar', 'real', 'finite', '>=', 0, '<', 1}, 'arFilter', 'rootLimit');
    rootLimit = double(rootLimit);

    nTime = numel(series);
    sampleCount = nTime - maxOrder;
    assert(nTime >= ssdot.recon.arMinimumSamples(maxOrder), 'SSDOT:ArWhiten', 'A series of %d samples is too short for AR order %d.', ...
        nTime, maxOrder);

    % Row t of lags holds the maxOrder samples before target(t), nearest first.
    target = series(maxOrder + 1:nTime);
    lags = zeros(sampleCount, maxOrder);
    for lag = 1:maxOrder
        lags(:, lag) = series(maxOrder + 1 - lag:nTime - lag);
    end

    bestBic = Inf;
    whiteningFilter = 1;
    order = 0;
    for candidateOrder = 1:maxOrder
        arCoefficients = lags(:, 1:candidateOrder)\target;
        residualEnergy = max(sum((target - lags(:, 1:candidateOrder)*arCoefficients).^2), realmin);
        bic = sampleCount*log(residualEnergy/sampleCount) + candidateOrder*log(sampleCount);
        if bic < bestBic
            bestBic = bic;
            order = candidateOrder;
            whiteningFilter = [1; -arCoefficients];
        end
    end
    [whiteningFilter, capped] = limitRoots(whiteningFilter, rootLimit);
end

function [whiteningFilter, capped] = limitRoots(whiteningFilter, rootLimit)
    % Least squares does not keep the AR poles inside the unit circle. A pole on the circle (a random-walk
    % residual) makes the filter annihilate the constant and polynomial drift columns, so the whitened drift
    % columns become numerically null and their unpenalized coefficients blow up. Poles beyond rootLimit
    % are moved onto it; the other poles, and filters with none beyond it, are left untouched.
    capped = false;
    if numel(whiteningFilter) < 2
        return
    end

    poles = roots(whiteningFilter);
    outside = abs(poles) > rootLimit;
    capped = any(outside);
    if capped
        poles(outside) = rootLimit*poles(outside)./abs(poles(outside));
        whiteningFilter = real(poly(poles));
        whiteningFilter = whiteningFilter(:);
    end
end
