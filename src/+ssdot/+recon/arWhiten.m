function [filters, info] = arWhiten(factors, obs, coeff, maxOrder)
    %ARWHITEN Per-channel AR whitening filters from the time-domain residual of a fitted compressed system.
    % coeff is the first pass's coefficient vector in compressDesign's layout (image, then nuisance).
    % The residual of each wavelength and channel is fitted with arFilter (AR order by BIC, 1..maxOrder).
    % filters{wavelength}{channel} is that channel's filter; info holds the residuals and the AR order statistics.
    if nargin < 4 || isempty(maxOrder)
        maxOrder = 20;
    end
    nChannels = factors.channels;
    nTime = factors.timeCount;
    temporal = obs.nuisanceTemporal;
    layout = ssdot.recon.nuisanceLayout(temporal, nChannels);

    imageCoefficients = coeff(1:factors.imageColumns);
    nuisanceCoefficients = coeff(factors.imageColumns + 1:end);
    assert(numel(nuisanceCoefficients) == layout.count, 'SSDOT:ArWhiten', 'Unexpected nuisance coefficient layout.');

    residual = cell(1, 2);
    filters = cell(1, 2);
    orders = zeros(2, nChannels);
    capped = false(2, nChannels);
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
        wavelengthResidual = obs.od.(sprintf('w%d', wavelength)).' - fitted;
        residual{wavelength} = wavelengthResidual;

        filters{wavelength} = cell(1, nChannels);
        for channelIndex = 1:nChannels
            [channelFilter, orders(wavelength, channelIndex), capped(wavelength, channelIndex)] = ...
                ssdot.recon.arFilter(wavelengthResidual(:, channelIndex), maxOrder);
            filters{wavelength}{channelIndex} = channelFilter;
        end
    end

    info = struct('residual', {residual}, 'orders', orders, ...
        'arOrderMedian', median(orders(:)), 'arOrderMax', max(orders(:)), 'cappedFilters', nnz(capped));
end
