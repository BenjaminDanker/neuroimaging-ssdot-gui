function sys = compressWhitenedWeighted(factors, obs, cfg, filters, channelScale, rowWeights, startupSamples)
    %COMPRESSWHITENEDWEIGHTED compressWhitened with a noise scale per channel and a weight per time point.
    % Each channel's data and design are filtered with its own AR filter and the first startupSamples samples
    % (default 20, the largest AR order) are dropped, exactly as in compressWhitened. Then
    %   channelScale{wavelength}(channelIndex) multiplies all compressed rows of that channel (data, image and
    %   nuisance), so the solve weights its squared residual by scale^2 (scale = 1/sigma gives unit noise), and
    %   rowWeights{wavelength}{channelIndex} is a column of nonnegative weights, one per kept sample, applied as
    %   sqrt(weight) to the channel's filtered rows before its temporal basis is formed (empty = all ones).
    % The channel's temporal basis is built from the weighted rows, so the compression is exact for the
    % weighted, scaled whitened least-squares objective. Nuisance columns use nuisanceLayout's order, the one
    % compressDesign and arWhiten use, so coefficients can be passed between all three.
    % With unit scales and no weights this is compressWhitened (same fields, same values to roundoff).
    assert(cfg.regularization == 1, 'SSDOT:NoiseModel', ...
        ['AR prewhitening needs standard regularization (1). Noise weighted (2) and truncated SVD (3) ' ...
        'have no per-channel form here.']);
    if nargin < 5 || isempty(channelScale)
        channelScale = {ones(1, factors.channels), ones(1, factors.channels)};
    end
    if nargin < 6
        rowWeights = {};
    end
    if nargin < 7 || isempty(startupSamples)
        startupSamples = 20;
    end
    nChannels = factors.channels;
    nTime = factors.timeCount;
    keep = startupSamples + 1:nTime;
    temporal = obs.nuisanceTemporal;
    layout = ssdot.recon.nuisanceLayout(temporal, nChannels);

    % Per design part, the columns of a kron(temporal basis, optical row) product in the factor's coefficient order.
    columnOrders = cell(1, 4);
    for part = 1:4
        designPart = factors.parts(part);
        nTemporal = size(designPart.time, 2);
        columnOrders{part} = reshape(reshape(1:designPart.width, designPart.kernelCount, nTemporal)', 1, []);
    end

    % Pass 1 sizes the system and checks its accuracy. Pass 2 recomputes each channel's basis and writes it into
    % place, so the bases of all channels are never held at once.
    nRows = 0;
    orthogonalEnergy = 0;
    subspaceResidual = 0;
    ranks = zeros(2, nChannels);
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            weight = channelWeight(rowWeights, wavelength, channelIndex, numel(keep));
            channel = channelBasis(factors, obs, filters{wavelength}{channelIndex}, wavelength, channelIndex, ...
                keep, weight);
            ranks(wavelength, channelIndex) = size(channel.basis, 2);
            nRows = nRows + size(channel.basis, 2);
            subspaceResidual = max(subspaceResidual, channel.relativeResidual);
            orthogonalEnergy = orthogonalEnergy + channelScale{wavelength}(channelIndex)^2*channel.orthogonalEnergy;
        end
    end
    assert(subspaceResidual < 1e-11, 'SSDOT:CompressionAccuracy', ...
        'Temporal QR failed its subspace preservation check.');

    image = zeros(nRows, factors.imageColumns);
    nuisance = zeros(nRows, layout.count);
    response = zeros(nRows, 1);
    lastRow = 0;
    for wavelength = 1:2
        for channelIndex = 1:nChannels
            weight = channelWeight(rowWeights, wavelength, channelIndex, numel(keep));
            channel = channelBasis(factors, obs, filters{wavelength}{channelIndex}, wavelength, channelIndex, ...
                keep, weight);
            basis = channel.basis;
            scale = channelScale{wavelength}(channelIndex);
            rows = lastRow + (1:size(basis, 2));
            lastRow = lastRow + size(basis, 2);

            for part = 1:4
                columns = factors.offsets(part) + (1:factors.parts(part).width);
                value = kron(basis'*channel.whitened{part}, factors.parts(part).optical{wavelength}(channelIndex, :));
                image(rows, columns) = scale*value(:, columnOrders{part});
            end

            % The channel's short-separation and drift coefficients, in the order of its nuisance columns.
            nuisanceColumns = [layout.short{wavelength}(:, channelIndex); layout.drift{wavelength}(:, channelIndex)]';
            nuisance(rows, nuisanceColumns) = scale*(basis'*channel.nuisance);
            response(rows) = scale*(basis'*channel.response);
        end
    end

    sys = struct('image', image, 'nuisance', nuisance, 'response', response, ...
        'orthogonalResidualEnergy', orthogonalEnergy, 'subspaceResidual', subspaceResidual, ...
        'originalRows', 2*nChannels*numel(keep), 'precisionWeights', ones(2*nChannels*numel(keep), 1), ...
        'temporalDimensions', max(ranks(:)), 'brainImageColumns', factors.offsets(3), ...
        'startupSamples', startupSamples);
end

function weight = channelWeight(rowWeights, wavelength, channelIndex, nKept)
    % Column of sample weights for one channel; ones when none were given.
    weight = ones(nKept, 1);
    if isempty(rowWeights) || isempty(rowWeights{wavelength})
        return
    end
    candidate = rowWeights{wavelength}{channelIndex};
    if isempty(candidate)
        return
    end
    candidate = candidate(:);
    assert(numel(candidate) == nKept && all(isfinite(candidate)) && all(candidate >= 0), 'SSDOT:RowWeights', ...
        'Row weights must be %d finite nonnegative values per channel.', nKept);
    weight = candidate;
end

function channel = channelBasis(factors, obs, whiteningFilter, wavelength, channelIndex, keep, weight)
    % One channel's weighted, whitened temporal basis, its whitened design parts and nuisance columns, and its data.
    temporal = obs.nuisanceTemporal;
    sqrtWeight = sqrt(weight);
    whitened = cell(1, 4);
    for part = 1:4
        whitened{part} = filter(whiteningFilter, 1, factors.parts(part).time);
        whitened{part} = whitened{part}(keep, :).*sqrtWeight;
    end
    nuisanceColumns = filter(whiteningFilter, 1, [temporal.short{wavelength}, temporal.drift]);
    nuisanceColumns = nuisanceColumns(keep, :).*sqrtWeight;
    [basis, relativeResidual] = orthonormalTemporalBasis([whitened{:}, nuisanceColumns]);

    response = filter(whiteningFilter, 1, obs.od.(sprintf('w%d', wavelength))(channelIndex, :)');
    response = response(keep).*sqrtWeight;

    channel = struct('basis', basis, 'whitened', {whitened}, 'nuisance', nuisanceColumns, 'response', response, ...
        'relativeResidual', relativeResidual, 'orthogonalEnergy', sum((response - basis*(basis'*response)).^2));
end

function [basis, relativeResidual] = orthonormalTemporalBasis(temporalColumns)
    % Remove only bit-identical duplicate columns, as compressDesign does. The basis is the Q of a thin QR.
    temporalColumns = unique(temporalColumns', 'rows', 'stable')';
    [basis, ~] = qr(temporalColumns, 0);
    relativeResidual = norm(temporalColumns - basis*(basis'*temporalColumns), 'fro') ...
        /max(norm(temporalColumns, 'fro'), realmin);
end
