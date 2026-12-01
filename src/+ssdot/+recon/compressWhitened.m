function sys = compressWhitened(factors, obs, cfg, filters, startupSamples)
    %COMPRESSWHITENED Exact per-channel compression after whitening each channel's data and design with its AR filter.
    % The first startupSamples samples (default 20, the largest AR order) are dropped because the filters
    % start up on them. Each wavelength and channel has its own temporal basis, so the compression is
    % lossless for the whitened least-squares objective, as compressDesign is for the original one.
    assert(cfg.regularization == 1, 'SSDOT:NoiseModel', ...
        ['AR prewhitening needs standard regularization (1). Noise weighted (2) and truncated SVD (3) ' ...
        'have no per-channel form here.']);
    if nargin < 5 || isempty(startupSamples)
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
            channel = channelBasis(factors, obs, filters{wavelength}{channelIndex}, wavelength, channelIndex, keep);
            ranks(wavelength, channelIndex) = size(channel.basis, 2);
            nRows = nRows + size(channel.basis, 2);
            subspaceResidual = max(subspaceResidual, channel.relativeResidual);
            orthogonalEnergy = orthogonalEnergy + channel.orthogonalEnergy;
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
            channel = channelBasis(factors, obs, filters{wavelength}{channelIndex}, wavelength, channelIndex, keep);
            basis = channel.basis;
            rows = lastRow + (1:size(basis, 2));
            lastRow = lastRow + size(basis, 2);

            for part = 1:4
                columns = factors.offsets(part) + (1:factors.parts(part).width);
                value = kron(basis'*channel.whitened{part}, factors.parts(part).optical{wavelength}(channelIndex, :));
                image(rows, columns) = value(:, columnOrders{part});
            end

            % The channel's short-separation and drift coefficients, in the order of its nuisance columns.
            nuisanceColumns = [layout.short{wavelength}(:, channelIndex); layout.drift{wavelength}(:, channelIndex)]';
            nuisance(rows, nuisanceColumns) = basis'*channel.nuisance;
            response(rows) = basis'*channel.response;
        end
    end

    sys = struct('image', image, 'nuisance', nuisance, 'response', response, ...
        'orthogonalResidualEnergy', orthogonalEnergy, 'subspaceResidual', subspaceResidual, ...
        'originalRows', 2*nChannels*numel(keep), 'precisionWeights', ones(2*nChannels*numel(keep), 1), ...
        'temporalDimensions', max(ranks(:)), 'brainImageColumns', factors.offsets(3), ...
        'startupSamples', startupSamples);
end

function channel = channelBasis(factors, obs, whiteningFilter, wavelength, channelIndex, keep)
    % One channel's whitened temporal basis, its whitened design parts and nuisance columns, and its data.
    temporal = obs.nuisanceTemporal;
    whitened = cell(1, 4);
    for part = 1:4
        whitened{part} = filter(whiteningFilter, 1, factors.parts(part).time);
        whitened{part} = whitened{part}(keep, :);
    end
    nuisanceColumns = filter(whiteningFilter, 1, [temporal.short{wavelength}, temporal.drift]);
    nuisanceColumns = nuisanceColumns(keep, :);
    [basis, relativeResidual] = orthonormalTemporalBasis([whitened{:}, nuisanceColumns]);

    response = filter(whiteningFilter, 1, obs.od.(sprintf('w%d', wavelength))(channelIndex, :)');
    response = response(keep);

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
