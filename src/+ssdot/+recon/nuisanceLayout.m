function layout = nuisanceLayout(temporal, nChannels)
    %NUISANCELAYOUT Column indices of the nuisance coefficients, in the order of the observation regressors.
    % Short-separation coefficients come first (by wavelength, then regressor, then channel), then drift
    % coefficients (by wavelength, then channel, then drift order), as applyFactorizedDesign expects.
    % layout.short{wavelength} is regressors x channels and layout.drift{wavelength} is drift orders x channels.
    nDrift = size(temporal.drift, 2);
    layout.short = cell(1, 2);
    layout.drift = cell(1, 2);

    offset = 0;
    for wavelength = 1:2
        nShort = size(temporal.short{wavelength}, 2);
        layout.short{wavelength} = offset + reshape(1:nShort*nChannels, nChannels, nShort)';
        offset = offset + nShort*nChannels;
    end
    for wavelength = 1:2
        layout.drift{wavelength} = offset + reshape(1:nDrift*nChannels, nDrift, nChannels);
        offset = offset + nDrift*nChannels;
    end
    layout.count = offset;
end
