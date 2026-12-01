function saveSession(filename, state, automaticRois)
    %SAVESESSION Store versioned plain data; never serialize app or Homer handles.
    % automaticRois are the ROIs derived from this result by the app (optional).
    if nargin < 3
        automaticRois = [];
    end
    assert(isa(state, 'ssdot.app.ReconstructionState'), 'SSDOT:SessionState', ...
        'Expected application reconstruction state.');

    % surface, result, recordingHash and automaticRois are filled in below when the state has them.
    ssdotSession = struct('schemaVersion', 2, 'createdUtc', string(datetime('now', 'TimeZone', 'UTC')), ...
        'datasetRoot', state.datasetRoot, 'nodeName', state.nodeName, 'config', state.config, ...
        'requestedNoiseModel', state.requestedNoiseModel, ...
        'atlasFile', state.atlasFile, 'forwardFolder', state.forwardFolder, 'surface', [], ...
        'result', [], 'rois', state.rois, 'recordingHash', "", 'automaticRois', [], 'brainMask', state.brainMask);

    if ~isempty(state.atlas)
        ssdotSession.surface = ssdot.io.surfaceFromAtlas(state.atlas);
        ssdotSession.rois = ssdot.io.validateDatasetRois(state.rois, state.atlas);
        if ~isempty(automaticRois) && ~isempty(state.roiAnalysis) && ~isempty(state.result)
            analysis = state.roiAnalysis;
            analysis.rois = ssdot.io.validateDatasetRois(automaticRois, state.atlas);
            ssdotSession.automaticRois = analysis;
        end
    end

    if ~isempty(state.node) && ssdot.io.isRecording(state.node)
        source = fullfile(char(state.datasetRoot), char(state.node.name));
        if isfile(source)
            ssdotSession.recordingHash = ssdot.io.fileHash(source);
        end
    end

    if ~isempty(state.result)
        ssdotSession.result = savedResult(state.result);
    end
    save(filename, 'ssdotSession', '-v7.3');
end

function saved = savedResult(result)
    % Normal/design matrices are recomputed, not persisted as opaque cache state.
    saved = struct('hbo', result.hbo, 'hbr', result.hbr);
    if isfield(result, 'provenance')
        saved.provenance = result.provenance;
    end
    if isfield(result, 'statistics') && ~isempty(result.statistics)
        saved.statistics = result.statistics;
    end
end
