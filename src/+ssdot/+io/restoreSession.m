function restoreSession(filename, state)
    %RESTORESESSION Associate saved results only with the selected node and mesh.
    session = ssdot.io.readSession(filename);
    checkSelectedRecording(session, state);
    atlas = matchingAtlas(session, state);

    rois = state.rois([]);
    if ~isempty(session.rois)
        assert(~isempty(atlas), 'SSDOT:MissingAtlas', 'A matching atlas is required to restore ROI selections.');
        rois = ssdot.io.validateDatasetRois(session.rois, atlas);
    end
    analysis = restoredRoiAnalysis(session, atlas);

    % Commit to in-memory state only after node, recording, mesh and ROI checks.
    commitSession(state, session, atlas, rois, analysis);
end

function checkSelectedRecording(session, state)
    assert(strlength(string(session.nodeName)) == 0 || string(session.nodeName) == state.nodeName, ...
        'SSDOT:SessionNode', 'The saved session belongs to a different selected node.');
    if strlength(string(session.recordingHash)) > 0
        source = fullfile(char(state.datasetRoot), char(state.nodeName));
        assert(isfile(source) && ssdot.io.fileHash(source) == string(session.recordingHash), ...
            'SSDOT:RecordingIdentity', 'The selected recording differs from the saved session.');
    end
end

function atlas = matchingAtlas(session, state)
    % The loaded atlas, or the session's own atlas, verified against the saved mesh.
    atlas = state.atlas;
    if isempty(session.surface)
        return;
    end
    if isempty(atlas)
        assert(isfile(session.atlasFile), 'SSDOT:MissingAtlas', ...
            'Load the matching atlas before importing this session.');
        atlas = ssdot.io.loadAtlas(session.atlasFile);
    end
    mesh = ssdot.io.surfaceFromAtlas(atlas);
    assert(mesh.meshId == session.surface.meshId, 'SSDOT:MeshMismatch', 'Saved results belong to a different mesh.');
end

function analysis = restoredRoiAnalysis(session, atlas)
    analysis = [];
    if ~isfield(session, 'automaticRois') || isempty(session.automaticRois) || isempty(session.result)
        return;
    end
    analysis = session.automaticRois;
    analysis.rois = ssdot.io.validateDatasetRois(analysis.rois, atlas);
    % Derived ROIs are only meaningful for the exact restored values.
    if analysis.resultKey ~= ssdot.io.valueHash({session.result.hbo, session.result.hbr})
        analysis = [];
    end
end

function commitSession(state, session, atlas, rois, analysis)
    % Checked before any state changes: a saved noise model must be valid with the saved settings.
    % An empty one (a session restored from before the field existed) means none was saved.
    requested = "";
    if isfield(session, 'requestedNoiseModel')
        requested = string(session.requestedNoiseModel);
    end
    assert(isscalar(requested), 'SSDOT:SessionFormat', 'The saved noise model must be a single value.');
    if requested ~= ""
        candidate = session.config;
        candidate.noiseModel = requested;
        ssdot.app.validateConfig(candidate);
    end

    state.applyConfig(session.config);
    state.requestedNoiseModel = requested;
    state.atlas = atlas;
    state.atlasFile = session.atlasFile;
    state.forwardFolder = session.forwardFolder;

    % Prepared inputs are recomputed for the restored configuration.
    state.spatialCenters = [];
    state.recordingSnapshot = [];
    state.inputFingerprint = "";
    state.sensitivity = [];
    state.spatialBasis = [];
    state.temporalBasis = [];
    state.observations = [];

    state.result = session.result;
    state.rois = rois;
    state.roiAnalysis = analysis;
    state.brainMask = [];
    if isfield(session, 'brainMask')
        state.brainMask = session.brainMask;
    end

    % A result counts as completed only when its provenance identifies how it was computed.
    state.cacheKey = "";
    state.algorithmIdentity = "";
    state.status = "Waiting";
    if isstruct(state.result) && isfield(state.result, 'provenance')
        provenance = state.result.provenance;
        if all(isfield(provenance, {'inputFingerprint', 'algorithmIdentity', 'cacheKey'}))
            state.inputFingerprint = string(provenance.inputFingerprint);
            state.algorithmIdentity = string(provenance.algorithmIdentity);
            state.cacheKey = string(provenance.cacheKey);
            state.status = "Completed";
        end
    end
end
