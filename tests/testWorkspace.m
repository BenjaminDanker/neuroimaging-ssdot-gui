function tests = testWorkspace()
    %TESTWORKSPACE The window once: layout, settings, averaging with T/P maps and ROI rules.
    % Uses synthetic results on a five-vertex mesh; no dataset is opened and nothing is reconstructed.
    tests = functiontests(localfunctions);
end

function testWorkspaceEndToEndWithoutReconstruction(t)
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(root);
    app = main();
    t.addTeardown(@() delete(app));
    controller = app.controller;
    folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
    controller.environment.paths = ssdot.app.runtimePaths(folder);
    % Independent of the settings remembered on this machine.
    controller.settings.restoreDefaults();

    verifyEqual(t, string(get(app.tabGroup.Children, 'Title'))', ...
        ["Overview", "Signals", "Results", "ROI", "Model", "Settings", "Log"]);
    verifyEqual(t, string(app.runButton.Enable), "off", 'Nothing can run before a dataset is open.');

    % Every configuration value has a Settings control, except the device (Analysis panel) and the
    % fixed temporal convention (kept only to label results from older sessions).
    verifyEqual(t, sort(setdiff(fieldnames(ssdot.app.defaultConfig()), {'device', 'temporalMode'})), ...
        sort(setdiff(fieldnames(app.settings), {'noiseVariance'})));

    app.settings.alpha.Value = -1;
    controller.perform(@() controller.settings.apply());
    verifyNotEmpty(t, controller.lastError);
    verifyEqual(t, app.settings.alpha.Value, 0.01, 'Invalid input is reverted.');

    app.settings.mapTimePoint.Value = 'ownPeak';
    controller.settings.apply();
    verifyEqual(t, controller.workspace.config.mapTimePoint, "ownPeak");

    % Settings are remembered, can be saved and loaded, and restored to defaults.
    remembered = load(controller.workspace.settingsFile()).ssdotSettings;
    verifyEqual(t, remembered.config.mapTimePoint, "ownPeak");

    preset = fullfile(folder, 'preset.mat');
    controller.settings.saveAs(preset);
    controller.settings.restoreDefaults();
    verifyEqual(t, string(app.settings.mapTimePoint.Value), "hboPeak");
    controller.settings.loadFromFile(preset);
    verifyEqual(t, string(app.settings.mapTimePoint.Value), "ownPeak");
    verifyError(t, @() controller.settings.loadFromFile(controller.workspace.settingsFile() + ".missing"), ...
        'MATLAB:whos:fileIsNotThere');

    % Averages: conditions matched by name, condition 0 left out, T/P values across members.
    mesh = struct('vertices', [120 125 125; 136 125 125; 128 140 125; 128 132 140; 128 130 120], ...
        'faces', [1 2 3; 1 2 4; 1 3 4; 2 3 4; 1 2 5]);
    atlas = struct('fwmodel', struct('mesh', mesh), 'pialsurf', struct('mesh', mesh, 'mesh_reduced', mesh));
    nVertices = size(mesh.vertices, 1);
    mask = (1:nVertices)';
    member = @(name, hbo, names) sourceState(controller, atlas, mask, name, hbo, names);
    run1 = member("run 1", [ones(nVertices, 1) 7 * ones(nVertices, 1)] * 1e-9, {'A', 'B'}); % A=1, B=7
    run2 = member("run 2", [3 * ones(nVertices, 1) 11 * ones(nVertices, 1) ones(nVertices, 1)] * 1e-9, ...
        {'B', 'A', '0'}); % B=3, A=11

    average = ssdot.app.ReconstructionState();
    average.nodeName = "session";
    controller.workspace.buildAverage(average, [run1 run2]);

    verifyEqual(t, average.result.hbo(1, :), [6e-9 5e-9], 'AbsTol', 1e-24, 'Matched by name: A=(1+11)/2, B=(7+3)/2.');
    verifyEqual(t, string(average.result.provenance.conditionNames), ["A" "B"]);
    verifyEqual(t, average.result.provenance.omittedConditions, "condition 0 of run 2");
    stats = average.result.statistics;
    verifyEqual(t, [stats.recordings stats.degreesOfFreedom], [2 1]);
    verifyEqual(t, stats.hbo.t(1, :), [6/5 5/2], 'RelTol', 1e-12); % mean/(|difference|/2)

    controller.showResult(average);
    verifyEqual(t, app.tabGroup.SelectedTab, app.tabs.results);
    verifyEqual(t, string(app.mapDropDown.Enable), "on");

    app.mapDropDown.Value = 'T value';
    app.renderActiveTab();
    mapPatch = findall(app.resultAxes(1), 'Type', 'patch');
    verifyEqual(t, mapPatch.FaceVertexCData, stats.hbo.t(:, 1), 'RelTol', 1e-12);
    label = string(app.resultLabel.Text);
    verifyTrue(t, contains(label, 'df = 1') && contains(label, 'left out'));

    app.mapDropDown.Value = 'P value';
    app.significanceField.Value = 0.5;
    app.correctionDropDown.Value = 'bonferroni';
    app.renderActiveTab();
    mapPatch = findall(app.resultAxes(1), 'Type', 'patch');
    verifyEqual(t, mapPatch.FaceVertexCData, min(1, stats.hbo.p(:, 1) * nVertices), 'RelTol', 1e-12);
    verifyEqual(t, string([app.significanceField.Enable app.correctionDropDown.Enable app.scaleDropDown.Enable]), ...
        ["on" "on" "off"]);

    controller.showResult(run1);
    verifyEqual(t, [string(app.mapDropDown.Enable) string(app.mapDropDown.Value)], ["off" "Concentration change"], ...
        'Single recordings have no T/P maps.');

    % ROI rule on the HbR decrease; changing the rule marks automatic ROIs out of date.
    hbr = zeros(nVertices, 1);
    hbr(5) = -2e-9;
    run1.result.hbr(:, 1) = hbr;

    app.roiSettings.signal.Value = 'HbR';
    controller.settings.applyRoi();
    controller.workspace.computeRois(run1);
    rois = controller.workspace.autoRois(run1);
    verifyEqual(t, rois(1).indices(:), 5);
    verifyTrue(t, contains(rois(1).source.kind, "HbR decrease"));

    app.roiSettings.signal.Value = 'HbO';
    controller.settings.applyRoi();
    verifyEqual(t, controller.workspace.roiStatus(run1), "stale");

    verifyEqual(t, numel(findall(groot, 'Type', 'figure')), 1);
end

function testSettingsInvalidateOnlyDependentStages(t)
    state = ssdot.app.ReconstructionState();
    state.sensitivity = 1;
    state.spatialBasis = 2;
    state.observations = 3;
    state.result = 4;

    config = state.config;
    config.alpha = 0.03;
    state.applyConfig(config);
    verifyEmpty(t, state.result);
    verifyEqual(t, state.spatialBasis, 2);

    state.result = 4;
    config.brainSigma = 8;
    state.applyConfig(config);
    verifyEmpty(t, state.spatialBasis);
    verifyEqual(t, state.sensitivity, 1);

    config.scalpSensitivityThreshold = -3;
    state.applyConfig(config);
    verifyEmpty(t, state.sensitivity);
    verifyEmpty(t, state.observations);

    state.temporalBasis = 5;
    state.result = 4;
    config.temporalMode = "durationBased";
    state.applyConfig(config);
    verifyEmpty(t, state.temporalBasis);
    verifyEmpty(t, state.result);
end

function state = sourceState(controller, atlas, mask, name, hbo, names)
    % A finished single-recording result with the given HbO maps and condition names.
    state = ssdot.app.ReconstructionState();
    state.nodeName = name;
    state.atlas = atlas;
    state.brainMask = mask;
    state.config = controller.workspace.config;
    state.atlasFile = controller.workspace.atlasFile;
    state.forwardFolder = controller.workspace.forwardFolder;
    state.result = struct('hbo', hbo, 'hbr', zeros(size(hbo)), 'provenance', struct('conditionNames', {names}));
end

function testEffectiveConfigUsesWhiteNoiseOnlyForLowPassedInput(t)
    % The AR noise models need unfiltered data: a recording already low-pass filtered reconstructs with white noise.
    root = fileparts(fileparts(mfilename('fullpath')));
    ssdot.app.initializeEnvironment(root);
    folder = fullfile(root, 'datasets', 'ST001');
    workspace = ssdot.app.Workspace([]);
    group = ssdot.io.loadDataset(folder);
    workspace.open(folder, group);

    % ST001's stored Homer3 results have lpf 0.5: AR becomes white; white stays white.
    stored = workspace.runs(1);
    verifyEqual(t, workspace.config.noiseModel, "arscale");
    verifyEqual(t, workspace.effectiveConfig(stored).noiseModel, "white");
    verifyEqual(t, workspace.stateFor(stored).config.noiseModel, "white");
    verifyEqual(t, workspace.effectiveConfig(group(1)).noiseModel, "arscale", ...
        'Groups keep the requested settings; each member records the model its result used.');
    workspace.config.noiseModel = "white";
    verifyEqual(t, workspace.effectiveConfig(stored).noiseModel, "white");

    % An input the app processes without a low-pass keeps AR; with the lab's low-pass it becomes white.
    workspace.config.noiseModel = "ar";
    app = ssdot.homer.DatasetNode();
    app.type = 'run';
    workspace.processing = ssdot.homer.defaultStream();
    verifyEqual(t, workspace.effectiveConfig(app).noiseModel, "ar");
    verifyEqual(t, workspace.config.noiseModel, "ar", 'The workspace setting itself is unchanged.');
    workspace.processing = ssdot.homer.readProcessingStream(fullfile(folder, 'processOpt_Gao.cfg'));
    verifyEqual(t, workspace.effectiveConfig(app).noiseModel, "white");
end

function testWhiteNoiseReplacementIsJudgedFromTheAppliedConfig(t)
    % The Run Analysis log counts recordings by the configuration they were analysed with, which a reload of a
    % reprocessed recording may change after the run started.
    root = fileparts(fileparts(mfilename('fullpath')));
    ssdot.app.initializeEnvironment(root);
    folder = fullfile(root, 'datasets', 'ST001');
    workspace = ssdot.app.Workspace([]);
    workspace.open(folder, ssdot.io.loadDataset(folder));
    state = workspace.stateFor(workspace.runs(1));

    % The stored ST001 results are low-pass filtered: arscale was chosen, white noise is applied.
    verifyEqual(t, state.requestedNoiseModel, "arscale");
    verifyTrue(t, workspace.usesWhiteNoiseInstead(state));

    % After a reload that finds the recording unfiltered, the applied config uses the chosen model again.
    state.applyConfig(setfield(state.config, 'noiseModel', "arscale")); %#ok<SFLD>
    verifyFalse(t, workspace.usesWhiteNoiseInstead(state));

    % Choosing white noise is not a replacement.
    workspace.config.noiseModel = "white";
    workspace.adoptSettings(state);
    verifyFalse(t, workspace.usesWhiteNoiseInstead(state));
end

function testAverageOfMixedNoiseModelsDoesNotClaimOneModel(t)
    % An average of members that used white noise (low-pass input) and AR must not report the first member's model.
    workspace = ssdot.app.Workspace([]);
    workspace.config.noiseModel = "ar";
    mesh = struct('vertices', [120 125 125; 136 125 125; 128 140 125; 128 132 140; 128 130 120], ...
        'faces', [1 2 3; 1 2 4; 1 3 4; 2 3 4; 1 2 5]);
    atlas = struct('fwmodel', struct('mesh', mesh), 'pialsurf', struct('mesh', mesh, 'mesh_reduced', mesh));
    white = noiseModelMember(workspace, atlas, "white run", "white");
    autoRegressive = noiseModelMember(workspace, atlas, "ar run", "ar");

    % The members' order must not decide what the top-level config says.
    for members = {[white autoRegressive], [autoRegressive white]}
        average = ssdot.app.ReconstructionState();
        average.nodeName = "session";
        workspace.buildAverage(average, members{1});
        provenance = average.result.provenance;
        used = arrayfun(@(member) string(member.config.noiseModel), members{1});
        verifyEqual(t, string(provenance.sourceNoiseModels), used);
        verifyTrue(t, provenance.noiseModelMixed);
        verifyEqual(t, string(provenance.config.noiseModel), "ar", 'The requested model, not one member''s.');
        verifyEqual(t, string(average.config.noiseModel), "ar");
    end

    % An average of mixed averages is still mixed.
    first = ssdot.app.ReconstructionState();
    first.nodeName = "session 1";
    workspace.buildAverage(first, [white autoRegressive]);
    second = ssdot.app.ReconstructionState();
    second.nodeName = "session 2";
    workspace.buildAverage(second, [autoRegressive white]);
    group = ssdot.app.ReconstructionState();
    group.nodeName = "group";
    workspace.buildAverage(group, [first second]);
    verifyTrue(t, group.result.provenance.noiseModelMixed);
    verifyEqual(t, string(group.result.provenance.config.noiseModel), "ar");

    % Members that agree keep their shared model, even when it differs from the requested one.
    other = noiseModelMember(workspace, atlas, "other white run", "white");
    agreed = ssdot.app.ReconstructionState();
    agreed.nodeName = "white session";
    workspace.buildAverage(agreed, [white other]);
    verifyFalse(t, agreed.result.provenance.noiseModelMixed);
    verifyEqual(t, string(agreed.result.provenance.config.noiseModel), "white");

    % A recording too short for the AR fit reports white noise from its solver although its settings say AR.
    short = noiseModelMember(workspace, atlas, "short run", "ar");
    short.result.provenance.solverDiagnostics = struct('noiseModelUsed', 'white');

    % An average of recordings that were all too short for the AR fit reports the white noise they used.
    otherShort = noiseModelMember(workspace, atlas, "other short run", "ar");
    otherShort.result.provenance.solverDiagnostics = struct('noiseModelUsed', 'white');
    allShort = ssdot.app.ReconstructionState();
    allShort.nodeName = "short session";
    workspace.buildAverage(allShort, [short otherShort]);
    verifyFalse(t, allShort.result.provenance.noiseModelMixed);
    verifyEqual(t, string(allShort.result.provenance.config.noiseModel), "white");
    withShort = ssdot.app.ReconstructionState();
    withShort.nodeName = "session with a short recording";
    workspace.buildAverage(withShort, [short autoRegressive]);
    verifyEqual(t, string(withShort.result.provenance.sourceNoiseModels), ["white" "ar"]);
    verifyTrue(t, withShort.result.provenance.noiseModelMixed);

    % The provenance survives saving and reading a session.
    file = [tempname '.mat'];
    t.addTeardown(@() delete(file));
    ssdot.io.saveSession(file, first);
    session = ssdot.io.readSession(file);
    verifyTrue(t, session.result.provenance.noiseModelMixed);
    verifyEqual(t, string(session.result.provenance.config.noiseModel), "ar");
    verifyEqual(t, string(session.result.provenance.sourceNoiseModels), ["white" "ar"]);
end

function state = noiseModelMember(workspace, atlas, name, noiseModel)
    % A finished recording result that used the given noise model, with the provenance the pipeline records.
    state = ssdot.app.ReconstructionState();
    state.nodeName = name;
    state.atlas = atlas;
    state.config = workspace.config;
    state.config.noiseModel = noiseModel;
    state.origin = "analysis";
    provenance = struct('config', state.config, 'conditionNames', {{'A'}}, 'temporalMode', state.config.temporalMode, ...
        'gammaParameters', [], 'eventConvention', "durationSpread", 'temporalImplementationVersion', 1);
    state.result = struct('hbo', ones(5, 1) * 1e-9, 'hbr', zeros(5, 1), 'provenance', provenance);
end

function testRestoredSessionKeepsTheRequestedNoiseModel(t)
    % A recording that fell back to white noise (low-pass input) must not turn the workspace setting white.
    root = fileparts(fileparts(mfilename('fullpath')));
    ssdot.app.initializeEnvironment(root);
    folder = fullfile(root, 'datasets', 'ST001');
    workspace = ssdot.app.Workspace([]);
    workspace.open(folder, ssdot.io.loadDataset(folder));
    workspace.config.noiseModel = "ar";

    state = workspace.stateFor(workspace.runs(1));
    verifyEqual(t, state.config.noiseModel, "white");
    verifyEqual(t, state.requestedNoiseModel, "ar");

    % Adopt the session as if the setting had been changed since; the requested model comes back.
    state.atlasFile = fullfile(folder, 'atlasViewer.mat');
    state.forwardFolder = folder;
    workspace.config.noiseModel = "white";
    verifyTrue(t, workspace.adoptSession(state));
    verifyEqual(t, workspace.config.noiseModel, "ar");
end
