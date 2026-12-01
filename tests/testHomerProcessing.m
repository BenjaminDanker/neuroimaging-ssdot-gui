function tests = testHomerProcessing
    %TESTHOMERPROCESSING Processing SNIRF recordings in the app reproduces stock Homer3.
    tests = functiontests(localfunctions);
end

function setupOnce(t)
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'src'));
    ssdot.app.initializeEnvironment(root);
    t.TestData.root = root;
    t.TestData.st001 = fullfile(root, 'datasets', 'ST001');
end

function testStreamIsReadFromHomer3Configuration(t)
    stream = ssdot.homer.readProcessingStream(fullfile(t.TestData.st001, 'processOpt_Gao.cfg'));

    verifyEqual(t, string({stream.calls.name}), ["hmrR_PruneChannels", "hmrR_Intensity2OD", ...
        "hmrR_MotionCorrectSplineSG", "hmrR_BandpassFilt", "hmrR_MotionArtifactByChannel", ...
        "hmrR_StimRejection", "hmrR_OD2Conc", "hmrR_GLM"]);
    glm = stream.calls(end);
    parameters = containers.Map({glm.paramIn.name}, {glm.paramIn.value});
    verifyEqual(t, parameters('paramsBasis'), [0.1 3 7 0.5 3 7]);
    verifyEqual(t, parameters('rhoSD_ssThresh'), 22);
end

function testRecordingMatchesStoredHomer3Output(t)
    % ST001 was processed by the lab with stock Homer3 v1.87.0 and the same configuration.
    group = ssdot.io.loadDataset(t.TestData.st001);
    stored = group.subjs(1).sess(1).runs(1);
    stream = ssdot.homer.readProcessingStream(fullfile(t.TestData.st001, 'processOpt_Gao.cfg'));

    output = ssdot.homer.processRun(stored.acquired, stream, stored.CondNames);

    expected = stored.procStream.output;
    for name = ["dod", "dc", "dcAvg", "dcAvgStd"]
        verifyEqual(t, output.(name)(1).time, expected.(name)(1).time);
        verifyEqual(t, output.(name)(1).dataTimeSeries, expected.(name)(1).dataTimeSeries, ...
            'AbsTol', 1e-12 * max(abs(expected.(name)(1).dataTimeSeries), [], 'all'), char(name));
    end
    for name = ["mlActAuto", "tIncAuto", "tIncAutoCh"]
        verifyEqual(t, output.misc.(name), expected.misc.(name), char(name));
    end
    verifyEqual(t, {output.misc.stim.name}, {expected.misc.stim.name});
    verifyEqual(t, {output.misc.stim.states}, {expected.misc.stim.states});
end

function testFolderLayoutAndCache(t)
    % Subject folders, BIDS session/nirs folders and an ignored derivatives folder.
    folder = string(tempname);
    cache = folder + "-cache";
    t.addTeardown(@() rmdir(folder, 's'));
    t.addTeardown(@() rmdir(cache, 's'));
    snirf = fullfile(t.TestData.st001, 'sess01', '2025-08-29_001.snirf');
    targets = fullfile(folder, ["sub-01", "sub-02/ses-1/nirs", "derivatives/homer"], ...
        ["a.snirf", "b.snirf", "ignored.snirf"]);
    for target = targets
        mkdir(fileparts(target));
        copyfile(snirf, target);
    end
    % A fast stream keeps the test short; layout and caching do not depend on it. A Homer3
    % configuration in the folder is reported, not applied.
    stream = ssdot.homer.parseStream(["@ hmrR_Intensity2OD dod (data"; ...
        "@ hmrR_OD2Conc dc (dod,probe ppf %0.1f_%0.1f 6_6"]);
    copyfile(fullfile(t.TestData.st001, 'processOpt_Gao.cfg'), fullfile(folder, 'lab.cfg'));

    group = ssdot.homer.openDataset(folder, cache, [], stream);

    subjects = group.children;
    verifyEqual(t, string({subjects.name}), ["sub-01", "sub-02"]);
    verifyEqual(t, string({subjects(2).children.name}), "ses-1");
    runs = [subjects(1).children.children, subjects(2).children.children];
    verifyEqual(t, string({runs.name}), ["sub-01/a.snirf", "sub-02/ses-1/nirs/b.snirf"]);
    verifyEqual(t, [runs.iSubj; runs.iSess; runs.iRun], [1 2; 1 1; 1 1]);
    verifyTrue(t, all(arrayfun(@ssdot.io.isRecording, runs)));
    verifyEqual(t, runs(1).CondNames, {'1', '2'});
    verifyEqual(t, group.datasetConfigurations, string(fullfile(folder, 'lab.cfg')));
    verifyEqual(t, string(runs(1).procStream.text), stream.text);
    verifyEqual(t, numel(dir(fullfile(cache, 'ssdot-homer-v1-*.mat'))), 1, ...
        'Identical recordings share one cached result.');

    reopened = ssdot.homer.openDataset(folder, cache, [], stream);
    first = reopened.children(1).children(1).children(1);
    verifyEqual(t, first.procStream.output.dc(1).dataTimeSeries, runs(1).procStream.output.dc(1).dataTimeSeries);
    verifyEqual(t, ssdot.io.recordingFiles(folder, first), string(first.file));

    % A changed stream reprocesses only when it differs.
    verifyEqual(t, ssdot.homer.updateProcessing(runs, stream), 0);
    changed = ssdot.homer.setParameter(stream, 2, 1, [5 5]);
    verifyEqual(t, ssdot.homer.updateProcessing(runs, changed), 2);
    expected = first.procStream.output.dc(1).dataTimeSeries * 6 / 5;
    verifyEqual(t, runs(1).procStream.output.dc(1).dataTimeSeries, expected, ...
        'AbsTol', 1e-12 * max(abs(expected), [], 'all'));
end

function testParametersAreEditedAtFullPrecisionAndSavedForHomer3(t)
    stream = ssdot.homer.defaultStream();

    edited = ssdot.homer.setParameter(stream, 3, 1, 0.995);

    spline = edited.calls(3);
    verifyEqual(t, spline.name, 'hmrR_MotionCorrectSplineSG');
    verifyEqual(t, spline.paramIn(1).value, 0.995, 'Display format %0.2f must not round the value.');
    verifyEqual(t, numel(edited.calls), numel(stream.calls));
    verifyError(t, @() ssdot.homer.setParameter(stream, 1, 1, 5), 'SSDOT:ProcessingParameter');

    % The other parameters of an edited step, including multi-value ones, are kept.
    pruning = ssdot.homer.setParameter(stream, 1, 2, 4).calls(1);
    verifyEqual(t, {pruning.paramIn.value}, {[0 1e7], 4, [5 45]});

    file = string(tempname) + ".cfg";
    t.addTeardown(@() delete(file));
    ssdot.homer.writeConfiguration(file, edited);
    verifyEqual(t, ssdot.homer.readProcessingStream(file).text, edited.text);
end

function testBandpassIsDetectedAndSwitchedOffByZeroCutoffs(t)
    % Settings > Processing edits the hmrR_BandpassFilt cutoffs; Homer3 skips a cutoff of zero.
    % The default stream has the low-pass off (the AR default expects unfiltered data); the lab's has 0.5 Hz.
    verifyFalse(t, ssdot.homer.bandpassApplied(ssdot.homer.defaultStream()));
    stream = ssdot.homer.readProcessingStream(fullfile(t.TestData.st001, 'processOpt_Gao.cfg'));
    verifyTrue(t, ssdot.homer.bandpassApplied(stream));

    index = find(strcmp({stream.calls.name}, 'hmrR_BandpassFilt'));
    names = {stream.calls(index).paramIn.name};
    off = ssdot.homer.setParameter(stream, index, find(strcmp(names, 'hpf')), 0);
    verifyTrue(t, ssdot.homer.bandpassApplied(off));
    off = ssdot.homer.setParameter(off, index, find(strcmp(names, 'lpf')), 0);
    verifyFalse(t, ssdot.homer.bandpassApplied(off));
end

function testLowPassedInputIsDetectedFromItsProcessingStream(t)
    % The AR noise models need unfiltered data. Only the low-pass cutoff (lpf) decides; a high-pass alone is fine.
    node = ssdot.homer.DatasetNode();
    node.type = 'run';
    verifyFalse(t, ssdot.app.inputLowPassed(node, ssdot.homer.defaultStream()));
    lab = ssdot.homer.readProcessingStream(fullfile(t.TestData.st001, 'processOpt_Gao.cfg'));
    verifyTrue(t, ssdot.app.inputLowPassed(node, lab));

    index = find(strcmp({lab.calls.name}, 'hmrR_BandpassFilt'));
    names = {lab.calls(index).paramIn.name};
    highPassOnly = ssdot.homer.setParameter(lab, index, find(strcmp(names, 'hpf')), 0.01);
    highPassOnly = ssdot.homer.setParameter(highPassOnly, index, find(strcmp(names, 'lpf')), 0);
    verifyFalse(t, ssdot.app.inputLowPassed(node, highPassOnly));

    % A stored Homer3 run is read through the stream stored with its results (ST001: lpf 0.5).
    workspace = ssdot.app.Workspace([]);
    folder = t.TestData.st001;
    workspace.open(folder, ssdot.io.loadDataset(folder));
    stored = workspace.runs(1);
    verifyTrue(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));
    storedOff = ssdot.homer.setParameter(lab, index, find(strcmp(names, 'lpf')), 0);
    stored.procStream.fcalls = storedOff.calls;
    verifyFalse(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));

    % Without a readable stored stream, the input counts as low-pass filtered.
    stored.procStream.fcalls = [];
    verifyTrue(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));

    % A cutoff above the folding frequency is skipped by Homer3, and a step on auxiliary data is not the optical input.
    snirf = fullfile(folder, 'sess01', '2025-08-29_001.snirf');
    measured = ssdot.homer.DatasetNode();
    measured.type = 'run';
    measured.acquired = SnirfClass(snirf);
    verifyTrue(t, ssdot.app.inputLowPassed(measured, lab));
    aboveNyquist = ssdot.homer.setParameter(lab, index, find(strcmp(names, 'lpf')), 1000);
    verifyFalse(t, ssdot.app.inputLowPassed(measured, aboveNyquist));
    auxiliary = ssdot.homer.readProcessingStream(fullfile(t.TestData.st001, 'processOpt_Gao.cfg'));
    auxiliary.calls(index).argIn.str = '(aux';
    verifyFalse(t, ssdot.app.inputLowPassed(measured, auxiliary));
end

function testLowPassFollowsIntermediateVariables(t)
    % A custom stream can filter into an intermediate variable and pass it on to the dod the reconstruction reads.
    node = ssdot.homer.DatasetNode();
    node.type = 'run';
    bandpass = "@ hmrR_BandpassFilt %s (dod hpf %%0.3f 0 lpf %%0.3f 0.5";
    toOd = "@ hmrR_Intensity2OD dod (data";

    % The stock stream, filtering dod in place, is the baseline.
    stream = ssdot.homer.parseStream([toOd; sprintf(bandpass, "dod")]);
    verifyTrue(t, ssdot.app.inputLowPassed(node, stream));

    % Filtered into dod2, then passed on to dod by a later step (also through a second intermediate).
    spline = "@ hmrR_MotionCorrectSplineSG %s (%s,mlActAuto p %%0.2f 0.99 FrameSize_sec %%d 10 turnon %%d 1";
    stream = ssdot.homer.parseStream([toOd; sprintf(bandpass, "dod2"); sprintf(spline, "dod", "dod2")]);
    verifyTrue(t, ssdot.app.inputLowPassed(node, stream));
    stream = ssdot.homer.parseStream([toOd; sprintf(bandpass, "dod2"); sprintf(spline, "dod3", "dod2"); ...
        sprintf(spline, "dod", "dod3")]);
    verifyTrue(t, ssdot.app.inputLowPassed(node, stream));

    % The filtered variable never reaches dod, or dod is computed again from unfiltered data afterwards.
    concentration = "@ hmrR_OD2Conc dc (dod2,probe ppf %0.1f_%0.1f 6_6";
    stream = ssdot.homer.parseStream([toOd; sprintf(bandpass, "dod2"); concentration]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));
    stream = ssdot.homer.parseStream([toOd; sprintf(bandpass, "dod"); toOd]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));

    % A filtered copy that only supplies a mask (a later input, not the data) leaves dod unfiltered.
    mask = "@ hmrR_MotionCorrectSplineSG dod (dod,dod2 p %0.2f 0.99 FrameSize_sec %d 10 turnon %d 0";
    stream = ssdot.homer.parseStream([toOd; sprintf(bandpass, "dod2"); mask]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));

    % Optical density kept in another variable from the start is still optical data.
    stream = ssdot.homer.parseStream(["@ hmrR_Intensity2OD od (data"; ...
        "@ hmrR_BandpassFilt dod (od hpf %0.3f 0 lpf %0.3f 0.5"]);
    verifyTrue(t, ssdot.app.inputLowPassed(node, stream));

    % A low-pass that Homer3 skips (cutoff above the folding frequency) does not count through an intermediate.
    measured = ssdot.homer.DatasetNode();
    measured.type = 'run';
    measured.acquired = SnirfClass(fullfile(t.TestData.st001, 'sess01', '2025-08-29_001.snirf'));
    stream = ssdot.homer.parseStream([toOd; "@ hmrR_BandpassFilt dod2 (dod hpf %0.3f 0 lpf %0.3f 1000"; ...
        sprintf(spline, "dod", "dod2")]);
    verifyFalse(t, ssdot.app.inputLowPassed(measured, stream));
end

function testLowPassBeforeIntensityToOdCounts(t)
    % The acquired data is optical too: a low-pass on it before hmrR_Intensity2OD reaches dod through the conversion.
    node = ssdot.homer.DatasetNode();
    node.type = 'run';
    bandpass = "@ hmrR_BandpassFilt data (data hpf %0.3f 0 lpf %0.3f 0.5";
    toOd = "@ hmrR_Intensity2OD dod (data";
    stream = ssdot.homer.parseStream([bandpass; toOd]);
    verifyTrue(t, ssdot.app.inputLowPassed(node, stream));

    % Through an intermediate variable that the conversion reads.
    stream = ssdot.homer.parseStream(["@ hmrR_BandpassFilt filtered (data hpf %0.3f 0 lpf %0.3f 0.5"; ...
        "@ hmrR_Intensity2OD dod (filtered"]);
    verifyTrue(t, ssdot.app.inputLowPassed(node, stream));

    % A filter after the conversion has nothing to do with dod, and a high-pass alone does not count.
    stream = ssdot.homer.parseStream([toOd; bandpass]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));
    stream = ssdot.homer.parseStream(["@ hmrR_BandpassFilt data (data hpf %0.3f 0.01 lpf %0.3f 0"; toOd]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));

    % Auxiliary data is not the optical input; a mask built from the filtered data does not pass the status on.
    stream = ssdot.homer.parseStream(["@ hmrR_BandpassFilt data (aux hpf %0.3f 0 lpf %0.3f 0.5"; toOd]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));
    stream = ssdot.homer.parseStream(["@ hmrR_BandpassFilt filtered (data hpf %0.3f 0 lpf %0.3f 0.5"; ...
        "@ hmrR_Intensity2OD dod (data,filtered"]);
    verifyFalse(t, ssdot.app.inputLowPassed(node, stream));

    % A cutoff above the folding frequency is skipped by Homer3, as for the filter on dod.
    measured = ssdot.homer.DatasetNode();
    measured.type = 'run';
    measured.acquired = SnirfClass(fullfile(t.TestData.st001, 'sess01', '2025-08-29_001.snirf'));
    verifyTrue(t, ssdot.app.inputLowPassed(measured, ssdot.homer.parseStream([bandpass; toOd])));
    aboveNyquist = ssdot.homer.parseStream(["@ hmrR_BandpassFilt data (data hpf %0.3f 0 lpf %0.3f 1000"; toOd]);
    verifyFalse(t, ssdot.app.inputLowPassed(measured, aboveNyquist));
end

function testStoredResultsWatchTheSavedStreamFile(t)
    % groupResults.mat holds the stream saved with stored Homer3 results; it is part of a stored run's file list.
    folder = t.TestData.st001;
    stored = ssdot.io.loadDataset(folder).subjs(1).sess(1).runs(1);
    files = ssdot.io.recordingFiles(folder, stored);
    verifyEqual(t, numel(files), 2);
    watched = ssdot.io.recordingFiles(folder, stored, true);
    verifyEqual(t, watched, [files, fullfile(folder, "derivatives", "homer", "groupResults.mat")]);
    verifyTrue(t, all(isfile(watched)));

    % Without that file (or for a recording the app processes) the list is unchanged.
    emptyRoot = string(tempname);
    mkdir(emptyRoot);
    t.addTeardown(@() rmdir(emptyRoot, 's'));
    verifyEqual(t, numel(ssdot.io.recordingFiles(emptyRoot, stored, true)), 2);
    processed = ssdot.homer.DatasetNode();
    processed.file = "recording.snirf";
    verifyEqual(t, ssdot.io.recordingFiles(folder, processed, true), "recording.snirf");
end

function testReloadedRunReadsTheStreamSavedWithItsResults(t)
    % When Homer3 reprocesses an open dataset with another cutoff, the reload must bring the new stored stream.
    folder = t.TestData.st001;
    group = ssdot.io.loadDataset(folder);
    stored = group.subjs(1).sess(1).runs(1);
    verifyTrue(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));

    % The dataset as Homer3 would save it after reprocessing without the low-pass (only the saved stream is simulated).
    reprocessed = ssdot.io.loadDataset(folder);
    saved = reprocessed.subjs(1).sess(1).runs(1);
    index = find(strcmp({saved.procStream.fcalls.name}, 'hmrR_BandpassFilt'));
    names = {saved.procStream.fcalls(index).paramIn.name};
    saved.procStream.fcalls(index).paramIn(strcmp(names, 'lpf')).value = 0;
    saved.acquired = []; % Homer3 does not save the open recording file with the group.
    datasetRoot = string(tempname);
    mkdir(fullfile(datasetRoot, 'derivatives', 'homer'));
    t.addTeardown(@() rmdir(datasetRoot, 's'));
    group = reprocessed; %#ok<NASGU>
    save(fullfile(datasetRoot, 'derivatives', 'homer', 'groupResults.mat'), 'group');

    verifyEqual(t, ssdot.io.reloadRun(datasetRoot, stored), 0);
    verifyFalse(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));

    % A saved stream that cannot be found leaves the recording counted as low-pass filtered.
    missingRoot = string(tempname);
    mkdir(fullfile(missingRoot, 'derivatives', 'homer'));
    t.addTeardown(@() rmdir(missingRoot, 's'));
    verifyEqual(t, ssdot.io.reloadRun(missingRoot, stored), 0);
    verifyTrue(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));

    % So does one that cannot be read; the recording still reloads.
    fid = fopen(fullfile(missingRoot, 'derivatives', 'homer', 'groupResults.mat'), 'w');
    fwrite(fid, 'not a mat file');
    fclose(fid);
    verifyEqual(t, ssdot.io.reloadRun(missingRoot, stored), 0);
    verifyTrue(t, ssdot.app.inputLowPassed(stored, ssdot.homer.defaultStream()));
end
