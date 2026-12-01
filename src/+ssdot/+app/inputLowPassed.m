function lowPassed = inputLowPassed(node, processing)
    %INPUTLOWPASSED Whether a recording's input is already low-pass filtered by its processing.
    % A recording the app processes is filtered by the Settings > Processing stream. A recording with stored
    % Homer3 results is filtered by the stream stored with them. Only a hmrR_BandpassFilt step on the optical
    % data counts, with a positive lpf that Homer3 applies: a cutoff above the folding frequency makes Homer3
    % return the data unfiltered. A high-pass alone is fine. The acquired intensity (data) is optical data too, so
    % a low-pass applied before hmrR_Intensity2OD counts. The filtered data may pass through other variables on
    % its way to dod, the optical density the reconstruction reads, so the stream is followed variable by
    % variable.
    % When a stream cannot be read, the input counts as low-pass filtered (the conservative choice).
    assert(ssdot.io.isRecording(node), 'SSDOT:NotRecording', 'Only a recording has a low-pass filter to check.');
    if isa(node, 'ssdot.homer.DatasetNode')
        lowPassed = lowPassCalls(processing.calls, samplingRate(node));
        return
    end

    calls = [];
    try
        calls = node.procStream.fcalls;
    catch
        % No stored stream: handled below.
    end
    if isempty(calls)
        lowPassed = true;
    else
        lowPassed = lowPassCalls(calls, samplingRate(node));
    end
end

function lowPassed = lowPassCalls(calls, sampleRate)
    %LOWPASSCALLS True when the optical density the reconstruction reads (dod) comes out of a low-pass band-pass.
    % The stream is followed call by call: a variable is low-passed when a qualifying hmrR_BandpassFilt wrote it
    % or when any call wrote it from a low-passed variable, so a filter into an intermediate variable counts when
    % a later step passes it on to dod. Only a call's first input, its data, passes the status on; masks and
    % other inputs do not. A call that writes a variable from unfiltered data clears it.
    folding = sampleRate / 2;
    if isnan(folding)
        folding = Inf; % The sample rate is unknown, so every positive cutoff counts.
    end
    opticalNames = ["data", "dod"]; % the acquired intensity and the optical density
    lowPassedNames = strings(1, 0);
    for call = calls
        inputs = string(call.argIn.Extract());
        outputs = string(outputNames(call.argOut.str));
        isBandpass = strcmp(call.name, 'hmrR_BandpassFilt') && (isempty(inputs) || any(inputs(1) == opticalNames));

        if isBandpass && lowPassApplied(call, folding)
            if isempty(outputs)
                lowPassed = true; % Its output cannot be followed, so assume it reaches dod.
                return;
            end
            filtered = true;
        else
            filtered = ~isempty(inputs) && any(inputs(1) == lowPassedNames); % The first input is the data.
        end
        optical = strcmp(call.name, 'hmrR_Intensity2OD') || (~isempty(inputs) && any(inputs(1) == opticalNames));

        % The outputs take the status of what was computed; a name written again loses its earlier one.
        lowPassedNames = setdiff(lowPassedNames, outputs);
        opticalNames = setdiff(opticalNames, outputs);
        if filtered
            lowPassedNames = union(lowPassedNames, outputs);
        end
        if optical
            opticalNames = union(opticalNames, outputs);
        end
    end
    lowPassed = any(lowPassedNames == "dod");
end

function applied = lowPassApplied(call, folding)
    %LOWPASSAPPLIED Whether a hmrR_BandpassFilt call applies a low-pass; true when its cutoffs cannot be read.
    names = {call.paramIn.name};
    index = find(strcmp(names, 'lpf'), 1);
    if isempty(index)
        applied = true; % The cutoff is unknown.
        return;
    end
    lpf = call.paramIn(index).value;
    index = find(strcmp(names, 'hpf'), 1);
    hpf = 0;
    if ~isempty(index)
        hpf = call.paramIn(index).value;
    end
    if ~isnumeric(lpf) || isempty(lpf) || ~isnumeric(hpf) || isempty(hpf)
        applied = true;
        return;
    end
    % Homer3 skips the whole step when a cutoff exceeds the folding frequency.
    applied = any(lpf > 0) && all(lpf <= folding) && all(hpf <= folding);
end

function names = outputNames(text)
    % "[dod,ylpf]" or "dod" as variable names, the first being the filtered data (as in processRun).
    names = split(strtrim(regexprep(char(text), '[\[\],#]', ' ')));
    names = cellstr(names(strlength(names) > 0))';
end

function sampleRate = samplingRate(node)
    %SAMPLINGRATE The sample rate of a recording's SNIRF data in Hz; NaN when it cannot be read.
    sampleRate = NaN;
    try
        time = node.acquired.data(1).GetTime();
        if numel(time) > 1
            sampleRate = 1 / (time(2) - time(1)); % The first interval, as Homer3 takes it.
        end
    catch
        % No data loaded: the rate stays unknown.
    end
end
