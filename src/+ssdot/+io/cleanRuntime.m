function report = cleanRuntime(paths, nowValue)
    %CLEANRUNTIME Retain owned results <=7 days/2 GiB, Homer3 processing <=30 days/2 GiB, temporary <=1 day,
    % logs <=30 days/100.
    % Empty Homer History logs of finished MATLAB processes carry nothing and are removed at once.
    % Never inspect/delete input folders, session exports, validation or simulation output.
    if nargin < 2
        nowValue = now;
    end
    report = struct('removed', 0, 'bytes', 0);
    report = cleanFolder(paths.cache, 'ssdot-result-v2-*.mat', 7, 2*2^30, Inf, nowValue, report, false);
    % Processing a recording with Homer3 takes seconds to minutes, so its results are kept longer.
    report = cleanFolder(paths.cache, 'ssdot-homer-v1-*.mat', 30, 2*2^30, Inf, nowValue, report, false);
    report = cleanFolder(paths.temporary, 'ssdot-tmp-*.mat', 1, Inf, Inf, nowValue, report, false);
    report = cleanFolder(paths.logs, 'History_*.log', 30, Inf, 100, nowValue, report, true);
end

function report = cleanFolder(folder, pattern, maxAgeDays, maxBytes, maxFiles, nowValue, report, isProcessLog)
    % Newest files are retained first; older ones are removed once any limit is exceeded.
    files = dir(fullfile(folder, pattern));
    [~, newestFirst] = sort([files.datenum], 'descend');
    files = files(newestFirst);

    totalBytes = 0;
    for index = 1:numel(files)
        file = files(index);
        totalBytes = totalBytes + file.bytes;
        retained = nowValue - file.datenum <= maxAgeDays && totalBytes <= maxBytes && index <= maxFiles;
        emptyLog = isProcessLog && file.bytes == 0;
        if retained && ~emptyLog
            continue;
        end
        % A running MATLAB process still writes its log.
        if isProcessLog && isProcessRunning(sscanf(file.name, 'History_%d'))
            continue;
        end

        try
            delete(fullfile(file.folder, file.name));
            report.removed = report.removed + 1;
            report.bytes = report.bytes + file.bytes;
        catch
            % Locked files remain; cleanup must not break application startup.
        end
    end
end

function running = isProcessRunning(processId)
    if ~isscalar(processId) || processId <= 0
        running = false;
        return;
    end
    if ~ispc
        % Signal 0 only asks whether the process exists. Only "No such process" counts as finished;
        % a permission error or a failed probe keeps the log.
        [~, output] = system(sprintf('/bin/sh -c ''LC_ALL=C kill -0 %d 2>&1''', processId));
        running = ~contains(output, 'No such process');
        return;
    end
    try
        System.Diagnostics.Process.GetProcessById(processId);
        running = true;
    catch
        running = false;
    end
end
