function status = reloadRun(datasetRoot, node)
    %RELOADRUN Reread a recording whose files changed on disk; 0 on success, as in Homer3.
    % A recording the app processes is processed again. A stored Homer3 recording gets its derived output
    % and the processing stream saved with it in groupResults.mat, so the stream always describes the data
    % that is read (Homer3 may have reprocessed the dataset with other parameters). When the saved stream
    % cannot be read or found it is cleared, which reads as already low-pass filtered.
    status = node.Load();
    if status ~= 0 || isa(node, 'ssdot.homer.DatasetNode')
        return
    end

    node.procStream.fcalls = [];
    filename = fullfile(datasetRoot, "derivatives", "homer", "groupResults.mat");
    try
        loaded = load(filename, "group");
    catch
        return % Missing or unreadable (for example while Homer3 writes it): the recording itself did load.
    end
    if ~isfield(loaded, "group")
        return
    end
    for group = loaded.group
        saved = findRun(group, node.name);
        if ~isempty(saved)
            node.procStream.fcalls = saved.procStream.fcalls;
            return
        end
    end
end

function run = findRun(node, name)
    % The recording called name in node's subtree; empty when there is none.
    run = [];
    children = ssdot.io.nodeChildren(node);
    if isempty(children)
        if ssdot.io.isRecording(node) && strcmp(node.name, name)
            run = node;
        end
        return
    end
    for child = children
        run = findRun(child, name);
        if ~isempty(run)
            return
        end
    end
end
