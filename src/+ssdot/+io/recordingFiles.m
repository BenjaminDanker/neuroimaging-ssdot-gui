function files = recordingFiles(datasetRoot, node, includeSavedStream)
    %RECORDINGFILES Physical acquired and processed files for one Homer run.
    % A recording processed by the app has only its SNIRF file; its processing is tracked by stream. With
    % includeSavedStream, a stored Homer3 recording also lists groupResults.mat (when it exists), which holds the
    % processing stream saved with its results and which Homer3 may rewrite without touching the recording.
    if nargin < 3
        includeSavedStream = false;
    end
    if isa(node, 'ssdot.homer.DatasetNode')
        files = string(node.file);
        return
    end
    derived = string([node.path node.GetOutputFilename()]);
    if ~endsWith(derived, '.mat')
        derived = derived + ".mat";
    end
    files = [fullfile(datasetRoot, string(node.name)), derived];

    savedStream = fullfile(datasetRoot, "derivatives", "homer", "groupResults.mat");
    if includeSavedStream && isfile(savedStream)
        files(end + 1) = savedStream;
    end
end
