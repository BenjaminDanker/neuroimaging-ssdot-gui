function applied = bandpassApplied(stream)
    %BANDPASSAPPLIED Whether a processing stream band-pass filters the data.
    % True when a hmrR_BandpassFilt step has an hpf or lpf above zero. Homer3 skips a cutoff of zero, so setting
    % both to 0 in Settings > Processing turns the step off.
    applied = false;
    for call = stream.calls
        if ~strcmp(call.name, 'hmrR_BandpassFilt')
            continue;
        end
        for parameter = call.paramIn
            if any(strcmp(parameter.name, {'hpf', 'lpf'})) && any(parameter.value > 0)
                applied = true;
                return;
            end
        end
    end
end
