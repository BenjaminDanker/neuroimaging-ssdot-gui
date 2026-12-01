function config = paperConfig()
    %PAPERCONFIG The app defaults with the inverse settings of Gao et al. (2023): one image penalty (penaltyScaling
    % "image") and white noise (noiseModel "white"). Use it to reproduce the paper or compare against it;
    % defaultConfig turns adopted improvements on.
    config = ssdot.app.defaultConfig();
    config.penaltyScaling = "image";
    config.noiseModel = "white";
end
