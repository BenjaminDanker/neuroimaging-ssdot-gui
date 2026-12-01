function samples = arMinimumSamples(maxOrder)
    %ARMINIMUMSAMPLES The fewest samples a series needs for an AR fit of order up to maxOrder (default 20).
    % arFilter scores every order on the samples maxOrder+1..T and needs more of them than maxOrder.
    % The whitened system drops the same first maxOrder samples, so this is also what it needs.
    if nargin < 1 || isempty(maxOrder)
        maxOrder = 20;
    end
    samples = 2*maxOrder + 1;
end
