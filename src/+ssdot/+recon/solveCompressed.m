function [coefficientRow, normalVector, normalMatrix, diagnostics] = solveCompressed(system, config, progress)
    %SOLVECOMPRESSED Same regularization objective using a smaller direct dual system.
    % Minimizes ||[imageDesign nuisanceDesign]*x - response||^2 + imagePenalty*||x_image||^2
    % + nuisancePenalty*||x_nuisance||^2 in the compressed coordinates; regularization 3 is truncated SVD
    % instead. coefficientRow is a row vector.
    % penaltyScaling "block" replaces the single imagePenalty by one per brain or scalp image column block.
    if nargin < 3 || isempty(progress)
        progress = @(varargin) [];
    end
    device = ssdot.recon.resolveDevice(config.device);

    blockScaling = isfield(config, 'penaltyScaling') && string(config.penaltyScaling) == "block";
    if blockScaling
        assert(config.regularization ~= 3, 'SSDOT:PenaltyScaling', ...
            'Block penalty scaling is not supported with Truncated SVD. Choose Standard or Noise weighted.');
        assert(isfield(system, 'brainImageColumns'), 'SSDOT:PenaltyScaling', ...
            'Block penalty scaling needs the brain image column count from compressDesign.');
    end

    imageDesign = system.image;
    nuisanceDesign = system.nuisance;
    response = system.response;
    nImage = size(imageDesign, 2);
    nNuisance = size(nuisanceDesign, 2);
    nColumns = nImage + nNuisance;

    normalVector = [imageDesign'*response; nuisanceDesign'*response];
    normalMatrix = [];
    limit = 64*2^20; % Bytes; larger normal matrices are not retained.
    if isfield(config, 'normalMatrixLimitBytes')
        limit = config.normalMatrixLimitBytes;
    end
    if 8*nColumns^2 <= limit
        design = [imageDesign nuisanceDesign];
        normalMatrix = design'*design;
    end

    if strcmp(device, 'gpu')
        imageDesign = gpuArray(imageDesign);
        nuisanceDesign = gpuArray(nuisanceDesign);
        response = gpuArray(response);
    end

    progress("Regularization scale", 0, 0);
    [imageScale, nuisanceScale, imagePenalty, nuisancePenalty] = ...
        penaltyWeights(imageDesign, nuisanceDesign, config, system);
    if config.regularization == 3
        [coefficients, dualRows] = ...
            truncatedSvdSolve(imageDesign, nuisanceDesign, response, config.alpha, progress);
        penalties = zeros(nColumns, 1);
    else
        % imagePenalty is a scalar, or one value per image column for block scaling.
        solverImagePenalty = imagePenalty;
        if blockScaling && config.alpha > 0
            % Image columns that are exactly zero (a block without sensitivity) have zero coefficients for any
            % positive penalty. A unit penalty keeps the factorized system definite; imagePenalty is still reported.
            silentColumns = ~toCpu(any(imageDesign, 1))';
            solverImagePenalty(silentColumns) = 1;
        end

        imageColumnPenalties = solverImagePenalty;
        if isscalar(solverImagePenalty)
            imageColumnPenalties = solverImagePenalty*ones(nImage, 1);
        end
        penalties = [imageColumnPenalties; nuisancePenalty*ones(nNuisance, 1)];

        progress("Direct regularized solve", 0, 0);
        % Each branch solves the same penalized problem; they differ in which system is factorized.
        % Zero image penalties (an explicit zero alpha, or a block penalty that underflowed) use the normal
        % equations, which need no division by the penalty.
        if any(imageColumnPenalties == 0)
            [coefficients, dualRows] = normalEquationSolve(imageDesign, nuisanceDesign, response, penalties);
        elseif nuisancePenalty == 0 && nNuisance > 0
            [coefficients, dualRows] = nuisanceEliminationSolve(imageDesign, nuisanceDesign, response, ...
                solverImagePenalty, progress);
        else
            [coefficients, dualRows] = dualSolve(imageDesign, nuisanceDesign, response, penalties, progress);
        end
    end
    coefficients = toCpu(coefficients);
    coefficientRow = coefficients';

    % Evaluate the solution with the CPU copies of the compressed system.
    residual = system.image*coefficients(1:nImage) + system.nuisance*coefficients(nImage+1:end) - system.response;
    objective = sum(residual.^2) + system.orthogonalResidualEnergy + sum(penalties.*coefficients.^2);
    objectiveGradient = [system.image'*residual; system.nuisance'*residual] + penalties.*coefficients;
    relativeNormalResidual = norm(objectiveGradient)/max(norm(normalVector), realmin);

    diagnostics = struct('backend', "exact-temporal-QR/dual", 'precision', "double", 'device', string(device), ...
        'originalRows', system.originalRows, 'compressedRows', numel(system.response), 'dualRows', dualRows, ...
        'imageColumns', nImage, 'nuisanceColumns', nNuisance, 'temporalDimensions', system.temporalDimensions, ...
        'subspaceResidual', system.subspaceResidual, ...
        'imageSpectralScale', imageScale, 'nuisanceSpectralScale', nuisanceScale, ...
        'imagePenalty', imagePenalty, 'nuisancePenalty', nuisancePenalty, ...
        'normalMatrixRetained', ~isempty(normalMatrix), ...
        'objective', objective, 'relativeNormalResidual', relativeNormalResidual);
    progress("Direct regularized solve", 1, 1);
end

function [imageScale, nuisanceScale, imagePenalty, nuisancePenalty] = penaltyWeights( ...
        imageDesign, nuisanceDesign, config, system)
    % alpha (and beta) are relative to the largest eigenvalue of the corresponding Gram matrix.
    % Block scaling uses the brain and scalp image Gram matrices separately, so imagePenalty is then a
    % column vector with one value per image column (brain columns first); imageScale holds [brain; scalp].
    if config.regularization == 3
        imageScale = 0;
        nuisanceScale = 0;
        imagePenalty = 0;
        nuisancePenalty = 0;
        return
    end

    if isfield(config, 'fixedPenalties')
        % Penalties fixed by an earlier solve of the same problem (the AR-IRLS reweighting passes keep those of
        % their first scaled fit): used as given, and not recomputed from this system.
        fixed = config.fixedPenalties;
        imageScale = fixed.imageScale;
        nuisanceScale = fixed.nuisanceScale;
        imagePenalty = fixed.image;
        nuisancePenalty = fixed.nuisance;
        return
    end

    % Nuisance penalty: beta times the nuisance Gram scale, or alpha times the joint scale without beta.
    if isfield(config, 'beta')
        nuisanceScale = 0;
        if config.beta ~= 0
            nuisanceScale = spectralScale(nuisanceDesign);
        end
        nuisancePenalty = config.beta*nuisanceScale;
    else
        nuisanceScale = spectralScale([imageDesign nuisanceDesign]);
        nuisancePenalty = config.alpha*nuisanceScale;
    end

    % Image penalty.
    if isfield(config, 'penaltyScaling') && string(config.penaltyScaling) == "block"
        brainColumns = system.brainImageColumns;
        scalpColumns = size(imageDesign, 2) - brainColumns;
        brainScale = spectralScale(imageDesign(:, 1:brainColumns));
        scalpScale = spectralScale(imageDesign(:, brainColumns + 1:end));
        imageScale = [brainScale; scalpScale];
        imagePenalty = config.alpha*[brainScale*ones(brainColumns, 1); scalpScale*ones(scalpColumns, 1)];
    elseif isfield(config, 'beta')
        imageScale = spectralScale(imageDesign);
        imagePenalty = config.alpha*imageScale;
    else
        imageScale = nuisanceScale;
        imagePenalty = config.alpha*imageScale;
    end
end

function [coefficients, dualRows] = truncatedSvdSolve(Hi, N, y, alpha, progress)
    % Keep singular values above alpha times the largest.
    progress("Compressed truncated SVD", 0, 0);
    [U, S, V] = svd([Hi N], 'econ');
    singular = diag(S);
    keep = singular > alpha*max(singular);
    coefficients = V(:, keep)*((U(:, keep)'*y)./singular(keep));
    dualRows = 0;
end

function [coefficients, dualRows] = normalEquationSolve(Hi, N, y, penalties)
    % Preserve the original normal-equation solve for an explicit zero image penalty.
    design = [Hi N];
    nColumns = size(design, 2);
    normal = design'*design;
    normal(1:nColumns+1:end) = normal(1:nColumns+1:end) + penalties';
    coefficients = normal\(design'*y);
    dualRows = nColumns;
end

function [coefficients, dualRows] = nuisanceEliminationSolve( ...
        imageDesign, nuisanceDesign, response, imagePenalty, progress)
    % An orthogonal complement eliminates unpenalized nuisance coefficients exactly.
    % imagePenalty is a scalar, or one image penalty per column (block scaling).
    nNuisance = size(nuisanceDesign, 2);
    [Q, R] = qr(nuisanceDesign);
    triangular = R(1:nNuisance, :);
    assert(rcond(toCpu(triangular)) > eps*max(size(nuisanceDesign)), 'SSDOT:NuisanceRank', ...
        'Nuisance regressors are numerically rank deficient. No rank truncation or penalty change was applied.');
    progress("Nuisance QR complete", 0, 0);

    % Image coefficients from the ridge problem projected away from the nuisance span.
    projected = Q(:, nNuisance+1:end)'*imageDesign;
    target = Q(:, nNuisance+1:end)'*response;
    if size(projected, 2) < size(projected, 1)
        % Fewer image columns than rows: solve the primal system.
        dualRows = size(projected, 2);
        gram = projected'*projected;
        gram(1:dualRows+1:end) = gram(1:dualRows+1:end) + imagePenalty';
        imageCoefficients = positiveSolve(gram, projected'*target, progress);
    elseif isscalar(imagePenalty)
        % One shared penalty: solve the dual system directly.
        dualRows = size(projected, 1);
        gram = projected*projected';
        gram(1:dualRows+1:end) = gram(1:dualRows+1:end) + imagePenalty;
        z = positiveSolve(gram, target, progress);
        imageCoefficients = projected'*z;
    else
        % Per-column penalties: the scaled dual system has unit penalty (see dualSolve).
        dualRows = size(projected, 1);
        [imageCoefficients, ~] = dualSolve(projected, zeros(dualRows, 0), target, imagePenalty, progress);
    end

    % Nuisance coefficients by back substitution against the image fit.
    nuisanceCoefficients = triangular\(Q(:, 1:nNuisance)'*(response - imageDesign*imageCoefficients));
    coefficients = [imageCoefficients; nuisanceCoefficients];
end

function [coefficients, dualRows] = dualSolve(Hi, N, y, penalties, progress)
    % Scaling columns by 1/sqrt(penalty) turns the problem into a unit-penalty dual system.
    scaled = [Hi N]./sqrt(penalties)';
    dualRows = size(scaled, 1);
    gram = scaled*scaled';
    gram(1:dualRows+1:end) = gram(1:dualRows+1:end) + 1;
    z = positiveSolve(gram, y, progress);
    coefficients = (scaled'*z)./sqrt(penalties);
end

function value = spectralScale(matrix)
    % Largest eigenvalue of the smaller Gram matrix of matrix.
    if isempty(matrix)
        value = 0;
        return
    end
    if size(matrix, 2) < size(matrix, 1)
        gram = toCpu(matrix'*matrix);
    else
        gram = toCpu(matrix*matrix');
    end
    gram = (gram + gram')/2;
    if size(gram, 1) <= 2
        value = max(eig(gram));
    else
        value = eigs(gram, 1, 'largestreal');
    end
end

function result = positiveSolve(matrix, rhs, progress)
    matrix = (matrix + matrix')/2;
    [factor, status] = chol(matrix, 'lower');
    assert(status == 0, 'SSDOT:InverseCondition', ...
        'The regularized dual matrix is not numerically positive definite. No damping was added.');
    progress("Inverse factorization complete", 0, 0);
    result = factor'\(factor\rhs);
end

function value = toCpu(value)
    if isa(value, 'gpuArray')
        value = gather(value);
    end
end
