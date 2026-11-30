function [Cmatrix, basisFuncs, eofData] = EOF_Analysis(rawData_MC, ...
                                maxNumberModes, times, fGP, dInputs, ...
                        stochasticParam, stochasticParamGP, const, nWorkers)

    %% Common Stuff
    nTimes = numel(times);
    N = numel(rawData_MC.simData); % Number of simulations available
    nStates = const.nStates;

    % Re-order raw states to be: N x nTimes x nStates
    xMatrix = permute(rawData_MC.x, [3,2,1]);
    
    eofData = struct();
    meanPerTime = NaN(1,nTimes,nStates);
    xMeansRemoved = NaN(N,nTimes,nStates);

    %% Decompose states into empirical basis functions
    % Remove mean per time
    for iState = 1:nStates
        meanPerTime(:,iState) = mean(xMatrix(:,:,iState),1);
        xMeansRemoved(:,:,iState) = xMatrix - meanPerTime(:,iState);
        
        % SVD
        [U, S, V] = svd(xMeansRemoved(:,:,iState)','econ'); % U = PCTS, V = LV' 
        lambda = diag(S'*S); % Lambda is the std dev
        lambdaContrib = lambda / sum(lambda);
        eofData.lambdaContributionPercent = lambdaContrib*100;
    
        % Put the units into the temporal dimension
        PCTS = U*V; 
        LV = S;      

        % Find the mean of the spatial component (basis vectors in y) and
        % normalize to be unity (e.g. orthornomal basis vectors)
        LV_means = mean(LV);

        nModes = size(LV,1);
        for iMode = 1:nModes
            PCTS(:,iMode) = PCTS(:,iMode) * LV_means(iMode);     
            LV(iMode,:) = LV(iMode,:) / LV_means(iMode); % normalise to 1
        end

    end

    eofData.meanPerTime = meanPerTime;

    


    Cmatrix = NaN(maxNumberModes, nTimes, nStates);
    RMSE_PCE = NaN(nStates, N);
    xEst = NaN(N, nTimes, nStates);
    psiMatrix = NaN(N, maxNumberModes);

end