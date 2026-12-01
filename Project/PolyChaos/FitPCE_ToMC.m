function [Cmatrix, pceData] = FitPCE_ToMC(rawData_MC, p, times, fGP, d, ...
                        stochasticParam, stochasticParamGP, const, nWorkers, ...
                        rawData_MC_TEST)
    %{
        Fits a PCE to MC results.
        Solves a LSQ problem to fit psiMatrix*Cmatrix = x

        Assumptions:
            - Uniform random variables only
            - Using legendre polynomial basis functions

        Inputs:
            rawData_MC = structure with MC data for processing
            p = total order of the PCE basis    
            fGP = if true a gaussian process was also used, so need to process
            this separately
            d = dimension of random inputs
            stochasticParam = struct with stochastic input parameters
            stochasticParamGP = struct with GP parameters for CM_alpha
            const = model params struct
            nWorkers = number of parfor workers

    %}

    %% Setup Vars
    nTimes = numel(times);
    N = numel(rawData_MC.simData); % Number of simulations available
    Ntest = numel(rawData_MC_TEST.simData);
    nStates = const.nStates;

    % Total basis functions
    P = factorial(p+d)/(factorial(p)*factorial(d)) - 1;

    % Storage Vessels
    Cmatrix = NaN(P+1, nTimes, nStates);
    RMSE_PCE = NaN(nStates, N);
    RMSE_PCE_TEST = NaN(nStates, Ntest);
    xEst = NaN(N, nTimes, nStates);
    xEst_TEST = NaN(Ntest, nTimes, nStates);
    psiMatrix = NaN(N, P+1);
    psiMatrix_TEST = NaN(Ntest, P+1);

    %% Get Input Variables
    % Standard Uniform Variables    
    [yNorm, ~, variableNames] = GetNormalizedStdVariables(rawData_MC,...
                            stochasticParam);

    [yNorm_TEST, ~, ~] = GetNormalizedStdVariables(rawData_MC_TEST,...
                            stochasticParam);

    % Handle Gaussian Process Variables
    if fGP
        % assuming GP takes uses uniform random variables
        % assuming only a single GP present (CM_alpha)
        [yNormGP] = GetNormalizedGPVariables(rawData_MC, stochasticParamGP);
        [yNormGP_TEST] = GetNormalizedGPVariables(rawData_MC_TEST, stochasticParamGP);

        % Make super Y
        yNorm = vertcat(yNorm, yNormGP);
        yNorm_TEST = vertcat(yNorm_TEST, yNormGP_TEST);


        % Append Var Name
        for iGP = 1:size(yNormGP, 1)
            variableNames{end+1} = sprintf('Cm_{alpha} GP - Y_{%i}', iGP);
        end
    end
    
    %% Reshape State Matrix
    % Re-order raw states to be: N x nTimes x nStates
    xMatrix = permute(rawData_MC.x, [3,2,1]);
    xMatrix_TEST = permute(rawData_MC_TEST.x, [3,2,1]);

    %% Build psiMatrix once for all states
    %{ 
        This is very expensive to call BuildPC_LegendreBasis due to call to
        LegendrePoly(). Could maybe improve this, for now parfor this
        motherfucker. Definitely could pass this in as a full size y
        vector.
    %}
    [validBasisCombos] = GetValidPC_BasisOptions(d,p);
    
    WaitMessage = parfor_wait(N, 'Waitbar', true);
    parfor (iMC = 1:N, nWorkers)
        psiMatrix(iMC,:) = BuildPC_LegendreBasis(yNorm(:,iMC), validBasisCombos);
        WaitMessage.Send;
    end
    WaitMessage.Destroy

    % Build test matrix
    for iMC = 1:Ntest
        psiMatrix_TEST(iMC,:) = BuildPC_LegendreBasis(yNorm_TEST(:,iMC), validBasisCombos);
    end
    
    %% Solve System for each state across all times
    psiInv = pinv(psiMatrix);
    for iState = 1:nStates
        Cmatrix(:,:,iState) = psiInv * xMatrix(:,:,iState);
        
        % Estimated value and RMSE calculation
        xEst(:,:,iState) =  psiMatrix*Cmatrix(:,:,iState);
        RMSE_PCE(iState,:) = sqrt(sum((xEst(:,:,iState) - xMatrix(:,:,iState)).^2, 2)/nTimes);

        % Test data
        xEst_TEST(:,:,iState) =  psiMatrix_TEST*Cmatrix(:,:,iState);
        RMSE_PCE_TEST(iState,:) = sqrt(sum((xEst_TEST(:,:,iState) - xMatrix_TEST(:,:,iState)).^2, 2)/nTimes);
    end
    
    %% Plotting - Checking how good the solution is
    figure('Name',sprintf('PCE RMSE Histograms Training Data - p = %i', p));
    for iState = 1:nStates
        subplot(2,3,iState);
        histogram(RMSE_PCE(iState,:)*const.statePlottingSF(iState));
        grid on;
        xlabel(sprintf('%s (%s)',const.stateNames{iState}, const.statePlottingUnits{iState}))
        ylabel('Counts');
    end
    sgtitle(sprintf('PCE RMSE Histograms Training Data - p = %i', p));

    figure('Name',sprintf('PCE RMSE Histograms Test Data - p = %i', p));
    for iState = 1:nStates
        subplot(2,3,iState);
        histogram(RMSE_PCE_TEST(iState,:)*const.statePlottingSF(iState));
        grid on;
        xlabel(sprintf('%s (%s)',const.stateNames{iState}, const.statePlottingUnits{iState}))
        ylabel('Counts');
    end
    sgtitle(sprintf('PCE RMSE Histograms Test Data - p = %i', p));

    %% Save Relevant Data
    pceData = struct();
    pceData.psiMatrix = psiMatrix;
    pceData.xEst = permute(xEst, [3, 2, 1]); % Reshape to standard simData.x format
    pceData.RMSE = RMSE_PCE;
    pceData.basisOrders_jk = validBasisCombos; % This is the order of each univariate poly
    pceData.variableNames = variableNames;
    pceData.yNorm = yNorm;
    pceData.xEst_TEST = xEst_TEST;
    pceData.RMSE_TEST = RMSE_PCE_TEST;
    pceData.psiMatrix_TEST = psiMatrix_TEST;
    pceData.yNorm_TEST = yNorm_TEST;


end

