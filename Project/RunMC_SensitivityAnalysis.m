%{
    This script focuses on MC results ONLY.
        
    Objectives:
        1. Generates MC simulations of the trajectory.
        2. Generates PCE approximation of the system dynamics.
        3. Calculats the SOBOL indices of the MC solution using PCE
        approximation.    

    Assumptions:
        - All input variables are drawn from uniform distributions.
%}
Startup();

% Fix rng
rng(11142026,'twister');

%% Configuration
const = ModelParams(); % Baseline Parameters
controller =  @(t,x,const) AlphaController(t, x, const, @(t) getReferenceAlpha(t));
times = 0:const.dT:const.tEnd;

% MC Params
Nmc = 50000; 
nSamplesPerBin = 100; % For plotting interactive histograms

% PCE Parameters
maxTotalOrderPCE = 7; % (p)
nWorkers = 6; % normally 6

% Random Variables Options: 'static-Cmalpha-wIC', 'Cmalpha-GP-staticMean'
inputVarianceMode = 'Cmalpha-GP-staticMean'; 

% Plotting
fPlotSimData = false; % Enables/disables plotting of all trajectories from MC

%% Build Random Inputs
[stochasticParam, stochasticParamGP, fGP] = ...
    ForwardUqPerturbationVars(inputVarianceMode, const);
dInputs = numel(stochasticParam);

if fGP
    [dKLE, dataKLE] = GetTruncatedKLE(stochasticParamGP);
    dInputs = dInputs + dKLE;
    stochasticParamGP.dataKLE = dataKLE;
end

%% Run MC
[xStats_MC, alphaStats_MC, rawData_MC] = MonteCarloFwdUQ(const,Nmc,controller,...
    stochasticParam, stochasticParamGP, nWorkers);

%% MC Plotting
% Convergence Plotting
plotStateMoments(const, times, xStats_MC, alphaStats_MC, 'MC');

% Plotting State Convergence At End time
tToPlotConvergenceIdx = find(times == const.tEnd);
plotConvergenceOfStateMoments(const, tToPlotConvergenceIdx, xStats_MC,...
                                alphaStats_MC, Nmc);

if fPlotSimData
    plotSimulationResults(rawData_MC.simData,[]);
end

%% Check Bi-Modality
plotMC_HistogramsInteractive(const, rawData_MC, nSamplesPerBin);

%% PCE Approximation
[Cmatrix, pceData] = FitPCE_ToMC(rawData_MC, maxTotalOrderPCE, times, fGP, dInputs, ...
                        stochasticParam, stochasticParamGP, const, nWorkers);

RMSE_Mean = mean(pceData.RMSE, 2);
RMSE_Sigma = var(pceData.RMSE, 0, 2).^0.5;

figure('Name',sprintf('Ci vs Index for End Time of Each State - p = %i', maxTotalOrderPCE));
for iState = 1:5
    subplot(2,3,iState)
    semilogy(abs(Cmatrix(:,end,iState)),'.');
    grid on;
    xlabel('Index')
    ylabel('|c_i|');
    title(const.stateNames{iState});
end
sgtitle(sprintf('Ci vs Index for End Time of Each State - p = %i', maxTotalOrderPCE))

% %% TODO - maybe compare PCE mean and variance estimates with MC response?

%% SOBOL Indices Generations
[tau] = CalcSobolIdx(Cmatrix, pceData, dInputs);

figure('Name',sprintf('PCE SOBOL Indices vs Time For Each State - p = %i',maxTotalOrderPCE));
for iState = 1:const.nStates
    subplot(2,3,iState);
    hold on;
    for inputK = 1:dInputs
        plot(times, squeeze(tau(inputK,:,iState)), ...
            'DisplayName',pceData.variableNames{inputK});
    end
    grid on;
    xlabel('Time (s)');
    ylabel(const.stateNames{iState});
end
legend();
sgtitle(sprintf('PCE SOBOL Indices vs Time For Each State - p = %i',maxTotalOrderPCE));

%% Compressed Sensing Approach
opts = spgSetParms('iterations',5000,'verbosity',0); %,...
     % 'optTol',1e-9,'bpTol',1e-9);

sigma = 1E-3; % Saying want within 0.1% error on ||Ax - b||_2 <= sigma*norm(x)
Pp1 = factorial(dInputs + maxTotalOrderPCE) / (factorial(dInputs)*factorial(maxTotalOrderPCE));

nStates = const.nStates;
nTimes = numel(times);
Cmatrix_L1 = NaN(Pp1, nTimes, nStates);

% solve system   
xMatrix = permute(rawData_MC.x, [3,2,1]);
for iState = 1:nStates
    fprintf('Running state idx: %i\n', iState)
    % Treating each time as independent
    WaitMessage = parfor_wait(nTimes, 'Waitbar', true);
    parfor (iTime = 1:nTimes, 6)
        delta = sigma*norm(xMatrix(:,iTime,iState));
        [Cmatrix_L1(:,iTime,iState), res, gap, info] = ...
            spg_bpdn(pceData.psiMatrix,xMatrix(:,iTime,iState),delta,opts);
              
        WaitMessage.Send;  
    end    

    WaitMessage.Destroy
end

% Plot Ci_L1
figure('Name',sprintf('Ci Comparison vs Index for End Time of Each State - p = %i', maxTotalOrderPCE));
for iState = 1:5
    subplot(2,3,iState)
    semilogy(abs(Cmatrix(:,end,iState)),'b.');
    hold on;
    semilogy(abs(Cmatrix_L1(:,end,iState)),'ro');
    grid on;
    xlabel('Index')
    ylabel('|c_i|');
    title(const.stateNames{iState});
end
legend('Original','L1 Regularization')
sgtitle(sprintf('Ci vs Index for End Time of Each State - p = %i', maxTotalOrderPCE))

% Generate RMSE
RMSE_PCE_L1 = NaN(nStates, Nmc);
xEst_L1 = NaN(Nmc, nTimes, nStates);
for iState = 1:nStates
    xEst_L1(:,:,iState) =  pceData.psiMatrix*Cmatrix_L1(:,:,iState);
    RMSE_PCE_L1(iState,:) = sqrt(sum((xEst_L1(:,:,iState) - xMatrix(:,:,iState)).^2, 2));
end

figure('Name',sprintf('PCE L1 RMSE Histograms - p = %i', maxTotalOrderPCE));
for iState = 1:nStates
    subplot(2,3,iState);
    histogram(RMSE_PCE_L1(iState,:)*const.statePlottingSF(iState));
    grid on;
    xlabel(sprintf('%s (%s)',const.stateNames{iState}, const.statePlottingUnits{iState}))
    ylabel('Counts');
end
sgtitle(sprintf('PCE L1 RMSE Histograms - p = %i', maxTotalOrderPCE));

