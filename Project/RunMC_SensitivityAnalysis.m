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
const.tEnd = 31;
times = 0:const.dT:const.tEnd;

% MC Params
Nmc = 8000; 
NmcTest = 800;
nSamplesPerBin = 10; % For plotting interactive histograms

% PCE Parameters
maxTotalOrderPCE = 3; % (p)
nWorkers = 0; % normally 6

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

% Build smaller test dataset
[xStats_MC_TEST, alphaStats_MC_TEST, rawData_MC_TEST] = MonteCarloFwdUQ(const,NmcTest,controller,...
    stochasticParam, stochasticParamGP, nWorkers);

%% MC Plotting
% % Convergence Plotting
% plotStateMoments(const, times, xStats_MC, alphaStats_MC, 'MC');
% 
% % Plotting State Convergence At End time
% tToPlotConvergenceIdx = find(times == const.tEnd);
% plotConvergenceOfStateMoments(const, tToPlotConvergenceIdx, xStats_MC,...
%                                 alphaStats_MC, Nmc);
% 
% if fPlotSimData
%     plotSimulationResults(rawData_MC.simData,[]);
% end

%% Check Bi-Modality
% plotMC_HistogramsInteractive(const, rawData_MC, nSamplesPerBin);

%% PCE Approximation
[Cmatrix, pceData] = FitPCE_ToMC(rawData_MC, maxTotalOrderPCE, times, fGP, dInputs, ...
                        stochasticParam, stochasticParamGP, const, nWorkers, rawData_MC_TEST);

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

% Plot mean response vs MC
figure('Name','PCE vs MC Mean Response');
for iState = 1:5
    subplot(2,3,iState)
    hold on;
    plot(times, Cmatrix(1,:,iState)*const.statePlottingSF(iState),...
        'b--','DisplayName','PCE C0');
    plot(times, mean(pceData.xEst_TEST(:, :,iState),1)*const.statePlottingSF(iState),...
        'k','DisplayName','PCE Mean');
    plot(times, mean(rawData_MC_TEST.x(iState,:,:),3)*const.statePlottingSF(iState),...
        'r--','DisplayName','MC Mean');
    grid on;
    xlabel('Time (s)')
    ylabel(sprintf('%s (%s)', const.stateNames{iState}, const.statePlottingUnits{iState}));
    title(const.stateNames{iState});
    ax = gca;
    ax.LineWidth = 2;  % Thicker axes
    ax.FontSize = 12;
end
legend();
sgtitle('Comparison of Mean Response from MC and PCE');

%% SOBOL Indices Generations
% [tau] = CalcSobolIdx(Cmatrix, pceData, dInputs);
% 
% figure('Name',sprintf('PCE SOBOL Indices vs Time For Each State - p = %i',maxTotalOrderPCE));
% for iState = 1:const.nStates
%     subplot(2,3,iState);
%     hold on;
%     for inputK = 1:dInputs
%         plot(times, squeeze(tau(inputK,:,iState)), ...
%             'DisplayName',pceData.variableNames{inputK});
%     end
%     grid on;
%     xlabel('Time (s)');
%     ylabel(const.stateNames{iState});
% end
% legend();
% sgtitle(sprintf('PCE SOBOL Indices vs Time For Each State - p = %i',maxTotalOrderPCE));

%% PCE with ME-gPC (AI test)
maxTotalOrderMEgPC=3; 
optsMEgPC = struct();

optsMEgPC.theta1 = 0.02;       % Refinement threshold
optsMEgPC.gamma = 0.5;         % Refinement exponent
optsMEgPC.refineEvery = 5;     % Check every 5 time steps
optsMEgPC.maxElements = 32;    % Maximum number of elements
optsMEgPC.maxDepth = 10;       % Maximum element refinement depth

% Regression requirements
optsMEgPC.oversample = 3;      % Samples per basis function
optsMEgPC.minSamples = 30;     % Minimum samples per child
optsMEgPC.minRcond = 1e-10;    % Conditioning threshold

[Cmatrix_ME, pceData_ME] = FitMEgPC_ToMC(rawData_MC, maxTotalOrderMEgPC, ...
    times, fGP, dInputs, stochasticParam, stochasticParamGP, const, ...
    nWorkers, rawData_MC_TEST, optsMEgPC);

figure('Name', 'ME-gPC Element Refinement');
stairs(times, pceData_ME.nElements, ...
       'LineWidth', 2);
grid on;
xlabel('Time (s)');
ylabel('Number of Elements');
title('Adaptive ME-gPC Refinement vs Time');

figure('Name', 'ME-gPC vs MC Mean Response');
for iState = 1:const.nStates
    subplot(2,3,iState);
    hold on;
    sf = const.statePlottingSF(iState);
    plot(times, ...
         squeeze(mean(rawData_MC.x(iState,:,:),3))*sf, ...
         'r', 'DisplayName', 'MC Mean','LineWidth',3);
    plot(times, pceData_ME.mean(iState,:)*sf, ...
         'b--', 'DisplayName', 'ME-gPC Mean','LineWidth',3);
    plot(times, Cmatrix(1,:,iState)*const.statePlottingSF(iState),...
        'k--','DisplayName','PCE C0','LineWidth',1.5);  
    grid on;
    xlabel('Time (s)');
    ylabel(const.statePlottingUnits{iState});
    title(const.stateNames{iState});
end
legend();
sgtitle('Comparison of ME-gPC and MC Mean Response');

% RMSE
figure('Name',sprintf('RMSE Histograms Training Data - p = %i', maxTotalOrderMEgPC));
for iState = 1:nStates
    subplot(2,3,iState);
    hold on;
    histogram(pceData.RMSE(iState,:)*const.statePlottingSF(iState),...
        'FaceColor','r','EdgeColor','r','FaceAlpha',0.5);
    histogram(pceData_ME.RMSE(iState,:)*const.statePlottingSF(iState),...
        'FaceColor','b','EdgeColor','b','FaceAlpha',0.5);
    grid on;
    xlabel(sprintf('%s (%s)',const.stateNames{iState}, const.statePlottingUnits{iState}))
    ylabel('Counts');
end
legend('PCE','ME-gPC');
sgtitle(sprintf('PCE RMSE Histograms Training Data - p = %i', maxTotalOrderMEgPC));

%% Compressed Sensing Approach
% optsCS = spgSetParms('iterations',5000,'verbosity',0); %,...
%      % 'optTol',1e-9,'bpTol',1e-9);
% 
% sigma = 1E-3; % Saying want within 0.1% error on ||Ax - b||_2 <= sigma*norm(x)
% Pp1 = factorial(dInputs + maxTotalOrderPCE) / (factorial(dInputs)*factorial(maxTotalOrderPCE));
% 
% nStates = const.nStates;
% nTimes = numel(times);
% Cmatrix_L1 = NaN(Pp1, nTimes, nStates);
% 
% % solve system   
% xMatrix = permute(rawData_MC.x, [3,2,1]);
% for iState = 1:nStates
%     fprintf('Running state idx: %i\n', iState)
%     % Treating each time as independent
%     WaitMessage = parfor_wait(nTimes, 'Waitbar', true);
%     parfor (iTime = 1:nTimes, 6)
%         delta = sigma*norm(xMatrix(:,iTime,iState));
%         [Cmatrix_L1(:,iTime,iState), res, gap, info] = ...
%             spg_bpdn(pceData.psiMatrix,xMatrix(:,iTime,iState),delta,optsCS);
% 
%         WaitMessage.Send;  
%     end    
% 
%     WaitMessage.Destroy
% end
% 
% % Plot Ci_L1
% figure('Name',sprintf('Ci Comparison vs Index for End Time of Each State - p = %i', maxTotalOrderPCE));
% for iState = 1:5
%     subplot(2,3,iState)
%     semilogy(abs(Cmatrix(:,end,iState)),'b.');
%     hold on;
%     semilogy(abs(Cmatrix_L1(:,end,iState)),'ro');
%     grid on;
%     xlabel('Index')
%     ylabel('|c_i|');
%     title(const.stateNames{iState});
% end
% legend('Original','L1 Regularization')
% sgtitle(sprintf('Ci vs Index for End Time of Each State - p = %i', maxTotalOrderPCE))
% 
% % Generate RMSE
% RMSE_PCE_L1 = NaN(nStates, Nmc);
% xEst_L1 = NaN(Nmc, nTimes, nStates);
% for iState = 1:nStates
%     xEst_L1(:,:,iState) =  pceData.psiMatrix*Cmatrix_L1(:,:,iState);
%     RMSE_PCE_L1(iState,:) = sqrt(sum((xEst_L1(:,:,iState) - xMatrix(:,:,iState)).^2, 2));
% end
% 
% figure('Name',sprintf('PCE L1 RMSE Histograms - p = %i', maxTotalOrderPCE));
% for iState = 1:nStates
%     subplot(2,3,iState);
%     histogram(RMSE_PCE_L1(iState,:)*const.statePlottingSF(iState));
%     grid on;
%     xlabel(sprintf('%s (%s)',const.stateNames{iState}, const.statePlottingUnits{iState}))
%     ylabel('Counts');
% end
% sgtitle(sprintf('PCE L1 RMSE Histograms - p = %i', maxTotalOrderPCE));
% 
