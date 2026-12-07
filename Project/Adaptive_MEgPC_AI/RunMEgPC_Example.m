% Run this section after your existing MC training and test simulations.
% Requires the variables already created in RunMC_SensitivityAnalysis.m.
pME=3;  % Local total order; usually lower than the global order of 7.
opts=struct();
opts.theta1=0.02;
opts.gamma=0.5;
opts.refineEvery=5;
opts.maxElements=32;
opts.oversample=3;
[Cmatrix,pceData]=FitMEgPC_ToMC(rawData_MC,pME,times,fGP,dInputs,...
    stochasticParam,stochasticParamGP,const,nWorkers,rawData_MC_TEST,opts);

RMSE_Mean=mean(pceData.RMSE,2);
RMSE_Sigma=std(pceData.RMSE,0,2);

figure('Name','ME-gPC adaptive refinement');
subplot(2,1,1); stairs(times,pceData.nElements,'LineWidth',1.5);
grid on; xlabel('Time (s)'); ylabel('Number of elements');
subplot(2,1,2); stem(times,pceData.blockedSplits,'Marker','none');
grid on; xlabel('Time (s)'); ylabel('Blocked splits');

figure('Name','ME-gPC vs MC mean and standard deviation');
for iState=1:const.nStates
    subplot(const.nStates,2,2*iState-1); hold on;
    sf=const.statePlottingSF(iState);
    mc=reshape(rawData_MC_TEST.x(iState,:,:),numel(times),[]);
    plot(times,sf*pceData.mean(iState,:),'b','DisplayName','ME-gPC');
    plot(times,sf*mean(mc,2),'r--','DisplayName','MC test');
    ylabel(const.stateNames{iState}); title('Mean'); grid on;
    if iState==1, legend('Location','best'); end
    subplot(const.nStates,2,2*iState); hold on;
    plot(times,abs(sf)*pceData.sigma(iState,:),'b');
    plot(times,abs(sf)*std(mc,0,2),'r--');
    title('Standard deviation'); grid on;
end

figure('Name','ME-gPC final local coefficients');
for iState=1:const.nStates
    subplot(ceil(const.nStates/2),2,iState);
    Cend=reshape(Cmatrix{end}(:,iState,:),size(Cmatrix{end},1),[]);
    semilogy(abs(Cend),'.'); grid on;
    xlabel('Basis index'); ylabel('|c_i|'); title(const.stateNames{iState});
end

figure('Name','ME-gPC test RMSE');
for iState=1:const.nStates
    subplot(ceil(const.nStates/2),2,iState);
    histogram(abs(const.statePlottingSF(iState))*pceData.RMSE_TEST(iState,:));
    xlabel(const.statePlottingUnits{iState}); title(const.stateNames{iState}); grid on;
end
