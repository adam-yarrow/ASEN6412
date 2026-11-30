% [y, w] = spquad(3,3);
% 
% nTimes = 10;
% nStates = 2;
% N = numel(w);
% 
% yInterp = y;
% fVals = randn(nTimes, nStates, N);
% 
% fInterp = LagrangeInterpND(yInterp, fVals, y);
% 
% fError = norm(fInterp(:) - fVals(:)) / norm(fVals(:));

%% Assuming ran RunForwardUQ.m for now (will move into their too)

% normalize input variables
[yNormMC, ~, ~] = GetNormalizedStdVariables(rawData_MC,...
                        stochasticParam);
[yNormGP_MC] = GetNormalizedGPVariables(rawData_MC, stochasticParamGP);
yNormMC = vertcat(yNormMC, yNormGP_MC); yNormMC = yNormMC';

% SC normalized
[yNormSC, ~, ~] = GetNormalizedStdVariables(rawData_SC,...
                        stochasticParam);
[yNormGP_SC] = GetNormalizedGPVariables(rawData_SC, stochasticParamGP);
yNormSC = vertcat(yNormSC, yNormGP_SC'); yNormSC = yNormSC';

% GOAL: If can recreate MC runs with lagrange interp accurately then dodgy
% hack is working
%% interp
% 
% xInterpMCfromSC = LagrangeInterpND(yNormMC, rawData_SC.x, yNormSC);

range = [-ones(dInputs,1), ones(dInputs,1)];  

% Handle accepts d args; scalars (default) or column vectors (vectorized)
iState = 1;
iTime = 100;
fh = @(varargin) lookupF(yNormSC, rawData_SC.x, [varargin{:}], iState, iTime);

opts = spset('Vectorized','on', ...
             'GridType','Clenshaw-Curtis', ...
             'MinDepth',levelSCC, 'MaxDepth',levelSCC);   % fixed level, no adaptivity

z = spvals(fh, dInputs, range, opts);

% Interpolate at new points (each argument is an M x 1 vector)
fi = spinterp(z, yNormMC(:,1), yNormMC(:,2),yNormMC(:,3),yNormMC(:,4),yNormMC(:,5),yNormMC(:,6));

function out = lookupF(Y, f, X, iState, iTime)
    [tf, loc] = ismembertol(X, Y, 1e-10, 'ByRows', true);
    if ~all(tf)
        error('spinterp requested points not in your data.');
    end
    out = f(iState,iTime,loc);
end

% errors
xError = sqrt(sum((xInterpMCfromSC - rawData_MC.x).^2, 3));

figure();
idxToPlot = 100;
for i = 1:5
    subplot(2,3,i)
    hold on;
    % plot(times, xError(i,:));
    plot(times, rawData_MC.x(i,:,idxToPlot),'DisplayName','Truth MC');
    plot(times, xInterpMCfromSC(i,:,idxToPlot),'DisplayName','Interped');
    grid on;
    xlabel('Time (s)');
    ylabel(const.stateNames{i});
end
legend();

figure();
for i = 1:5
    subplot(2,3,i)
    hold on;
    plot(times, xError(i,:));
    % plot(times, rawData_MC.x(i,:,idxToPlot),'DisplayName','Truth MC');
    % plot(times, xInterpMCfromSC(i,:,idxToPlot),'DisplayName','Interped');
    grid on;
    xlabel('Time (s)');
    ylabel(const.stateNames{i});
end
legend();