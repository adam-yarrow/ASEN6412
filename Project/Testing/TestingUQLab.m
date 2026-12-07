%% Assuming have ran MC sensitivity analysis first and have data

stateIdx = 3; % q
yDataRaw = permute(rawData_MC.x, [3,2,1]); % (Nmc x nTimes x nStates)
yData = yDataRaw(:,:,stateIdx);

% Specify Input Vars
xVals = NaN(Nmc, 6);
for i = 1:3
    xVals(:,i) = rawData_MC.rawStochasticValues{i};

    currParam = stochasticParam{i};
    InputOpts.Marginals(i).Type = 'Uniform';
    InputOpts.Marginals(i).Parameters = [currParam.min, currParam.max];
end
for i = 1:3
    xVals(:,i+3) = rawData_MC.Ygp(i,:);

    InputOpts.Marginals(i+3).Type = 'Uniform';
    InputOpts.Marginals(i+3).Parameters = stochasticParamGP.YtruncSigma*[-1, 1];
end

myInput = uq_createInput(InputOpts);

%% PCE with Legendre Poly
MetaOpts.Type = 'Metamodel';
MetaOpts.MetaType = 'PCE';
MetaOpts.Degree = 3;
MetaOpts.Method = 'OLS';
% MetaOpts.PolyTypes = {'legendre','legendre','legendre','legendre','legendre','legendre'};
MetaOpts.PolyTypes = {'arbitrary','arbitrary','arbitrary','arbitrary','arbitrary','arbitrary'};
MetaOpts.ExpDesign.X = xVals; % inputs
MetaOpts.ExpDesign.Y = yData;% outputs 

myPCE = uq_createModel(MetaOpts);

% Summary
uq_print(myPCE)
uq_display(myPCE)

%% PCE with Arbitrary Basis
MetaOpts.PolyTypes = {'arbitrary','arbitrary','arbitrary','arbitrary','arbitrary','arbitrary'};
myPCE = uq_createModel(MetaOpts);

