function [Cmatrix, pceData] = FitMEgPC_ToMC(rawData_MC,p,times,fGP,d,...
    stochasticParam,stochasticParamGP,const,nWorkers,rawData_MC_TEST,opts)
% Fit time-adaptive, non-intrusive multi-element Legendre PCE to MC data.
% Same first ten arguments as FitPCE_ToMC. Optional opts is a struct.
% nWorkers is retained for compatibility; this implementation uses batched
% linear algebra, not parfor. All input coordinates must be independent uniform.
%
% Cmatrix{it}(:,:,k): nBasis x nStates, element k at time index it.
% pceData.elements{it}(k): bounds lo/hi (d x 1), weight, depth, counts.
% pceData.xEst: nStates x nTimes x N (legacy training layout).
% pceData.xEst_TEST: Ntest x nTimes x nStates (legacy test layout).
% pceData.mean/variance/sigma: nStates x nTimes, analytic ME moments.
% See README_MEgPC.txt for options and usage.

if nargin < 11 || isempty(opts), opts = struct(); end
opts = defaults(opts,'theta1',0.02,'gamma',0.5,'refineEvery',5,...
    'maxElements',32,'maxDepth',10,'oversample',3,'minSamples',30,...
    'minRcond',1e-10,'varianceFloor',1e-12,'maxSplitsPerCheck',Inf);
validateattributes(p,{'numeric'},{'scalar','integer','positive'});
validateattributes(d,{'numeric'},{'scalar','integer','positive'});
validateattributes(times,{'numeric'},{'vector','real','finite','nonempty'});
assert(all(diff(times)>0),'times must be strictly increasing.');
validateattributes(opts.theta1,{'numeric'},{'scalar','positive','real','finite'});
assert(isscalar(opts.gamma) && opts.gamma>0 && opts.gamma<1,'gamma must be in (0,1).');
validateattributes(opts.refineEvery,{'numeric'},{'scalar','integer','positive'});
validateattributes(opts.maxElements,{'numeric'},{'scalar','integer','positive'});
validateattributes(opts.maxDepth,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(opts.oversample,{'numeric'},{'scalar','real','finite','>=',1});
validateattributes(opts.minSamples,{'numeric'},{'scalar','integer','positive'});
validateattributes(opts.minRcond,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
validateattributes(opts.varianceFloor,{'numeric'},{'scalar','real','finite','positive'});
assert(isscalar(opts.maxSplitsPerCheck) && opts.maxSplitsPerCheck>=1 && ...
    (isinf(opts.maxSplitsPerCheck) || opts.maxSplitsPerCheck==floor(opts.maxSplitsPerCheck)));

%% Normalize inputs using existing project functions
[Y,names] = inputs(rawData_MC,stochasticParam,stochasticParamGP,fGP);
[YT,~] = inputs(rawData_MC_TEST,stochasticParam,stochasticParamGP,fGP);
X = permute(rawData_MC.x,[3 2 1]); XT = permute(rawData_MC_TEST.x,[3 2 1]);
[N,T,S] = size(X); NT = size(XT,1);
assert(N>0 && NT>0,'Training and test data must both be nonempty.');
assert(size(Y,1)==d && size(Y,2)==N && size(YT,1)==d && size(YT,2)==NT,...
    'Normalized input dimensions do not match d or sample counts.');
assert(T==numel(times) && S==const.nStates && size(XT,2)==T && size(XT,3)==S,...
    'State arrays must be nStates x nTimes x N.');
assert(all(isfinite(X(:))) && all(isfinite(XT(:))),'Nonfinite trajectories.');

%% Build total-degree index set without generating (p+1)^d candidates
% Reject underdetermined root before allocating a potentially huge basis.
M = nchoosek(d+p,p);
assert(M<=N,'Root has %g basis terms but only %d samples. Reduce p or add MC data.',M,N);
A = orders(d,p); tail = sum(A,2)==p;
minN = max(opts.minSamples,ceil(opts.oversample*M));
root = makeElement(-ones(d,1),ones(d,1),0,Y,YT,A,opts);
assert(root.ok,'Root regression is ill-conditioned or rank deficient; reduce p or add samples.');
if N<minN
    warning('MEgPC:SampleBudget','Root has fewer than %d recommended samples.',minN);
end
if N<2*minN && opts.maxElements>1
    warning('MEgPC:SampleBudget','N=%d cannot support two children of %d samples. Reduce p or add samples.',N,minN);
end
E = root; Cmatrix = cell(1,T); history = cell(1,T);
mu = zeros(S,T); variance = mu; counts = zeros(1,T);
fit = nan(N,T,S); test = nan(NT,T,S);
blocked = zeros(1,T); scores = cell(1,T); splitLog = zeros(0,5);
% Split log columns: time index, dimension, midpoint, parent depth, score.

%% Time-adaptive regression
% Start with one element at t(1). Check refinement at subsequent scheduled
% output times; a child is active at the time of its split and thereafter.
% Fit all times until the next check in one matrix solve per element.
starts = unique([1:opts.refineEvery:T,T]);
for ib = 1:numel(starts)
    it = starts(ib);
    if ib<numel(starts), last=starts(ib+1)-1; else, last=T; end
    tt = it:last; Ltime = numel(tt);
    B = reshape(X(:,it,:),N,S);
    % Relative variance floor prevents nearly constant states from driving
    % refinement due to roundoff. State units do not enter the energy ratio.
    floorV = max(opts.varianceFloor*max(var(B,1,1),eps), ...
        100*eps^2*mean(B.^2,1));
    if it>1
        % Score the current leaves once. Process highest score first, so a
        % global element budget is spent on the most urgent eligible leaves.
        old = E; priority=zeros(1,numel(old)); dimOrder=cell(1,numel(old));
        for k=1:numel(old)
            e=old(k); c=e.R\(e.Q'*B(e.idx,:));
            v=sum(c(2:end,:).^2,1); h=sum(c(tail,:).^2,1);
            eta=min(1,h./max(v,floorV)); eta(v<=floorV)=0;
            [priority(k),s]=max(e.weight*eta.^opts.gamma);
            % Generalization of paper Eq. (2.34): assign mixed top-order
            % energy to each dimension in proportion to its polynomial degree.
            r=A(tail,:)'*(c(tail,s).^2)/p;
            [~,dims]=sort(r,'descend'); dimOrder{k}=dims(r(dims)>0);
        end
        scores{it}=priority;
        [~,queue]=sort(priority,'descend'); children=cell(1,numel(old));
        nSplits=0;
        for k=queue
            e=old(k); children{k}=e;
            if priority(k)<opts.theta1, continue; end
            accepted=false;
            if numel(old)+nSplits<opts.maxElements && e.depth<opts.maxDepth ...
                    && nSplits<opts.maxSplitsPerCheck
                for dim=dimOrder{k}(:)'
                    mid=(e.lo(dim)+e.hi(dim))/2;
                    hi=e.hi; hi(dim)=mid; lo=e.lo; lo(dim)=mid;
                    if sum(MEgPC_Membership(Y(:,e.idx),e.lo,hi))<minN || ...
                            sum(MEgPC_Membership(Y(:,e.idx),lo,e.hi))<minN
                        continue
                    end
                    left=makeElement(e.lo,hi,e.depth+1,Y,YT,A,opts);
                    right=makeElement(lo,e.hi,e.depth+1,Y,YT,A,opts);
                    if left.ok && right.ok
                        children{k}=[left,right]; accepted=true; nSplits=nSplits+1;
                        splitLog(end+1,:)=[it,dim,mid,e.depth,priority(k)]; %#ok<AGROW>
                        break
                    end
                end
            end
            if ~accepted, blocked(it)=blocked(it)+1; end
        end
        E=[children{:}];
    end

    %% Fit local expansions, predict, and combine conditional moments
    K=numel(E); W=[E.weight]; counts(tt)=K;
    assert(abs(sum(W)-1)<1e-10,'Element probabilities must sum to one.');
    assert(sum([E.nTrain])==N && sum([E.nTest])==NT,'Incomplete sample coverage.');
    meta=rmfield(E,{'Q','R','PhiT','idx','idxT','ok'});
    Cblock=cell(1,K); localMean=zeros(S,Ltime,K); localVar=localMean;
    for k=1:K
        e=E(k);
        % Columns of rhs contain all times for state 1, then state 2, etc.
        rhs=reshape(X(e.idx,tt,:),e.nTrain,Ltime*S);
        QtB=e.Q'*rhs; c=e.R\QtB;
        Cblock{k}=reshape(c,M,Ltime,S);
        fit(e.idx,tt,:)=reshape(e.Q*QtB,e.nTrain,Ltime,S);
        if e.nTest>0
            test(e.idxT,tt,:)=reshape(e.PhiT*c,e.nTest,Ltime,S);
        end
        localMean(:,:,k)=reshape(c(1,:),Ltime,S)';
        localVar(:,:,k)=reshape(sum(c(2:end,:).^2,1),Ltime,S)';
        mu(:,tt)=mu(:,tt)+e.weight*localMean(:,:,k);
    end
    for k=1:K
        variance(:,tt)=variance(:,tt)+W(k)*(localVar(:,:,k)+(localMean(:,:,k)-mu(:,tt)).^2);
    end
    for j=1:Ltime
        C=zeros(M,S,K);
        for k=1:K, C(:,:,k)=reshape(Cblock{k}(:,j,:),M,S); end
        Cmatrix{tt(j)}=C; history{tt(j)}=meta;
    end
end
assert(all(isfinite(fit(:))) && all(isfinite(test(:))),'Incomplete or nonfinite predictions.');

%% Package outputs using original conventions
pceData=struct(); pceData.elements=history; pceData.nElements=counts;
pceData.mean=mu; pceData.variance=variance; pceData.sigma=sqrt(variance);
pceData.xEst=permute(fit,[3 2 1]); pceData.xEst_TEST=test;
pceData.RMSE=reshape(sqrt(mean((fit-X).^2,2)),N,S)';
pceData.RMSE_TEST=reshape(sqrt(mean((test-XT).^2,2)),NT,S)';
pceData.basisOrders_jk=A; pceData.variableNames=names;
pceData.yNorm=Y; pceData.yNorm_TEST=YT; pceData.times=times;
pceData.blockedSplits=blocked; pceData.refinementScores=scores;
pceData.splitLog=splitLog; pceData.options=opts; pceData.minSamplesPerChild=minN;
end

function [Y,names]=inputs(raw,sp,gp,fGP)
if isempty(sp), Y=zeros(0,size(raw.x,3)); names={};
else, [Y,~,names]=GetNormalizedStdVariables(raw,sp); end
if fGP
    G=GetNormalizedGPVariables(raw,gp); Y=[Y;G];
    for j=1:size(G,1), names{end+1}=sprintf('Cm_{alpha} GP - Y_{%i}',j); end
end
assert(all(isfinite(Y(:))) && all(abs(Y(:))<=1+1e-10),'Inputs outside uniform support.');
Y=max(-1,min(1,Y));
end

function e=makeElement(lo,hi,depth,Y,YT,A,o)
e.lo=lo; e.hi=hi; e.depth=depth; e.weight=prod((hi-lo)/2);
e.idx=find(MEgPC_Membership(Y,lo,hi)); e.idxT=find(MEgPC_Membership(YT,lo,hi));
e.nTrain=numel(e.idx); e.nTest=numel(e.idxT);
P=MEgPC_LegendreMatrix(Y(:,e.idx),lo,hi,A);
[e.Q,e.R]=qr(P,0);
e.ok=size(e.R,1)==size(A,1) && rcond(e.R)>=o.minRcond;
e.PhiT=MEgPC_LegendreMatrix(YT(:,e.idxT),lo,hi,A);
end

function A=orders(d,p)
% Direct enumeration of total-order basis; constant term is first.
if d==1, A=(0:p)'; return; end
A=cell(p+1,1);
for k=0:p
    B=orders(d-1,p-k); A{k+1}=[k*ones(size(B,1),1),B];
end
A=vertcat(A{:});
end

function o=defaults(o,varargin)
assert(isstruct(o) && isscalar(o),'opts must be a scalar struct.');
known=varargin(1:2:end);
assert(all(ismember(fieldnames(o),known)),'Unknown ME-gPC option.');
for j=1:2:numel(varargin)
    if ~isfield(o,varargin{j}), o.(varargin{j})=varargin{j+1}; end
end
end
