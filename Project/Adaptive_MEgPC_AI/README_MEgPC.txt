ADAPTIVE MULTI-ELEMENT LEGENDRE PCE (MATLAB)

Put these .m files on your MATLAB path alongside the original
GetNormalizedStdVariables.m and GetNormalizedGPVariables.m.
Run TestMEgPC for a synthetic check, then use RunMEgPC_Example after
running your existing MC training and test cases. No changes to
Simulation or MonteCarloFwdUQ are needed.

FitMEgPC_ToMC accepts the same ten arguments as FitPCE_ToMC, with an
optional eleventh options struct. It is a nonintrusive regression
surrogate built on already completed trajectories, NOT an intrusive
Galerkin integrator or an adaptive MC sampler. The test data are never
used for coefficients or split decisions. A local polynomial is refit
using the actual training data within each new child, rather than
projecting the parent's approximation into that child.

Each element is an axis-aligned box in global normalized coordinates.
Its local coordinates are z=2*(y-lo)./(hi-lo)-1. Local tensor-product
Legendre basis functions use sqrt(2*k+1)*P_k(z). This assumes independent
uniform inputs (including your uniformly drawn KLE coordinates).
Probability is prod((hi-lo)/2), not empirical sample fraction.

Refinement follows Wan & Karniadakis (2006), equations 2.32-2.35,
with changes for multiple regression outputs: the score is the maximum
across states of weight*(energy in degree p / nonconstant energy)^gamma.
A mixed-mode directional score allocates the degree-p energy across its
active coordinates in proportion to their degree. The highest-scoring
feasible dimension is bisected; only one dimension per parent per check.
This differs from the original pure-mode criterion and simultaneous splits.
The root is retained at the initial time; check every refineEvery output
steps and at the final time. Children are active at the split time; there
is no merging and earlier coefficient snapshots are not retroactively
changed. Surrogate trajectories/moments may jump at split times because
new local models are independently fit. A degree-p energy ratio is a
heuristic, not a rigorous error estimator, and can miss unresolved modes.

OPTIONS (defaults)
 theta1             0.02  Lower -> more refinement
 gamma               0.5  Exponent in the paper's refinement criterion
 refineEvery           5  Number of output steps between split checks
 maxElements          32  Global leaf count cap
 maxDepth             10  Maximum number of ancestor splits per element
 oversample            3  Minimum samples per basis function in each child
 minSamples           30  Absolute minimum training samples per child
 minRcond          1e-10  QR triangular factor reciprocal condition floor
 varianceFloor     1e-12  Relative variance floor to ignore near-constant states
 maxSplitsPerCheck   Inf  Optional cap on number of splits per check

Both child designs must have full numerical rank and enough training
samples; otherwise the parent remains and blockedSplits records it.
minSamplesPerChild = max(minSamples,ceil(oversample*nchoosek(d+p,p))).
The original p=7 can be very expensive for multiple KLE modes. Start
with p=2 or 3. Reducing theta1 alone cannot overcome sample limits.

OUTPUTS
 Cmatrix{it}            nBasis x nStates x nElements(it)
 pceData.elements{it}   struct array of lo, hi, weight, depth, nTrain, nTest
 pceData.nElements      1 x nTimes
 pceData.mean           nStates x nTimes, analytic weighted local means
 pceData.variance       nStates x nTimes, within + between element variance
 pceData.sigma          nStates x nTimes
 pceData.xEst           nStates x nTimes x Ntrain (original layout)
 pceData.xEst_TEST      Ntest x nTimes x nStates (original layout)
 pceData.RMSE           nStates x Ntrain (trajectory RMSE)
 pceData.RMSE_TEST      nStates x Ntest
 pceData.basisOrders_jk nBasis x d (constant mode first)
 pceData.variableNames  original static paths, followed by KLE names
 pceData.yNorm          d x Ntrain
 pceData.yNorm_TEST     d x Ntest
 pceData.splitLog       rows [time index, dimension, midpoint, parent depth, score]
 pceData.refinementScores{it} pre-split scores at checked times
 pceData.blockedSplits  count of triggered leaves not split at each check
 pceData.options        resolved options struct

EVALUATION
 Xnew=EvaluateMEgPC(Ynew,Cmatrix,pceData); % Ynew: d x Nnew, normalized
 Xend=EvaluateMEgPC(Ynew,Cmatrix,pceData,numel(times));
 Returns Nnew x nRequestedTimes x nStates.

COMPATIBILITY
 A single global psiMatrix no longer exists. Cmatrix is a cell array and
 cannot be passed into CalcSobolIdx or used by the original global L1
 regression block without changes. In particular, averaging local Sobol
 indices does not produce global Sobol indices; between-element effects
 must be included. Use pceData.mean instead of Cmatrix(1,:,:).
 nWorkers remains accepted but unused (batched QR rather than parfor).

VALIDATION
 TestMEgPC.m checks element growth, probability conservation, exact
 linear/constant moments, output dimensions, prediction at boundaries,
 evaluator consistency, and improvement over a single-element fit on
 a synthetic increasingly steep tanh response. MATLAB/Octave was not
 available in the authoring environment, so this test is supplied but
 has not been run in MATLAB. The aircraft model has not been executed.
