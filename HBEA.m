classdef HBEA < ALGORITHM
% <multi/many> <real/integer/label/binary/permutation> <constrained/none>
% Hyperbolic Busemann Evolutionary Algorithm (HBEA)
% rho0 --- 0.6 --- Reference radius in the open interval (0, 1)
%
% This release evaluates at most min(Problem.maxFE,100000) candidates.
% The final offspring decision batch is truncated BEFORE evaluation.
% Reproduction uses the full parent batch, preserving its random draws.
% Randomness is controlled by the caller, never reset inside HBEA.
% Main HV trajectories: rng(20261212,'twister') immediately before Solve.
% Historical GUI runs used session-based initialization, with no per-run seed.
% See README.md for the Fig. 5 protocol and an example run.

    methods
        function main(Algorithm, Problem)
            rho0 = Algorithm.ParameterSet(0.6);
            validateattributes(rho0, {'numeric'}, {'real', 'scalar', 'finite', '>', 0, '<', 1}, 'HBEA', 'rho0');

            %% Strict evaluation budget, including initialization
            Problem.maxFE = min(100000,floor(Problem.maxFE));
            assert(Problem.maxFE >= 1,'HBEA:Budget','The evaluation budget must be positive.');
            Problem.N = min(Problem.N,Problem.maxFE);
            Population = Problem.Initialization();
            [Population, FrontNo, Iso, BInfo] = EnvironmentalSelection(Population, Problem.N, rho0);

            %% Optimization loop
            while Algorithm.NotTerminated(Population)
                MatingPool = MatingSelection(Population, FrontNo, Iso, BInfo);
                % Generate decisions without evaluating them. Keeping all
                % variation draws matches the archived strict-budget runtime.
                Parents = Population(MatingPool);
                OffDec  = OperatorGA(Problem, Parents.decs);
                remaining = floor(Problem.maxFE-Problem.FE);
                OffDec = OffDec(1:min(remaining,size(OffDec,1)),:);
                Offspring = Problem.Evaluation(OffDec);
                assert(Problem.FE <= Problem.maxFE,'HBEA:BudgetExceeded','Evaluation cap exceeded.');
                [Population, FrontNo, Iso, BInfo] = EnvironmentalSelection([Population, Offspring], Problem.N, rho0);
            end
        end
    end
end

%% ================================================================
%  Mating selection
%  - Parent 1: tournament by (FrontNo, -Iso), where larger Iso is preferred
%  - Parent 2: complementary pairing in Delta-space using ANGLE:
%       pick Top-K smallest cosine similarity (largest angle),
%       then within Top-K pick smallest C
%% ================================================================
function MatingPool = MatingSelection(Population, FrontNo, Iso, BInfo)
    EPS = 1e-12;
    N   = length(Population);
    Delta = BInfo.Delta;      % (N x M)
    C     = BInfo.C;          % (N x 1)

    % Parent 1: tournament by rank and isolation (larger Iso => less crowded)
    Parent1 = TournamentSelection(2, N, FrontNo, -Iso);

    % --------- ANGLE-BASED complementarity in Delta-space ----------
    % Normalize Delta rows
    nrm = sqrt(sum(Delta.^2, 2));
    nrm = max(nrm, EPS);
    U   = Delta ./ nrm;                          % (N x M), unit-ish

    U1  = U(Parent1, :);                         % (N x M)

    % Cosine similarity matrix: S(i,j) = <U1_i, U_j>
    S = U1 * U';                                 % (N x N)
    S = max(-1, min(1, S));

    % Exclude self-pairing: since we sort ASC (small cosine = large angle),
    % set self similarity to +inf (worst) for each row.
    idx_lin = sub2ind([N, N], (1:N)', Parent1(:));
    S(idx_lin) = +inf;

    % Top-K most complementary => smallest cosine similarity
    K = max(2, ceil(sqrt(N)));
    [~, sortedIdx] = sort(S, 2, 'ascend');
    TopK = sortedIdx(:, 1:K);                    % (N x K)

    % Within Top-K, select the smallest mean Busemann score C.
    CTopK = reshape(C(TopK), N, K);
    [~, bestInK] = min(CTopK, [], 2);
    Parent2 = TopK(sub2ind([N, K], (1:N)', bestInK))';

    % OperatorGA pairs corresponding entries of the two halves.
    MatingPool = [Parent1, Parent2];
end

%% ================================================================
%  Environmental selection
%% ================================================================
function [Population, FrontNo, Iso, BInfo] = EnvironmentalSelection(Population, N, rho0)
    EPS = 1e-12;
    PopObj = Population.objs;
    PopCon = Population.cons;
    [NQ, M] = size(PopObj);

    %% Stage 1: constrained non-dominated sorting
    [FrontNoAll, MaxFNo] = NDSort(PopObj, PopCon, N);
    Next   = FrontNoAll < MaxFNo;        % all complete fronts
    S0Idx  = find(Next);                 % indices of already selected solutions
    Last   = find(FrontNoAll == MaxFNo); % indices of the last front
    nLast  = numel(Last);
    Remain = N - sum(Next);              % slots from last front

    %% Auxiliary representation
    [XiAll, ~]       = EmbedToPoincareBall(PopObj, PopCon, rho0); % (A) replaced mapping
    BAll             = BusemannFingerprint(XiAll);          % canonical e_k
    [CAll, DeltaAll] = BusemannDecompose(BAll);             % C=mean

    %% Degenerate cases
    if Remain <= 0 || nLast == 0
        if Remain <= 0
            SelIdx = S0Idx;
            if numel(SelIdx) > N, SelIdx = SelIdx(1:N); end
        else
            Next(Last) = true;
            SelIdx = find(Next);
            if numel(SelIdx) > N, SelIdx = SelIdx(1:N); end
        end
        [Population, FrontNo, Iso, BInfo] = PackOutput(Population, FrontNoAll, SelIdx, DeltaAll, CAll);
        return;
    end

    %% Proportion of first-front solutions
    nF1 = sum(FrontNoAll == 1);
    rho = nF1 / max(NQ,1);

    %% Stage 2: hyperbolic gap for last front
    GapLast = ComputeHyperbolicGap(XiAll, S0Idx, Last);  % smaller is better
    gMin = min(GapLast); gMax = max(GapLast);
    GapNorm = (GapLast - gMin) / (gMax - gMin + EPS);

    %% Prepare last-front data
    DeltaLast = DeltaAll(Last, :);
    CLast     = CAll(Last);

    % Normalize C within the last front (smaller is better)
    cMin = min(CLast); cMax = max(CLast);
    CNorm = (CLast - cMin) / (cMax - cMin + EPS);

    % Initialize diversity distance delta as distance to selected set (Euclidean in Delta-space)
    if ~isempty(S0Idx)
        DeltaS0  = DeltaAll(S0Idx, :);
        DistToS0 = pdist2(DeltaLast, DeltaS0, 'euclidean');
        deltaInit = min(DistToS0, [], 2);
    else
        deltaInit = inf(nLast, 1);
    end

    %% Extreme preservation within last front (objective-wise minima)
    extLocal = [];
    for m = 1:M
        [~, pos] = min(PopObj(Last, m)); % index within Last
        extLocal(end+1) = pos; %#ok<AGROW>
    end
    extLocal = unique(extLocal(:));

    selected = false(nLast, 1);

    % If extremes exceed remaining slots, keep those with smaller (GapNorm + CNorm)
    if numel(extLocal) > Remain
        key = GapNorm(extLocal) + CNorm(extLocal);
        [~, ord] = sort(key, 'ascend');
        extLocal = extLocal(ord(1:Remain));
    end
    selected(extLocal) = true;

    % Update delta using preselected extremes
    delta = deltaInit;
    for t = 1:numel(extLocal)
        bestIdx = extLocal(t);
        remaining = find(~selected);
        if ~isempty(remaining)
            diff = DeltaLast(remaining,:) - DeltaLast(bestIdx,:);
            dNew = sqrt(sum(diff.^2, 2));
            delta(remaining) = min(delta(remaining), dNew);
        end
    end

    %% Stage 3: greedy filling in Delta-space
    wMin = 1 / max(M, 1);
    wC   = max(0, 1 - rho);

    Remain2 = Remain - sum(selected);
    if Remain2 < 0, Remain2 = 0; end

    for k = 1:Remain2
        candIdx = find(~selected);
        if isempty(candIdx), break; end

        wk = max(rho * (Remain2 - k + 1) / max(Remain2,1), wMin);

        deltaCand = delta(candIdx);
        gapCand   = GapNorm(candIdx);
        cCand     = CNorm(candIdx);

        if all(isinf(deltaCand))
            deltaCand = zeros(size(deltaCand));
        end

        dMin = min(deltaCand); dMax = max(deltaCand);
        deltaNorm = (deltaCand - dMin) / (dMax - dMin + EPS);

        Score = deltaNorm - wk * gapCand - wC * cCand;

        [~, bestLocal] = max(Score);
        bestIdx = candIdx(bestLocal);
        selected(bestIdx) = true;

        remaining = find(~selected);
        if ~isempty(remaining)
            diff = DeltaLast(remaining,:) - DeltaLast(bestIdx,:);
            dNew = sqrt(sum(diff.^2, 2));
            delta(remaining) = min(delta(remaining), dNew);
        end
    end

    %% Merge all selected indices
    Next(Last(selected)) = true;
    SelIdx = find(Next);
    if numel(SelIdx) > N, SelIdx = SelIdx(1:N); end

    [Population, FrontNo, Iso, BInfo] = PackOutput(Population, FrontNoAll, SelIdx, DeltaAll, CAll);
end

%% ================================================================
%  Output packaging
%% ================================================================
function [Population, FrontNo, Iso, BInfo] = PackOutput(Population, FrontNoAll, SelIdx, DeltaAll, CAll)
    Population  = Population(SelIdx);
    FrontNo     = reshape(FrontNoAll(SelIdx), 1, []);
    DeltaSel    = DeltaAll(SelIdx, :);
    CSel        = CAll(SelIdx);

    Iso         = ComputeAngularIsolation(DeltaSel);  % angular isolation

    BInfo.Delta = DeltaSel;
    BInfo.C     = CSel;
end

%% ================================================================
%  Poincaré-ball embedding (A)
%% ================================================================
function [Xi, Fbar] = EmbedToPoincareBall(PopObj, PopCon, rho0)
    EPS = 1e-12;
    [NP, M] = size(PopObj);

    if nargin >= 2 && ~isempty(PopCon)
        Feasible = all(PopCon <= 0, 2);
        if ~any(Feasible), Feasible = true(NP,1); end
    else
        Feasible = true(NP, 1);
    end

    zIdeal = min(PopObj(Feasible,:), [], 1);
    zNadir = max(PopObj(Feasible,:), [], 1);
    range  = zNadir - zIdeal + EPS;

    Fbar = max((PopObj - zIdeal) ./ range, 0);  % NP x M, >=0

    % (1) radius: L1 magnitude
    s = sum(Fbar, 2);                            % NP x 1

    % (2) direction on simplex
    d = Fbar ./ (s + EPS);                       % NP x M
    zmask = s < EPS;
    if any(zmask)
        d(zmask,:) = 1/M;
    end

    % (3) simplex -> sphere (Hellinger-like)
    u  = sqrt(max(d,0));
    un = sqrt(sum(u.^2,2)) + EPS;
    u  = u ./ un;                                % ||u||=1

    % (4) radial mapping: r = tanh(gamma*s)
    sf = s(Feasible);
    if isempty(sf), sf = s; end
    sMed   = median(sf) + EPS;
    gamma  = atanh(rho0) / sMed;

    r  = tanh(gamma * s);
    Xi = r .* u;

    % safeguard
    normXi = sqrt(sum(Xi.^2, 2));
    mask   = normXi >= 1 - 1e-10;
    if any(mask)
        Xi(mask,:) = Xi(mask,:) .* ((1-1e-10)./(normXi(mask)+EPS));
    end
end

%% ================================================================
%  Busemann fingerprint (canonical e_k)
%% ================================================================
function B = BusemannFingerprint(Xi)
    EPS     = 1e-12;
    normXi2 = sum(Xi.^2, 2);
    denom   = max(1 - normXi2, EPS);

    % ||xi - e_k||^2 = ||xi||^2 + 1 - 2*xi_k
    dist2 = normXi2 + 1 - 2*Xi;
    dist2 = max(dist2, EPS);

    B = log(dist2 ./ denom);
end

%% ================================================================
%  Busemann decomposition (unchanged)
%% ================================================================
function [C, Delta] = BusemannDecompose(B)
    C     = mean(B, 2);
    Delta = B - C;
end

%% ================================================================
%  Hyperbolic gap
%% ================================================================
function Gap = ComputeHyperbolicGap(XiAll, S0Idx, LastIdx)
    EPS = 1e-12;
    XiL = XiAll(LastIdx, :);

    if isempty(S0Idx)
        normXi = min(sqrt(sum(XiL.^2,2)), 1-EPS);
        Gap    = 2 * atanh(normXi);
    else
        XiS0 = XiAll(S0Idx,:);
        D    = HyperbolicDistMatrix(XiL, XiS0);
        Gap  = min(D, [], 2);
    end
    Gap = reshape(Gap, [], 1);
end

%% ================================================================
%  Hyperbolic distance matrix in the Poincaré ball model
%% ================================================================
function D = HyperbolicDistMatrix(X, Y)
    EPS   = 1e-12;
    nx    = sum(X.^2, 2);
    ny    = sum(Y.^2, 2)';

    dist2 = max(nx + ny - 2*(X*Y'), 0);
    denom = max((1-nx).*(1-ny), EPS);

    Z = 1 + 2*dist2./denom;
    Z = max(Z, 1+EPS);

    D = log(Z + sqrt(Z.*Z - 1));
    D(~isfinite(D)) = 0;
end

%% ================================================================
%  Isolation measure in Delta-space (minimum ANGLE)
%  Iso(i) = min_{j!=i} acos( <u_i, u_j> ), where u_i = Delta_i/||Delta_i||
%% ================================================================
function Iso = ComputeAngularIsolation(Delta)
    EPS = 1e-12;
    NP  = size(Delta, 1);
    if NP <= 1
        Iso = inf(1,NP);
        return;
    end

    nrm = sqrt(sum(Delta.^2, 2));
    zeroMask = nrm < EPS;
    nrm(zeroMask) = 1;
    U = Delta ./ nrm;

    S = U * U';
    S(1:NP+1:end) = 1;
    S = max(-1, min(1, S));

    A = real(acos(S));
    A(1:NP+1:end) = inf;

    isoCol = min(A, [], 2);
    isoCol(zeroMask) = 0;

    Iso = isoCol';
end