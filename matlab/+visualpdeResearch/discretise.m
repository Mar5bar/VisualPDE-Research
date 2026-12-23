function ode = discretise(prob, spacing, options)
%DISCRETISE Semi-discretise a problem in space by second-order finite differences.
%   ode = visualpdeResearch.discretise(prob) builds the method-of-lines system
%   dy/dt = ode.rhs(t, y) on a vertex-centred grid. A dynamic species' unknowns are the nodes
%   it doesn't determine from boundary data: Dirichlet nodes take their boundary values, on a
%   periodic axis the last node copies the first, and nodes outside a mask are fixed. An
%   algebraic species has no unknowns: its equation gives its field from the other species
%   (docs/decisions/0010). The unknowns are ordered as in the Python package, so the two
%   produce the same vector y.
%
%   ode = visualpdeResearch.discretise(prob, spacing) sets the target grid spacing. It
%   defaults to the spec's discretisation.spacing, or a hundredth of the shortest side.
%
%   ode = visualpdeResearch.discretise(prob, spacing, gridType="web") copies the browser's
%   grid instead (gridFromWeb), which keeps the spacing and shortens the sides, and so the
%   side lengths L_x etc. (docs/decisions/0007). The default, "vertex", divides each side
%   into a whole number of steps, so the actual spacing may differ slightly.
%
%   ode has fields grid, gridType, constants, t0, tEnd ([] if open-ended), y0, rhs, fields and
%   jacSparsity. ode.fields(t, y) returns each species' full field as a struct.

arguments
    prob (1,1) struct
    spacing double {mustBeScalarOrEmpty} = []
    options.gridType (1,1) string {mustBeMember(options.gridType, ["vertex" "web"])} = "vertex"
end

spec = prob.spec;
checkSupported(spec);
names = prob.speciesNames;
subs = substitutions(spec);
[constants, bounds] = domainConstants(spec, subs);
if isempty(spacing)
    if isfield(spec, "discretisation") && isfield(spec.discretisation, "spacing")
        spacing = spec.discretisation.spacing;
    else
        spacing = min(diff(bounds, 1, 2)) / 100;
    end
end
axisNames = ["x" "y"];
if options.gridType == "vertex"
    grid = visualpdeResearch.gridFromBounds(bounds, spacing);
else
    sides = ["left" "bottom"];
    % A species that isn't periodic needs the last node to be its own.
    periodic = arrayfun(@(d) all(arrayfun( ...
        @(s) string(s.boundaryConditions.(sides(d)).type) == "periodic", spec.species)), ...
        1:size(bounds, 1));
    grid = visualpdeResearch.gridFromWeb(bounds, spacing, periodic);
    cells = cellfun(@numel, grid.axes) - periodic;
    constants = withParameters(spec, lengthConstants(cells * spacing, axisNames), subs);
    % The browser evaluates the bounds with the shortened sides, which moves a lower bound
    % such as -L_x/2.
    texts = boundTexts(spec.domain.bounds);
    for d = 1:size(bounds, 1)
        bounds(d, :) = constantValue(texts(d, 1), constants, subs) + [0 diff(bounds(d, :))];
    end
    grid = visualpdeResearch.gridFromWeb(bounds, spacing, periodic);
end
dims = 1:grid.dimension;

base = struct();
for c = string(fieldnames(constants))'
    base.("v_" + c) = constants.(c);
end
for a = axisNames(dims)
    base.("v_" + a) = grid.coordinates.(a);
end
derivatives = strings(0, 1);
derivativeOf = zeros(0, 3);
for i = 1:numel(names)
    for d = dims
        for k = 1:2
            derivatives(end + 1, 1) = names(i) + "_" + strjoin(repmat(axisNames(d), 1, k), ""); %#ok<AGROW>
            derivativeOf(end + 1, :) = [i d k]; %#ok<AGROW>
        end
    end
end
known = [string(fieldnames(constants))' axisNames(dims) "t"];
everything = [known names derivatives'];
noDerivatives = [known names];

n = numel(names);
reactions = cell(1, n);
timescales = cell(1, n);
diffusion = cell(n, n);
boundaries = cell(1, n);
used = cell(1, n);
inDiffusion = repmat({string.empty}, 1, n);
for i = 1:n
    s = spec.species(i);
    [reactions{i}, u1] = visualpdeResearch.compileExpression(s.reaction, everything, subs);
    [timescales{i}, u2] = visualpdeResearch.compileExpression(s.timescale, everything, subs);
    for j = 1:n
        [diffusion{i, j}, u3] = diffusionEntry(spec.diffusion{i, j}, grid.dimension, everything, subs);
        inDiffusion{i} = [inDiffusion{i} u3];
    end
    used{i} = [u1 u2 inDiffusion{i}];
    for d = dims
        boundaries{i}(d) = boundary(s.boundaryConditions, d, noDerivatives, subs);
    end
end
periodicSpecies = false(n, grid.dimension);
for i = 1:n
    periodicSpecies(i, :) = [boundaries{i}.periodic];
end
% Where every species is periodic, the last node is the first. Otherwise a periodic species
% still repeats its first node on the vertex grid, whose ends are one period apart.
shared = all(periodicSpecies, 1);
repeated = shared | options.gridType == "vertex";
% The two copies of that node then differ in the data that isn't periodic.
split = repeated & any(periodicSpecies, 1) & ~shared;

isDynamic = string({spec.species.kind}) == "dynamic";
dynamic = find(isDynamic);
if isempty(dynamic)
    error("visualpdeResearch:algebraic", "At least one species must be dynamic.");
end
algebraic = algebraicOrder(names, isDynamic, used, derivatives, derivativeOf, diffusion, boundaries);

t0 = 0;
if isfield(spec, "time") && isfield(spec.time, "start")
    t0 = spec.time.start;
end
env0 = base;
env0.v_t = t0;
initial = cell(1, n);
frozen = false(1, n);
for i = dynamic
    ic = visualpdeResearch.compileExpression(spec.species(i).initialCondition, known, subs);
    initial{i} = ic(env0) + zeros(grid.shape);
    frozen(i) = str2double(strtrim(string(spec.species(i).reaction))) == 0 && ...
        all(cellfun(@(entry) all(cellfun(@isempty, entry)), diffusion(i, :)));
end
inside = [];
outside = cell(1, grid.dimension);
if isfield(spec.domain, "shape") && spec.domain.shape == "mask"
    [indicator, inMask] = visualpdeResearch.compileExpression( ...
        spec.domain.mask.indicator, everything, subs);
    changing = setdiff(inMask, [string(fieldnames(constants))' axisNames(dims) names(frozen)]);
    if ~isempty(changing)
        error("visualpdeResearch:notImplemented", ...
            "Masks that change in time are not supported yet: the mask uses %s.", ...
            strjoin(changing, ", "));
    end
    maskEnv = base;
    for i = find(frozen)
        maskEnv.("v_" + names(i)) = initial{i};
    end
    inside = indicator(maskEnv) + zeros(grid.shape) > 0;
    if options.gridType == "web"
        % The browser leaves the outermost nodes out of a masked domain.
        for d = dims
            inside = setSlice(inside, d, [1 grid.shape(d)], false);
        end
    end
    if ~any(inside, "all")
        error("visualpdeResearch:domain", "The mask leaves no grid nodes inside the domain.");
    end
    for d = dims
        [insideLo, insideHi] = visualpdeResearch.operators.shifted(inside, d);
        outside{d} = {setSlice(~insideLo, d, 1, true), setSlice(~insideHi, d, grid.shape(d), true)};
    end
end
masks = repmat({false(grid.shape)}, 1, n);
for i = dynamic
    masks{i} = unknowns(grid, boundaries{i}, repeated, inside);
end
offsets = cumsum([0 cellfun(@nnz, masks)]);

    function [lo, hi, cache] = neighbourFields(env, cache, ii, dd)
        % A species' neighbours along an axis, computed once per evaluation.
        if isempty(cache{ii, dd})
            b = boundaries{ii}(dd);
            u = env.("v_" + names(ii));
            h = grid.spacing(dd);
            g = {0 0};
            if ~isempty(inside) && b.kind(1) ~= "dirichlet"
                for e = 1:2
                    g{e} = b.value{e}(env) + zeros(grid.shape);
                end
                [lo, hi] = visualpdeResearch.operators.maskedNeighbours(u, dd, g, h, outside{dd});
            else
                for e = 1:2
                    if ~b.periodic && b.kind(e) ~= "dirichlet"
                        g{e} = b.value{e}(sliceEnv(env, dd, endIndex(grid, dd, e)));
                    end
                end
                [lo, hi] = visualpdeResearch.operators.neighbours(u, dd, b.kind, g, h, repeated(dd));
            end
            cache{ii, dd} = {lo hi};
        end
        lo = cache{ii, dd}{1};
        hi = cache{ii, dd}{2};
    end

    function [rate, env, cache] = equation(env, cache, ii)
        % The right-hand side of a species' equation, over its timescale.
        for m = find(ismember(derivatives, used{ii}))'
            name = "v_" + derivatives(m);
            if isfield(env, name)
                continue
            end
            of = derivativeOf(m, 1);
            dd = derivativeOf(m, 2);
            [lo, hi, cache] = neighbourFields(env, cache, of, dd);
            if derivativeOf(m, 3) == 1
                env.(name) = visualpdeResearch.operators.firstDerivative(lo, hi, grid.spacing(dd));
            else
                env.(name) = visualpdeResearch.operators.secondDerivative( ...
                    lo, env.("v_" + names(of)), hi, grid.spacing(dd));
            end
        end
        total = reactions{ii}(env) + zeros(grid.shape);
        for jj = 1:n
            for dd = dims
                coeff = diffusion{ii, jj}{dd};
                if isempty(coeff)
                    continue
                end
                [lo, hi, cache] = neighbourFields(env, cache, jj, dd);
                u = env.("v_" + names(jj));
                b = boundaries{jj}(dd);
                if isempty(inside)
                    total = total + visualpdeResearch.operators.fluxDivergence( ...
                        lo, u, hi, coeff(env), dd, grid.spacing(dd), b.periodic, repeated(dd));
                else
                    total = total + visualpdeResearch.operators.maskedFluxDivergence( ...
                        lo, u, hi, coeff(env), dd, grid.spacing(dd), outside{dd}, ...
                        b.kind(1) ~= "dirichlet");
                end
            end
        end
        rate = total ./ timescales{ii}(env);
    end

    function u = fixedValues(env, ii)
        % A species' field with its Dirichlet nodes, and its nodes outside the mask, set.
        name = "v_" + names(ii);
        for dd = dims
            b = boundaries{ii}(dd);
            for e = 1:2
                if b.kind(e) == "dirichlet"
                    edge = endIndex(grid, dd, e);
                    env.(name) = setSlice(env.(name), dd, edge, b.value{e}(sliceEnv(env, dd, edge)));
                end
            end
        end
        u = env.(name);
        if ~isempty(inside)
            b = boundaries{ii}(1);
            beyond = zeros(grid.shape);
            if b.kind(1) == "dirichlet"
                beyond = b.value{1}(env) + beyond;
            end
            u(~inside) = beyond(~inside);
        end
    end

    function [env, cache] = state(t, y)
        % Every species' full field.
        env = base;
        env.v_t = t;
        cache = cell(n, grid.dimension);
        for ii = dynamic
            u = zeros(grid.shape);
            if frozen(ii)
                % It may take its own value as its Dirichlet value, as drawn masks do.
                u = initial{ii};
            end
            u(masks{ii}) = y(offsets(ii) + 1:offsets(ii + 1));
            for dd = dims
                if boundaries{ii}(dd).periodic && repeated(dd)
                    u = setSlice(u, dd, grid.shape(dd), takeSlice(u, dd, 1));
                end
            end
            env.("v_" + names(ii)) = u;
        end
        for ii = dynamic
            env.("v_" + names(ii)) = fixedValues(env, ii);
        end
        for ii = algebraic
            [u, env, cache] = equation(env, cache, ii);
            for dd = dims
                if shared(dd)
                    u = setSlice(u, dd, grid.shape(dd), takeSlice(u, dd, 1));
                end
            end
            env.("v_" + names(ii)) = u;
            env.("v_" + names(ii)) = fixedValues(env, ii);
        end
    end

    function out = fields(t, y)
        env = state(t, y);
        out = struct();
        for ii = 1:n
            out.(names(ii)) = env.("v_" + names(ii));
        end
    end

    function dydt = rhs(t, y)
        [env, cache] = state(t, y);
        parts = cell(n, 1);
        for ii = dynamic
            [rate, env, cache] = equation(env, cache, ii);
            for dd = dims
                if boundaries{ii}(dd).periodic && split(dd)
                    ends = takeSlice(rate, dd, 1) + takeSlice(rate, dd, grid.shape(dd));
                    rate = setSlice(rate, dd, 1, ends / 2);
                end
            end
            parts{ii} = rate(masks{ii});
        end
        dydt = vertcat(parts{dynamic});
    end

time = struct();
if isfield(spec, "time")
    time = spec.time;
end
y0 = cell(n, 1);
for i = dynamic
    y0{i} = initial{i}(masks{i});
end
y0 = vertcat(y0{dynamic});
tEnd = [];
if isfield(time, "end") && isnumeric(time.end)
    tEnd = time.end;
elseif isfield(time, "end")
    tEnd = constantValue(string(time.end), constants, subs);
end

ode = struct( ...
    "problem", prob, ...
    "grid", grid, ...
    "gridType", options.gridType, ...
    "constants", constants, ...
    "t0", t0, ...
    "tEnd", tEnd, ...
    "y0", y0, ...
    "rhs", @rhs, ...
    "fields", @fields, ...
    "jacSparsity", jacobianSparsity(grid, masks, boundaries, offsets, repeated, ...
        split, numel(algebraic), any(ismember(derivatives, [inDiffusion{:}]))));
end

function checkSupported(spec)
if spec.domain.dimension == 3
    error("visualpdeResearch:notImplemented", "3D domains are not supported yet.");
end
if ~isfield(spec.domain, "shape") || spec.domain.shape == "box"
    return
end
for s = reshape(spec.species, 1, [])
    conditions = strings(1, 0);
    for side = string(fieldnames(s.boundaryConditions))'
        c = s.boundaryConditions.(side);
        text = string(c.type);
        if text == "dirichlet"
            text = text + " = " + string(c.value);
        end
        conditions(end + 1) = text; %#ok<AGROW>
    end
    if any(conditions == "periodic")
        error("visualpdeResearch:notImplemented", ...
            "%s is periodic, which a masked domain can't be.", s.name);
    end
    if any(startsWith(conditions, "dirichlet")) && numel(unique(conditions)) > 1
        error("visualpdeResearch:notImplemented", ...
            "On a masked domain, a Dirichlet condition must be the same on every side, unlike that of %s.", ...
            s.name);
    end
end
end

function order = algebraicOrder(names, isDynamic, used, derivatives, derivativeOf, diffusion, boundaries)
% Order the algebraic species so that each uses only those before it.
algebraic = find(~isDynamic);
for i = find(isDynamic)
    clash = intersect(boundaryNames(boundaries{i}, true), names(algebraic));
    if ~isempty(clash)
        error("visualpdeResearch:notImplemented", ...
            "The Dirichlet value of %s uses algebraic species: %s.", names(i), strjoin(clash, ", "));
    end
end
needs = cell(1, numel(names));
for i = algebraic
    differentiated = unique(derivativeOf(ismember(derivatives, used{i}), 1))';
    for j = 1:numel(names)
        if ~all(cellfun(@isempty, diffusion{i, j}))
            differentiated(end + 1) = j; %#ok<AGROW>
        end
    end
    direct = [used{i} names(differentiated) setdiff(boundaryNames(boundaries{i}, true), names(i))];
    for j = differentiated
        % The neighbours of a differentiated species need its Neumann or Robin values.
        direct = [direct boundaryNames(boundaries{j}, false)]; %#ok<AGROW>
    end
    needs{i} = algebraic(ismember(names(algebraic), direct));
end
order = zeros(1, 0);
while numel(order) < numel(algebraic)
    left = setdiff(algebraic, order);
    ready = left(arrayfun(@(i) all(ismember(needs{i}, order)), left));
    if isempty(ready)
        error("visualpdeResearch:algebraic", ...
            "The algebraic species depend on each other in a cycle: %s", strjoin(names(left), ", "));
    end
    order = [order ready]; %#ok<AGROW>
end
end

function used = boundaryNames(boundaries, dirichlet)
% The names in a species' Dirichlet values, or in its other boundary values.
used = strings(1, 0);
for b = boundaries
    for e = 1:2
        if (b.kind(e) == "dirichlet") == dirichlet
            used = [used b.used{e}]; %#ok<AGROW>
        end
    end
end
end

function subs = substitutions(spec)
subs = dictionary(string.empty, string.empty);
if isfield(spec, "substitutions") && ~isempty(spec.substitutions)
    for name = string(fieldnames(spec.substitutions))'
        subs(name) = string(spec.substitutions.(name));
    end
end
end

function [constants, bounds] = domainConstants(spec, subs)
% Bounds may refer to the side lengths themselves (the web writes [-L_x/2, -L_x/2 + 400]), so
% each length is max - min evaluated with the lengths set to 1 and then 2: it must not change.
texts = boundTexts(spec.domain.bounds);
dimension = size(texts, 1);
axisNames = ["x" "y"];
probes = zeros(2, dimension);
for p = 1:2
    lengths = repmat(p, 1, dimension);
    c = withParameters(spec, lengthConstants(lengths, axisNames), subs);
    for d = 1:dimension
        probes(p, d) = constantValue("(" + texts(d, 2) + ") - (" + texts(d, 1) + ")", c, subs);
    end
end
if any(abs(diff(probes)) > 1e-12 * abs(probes(2, :)))
    error("visualpdeResearch:domain", "The domain lengths depend on themselves: %s", ...
        strjoin(texts(:)', ", "));
end
if any(probes(1, :) <= 0)
    error("visualpdeResearch:domain", ...
        "Each domain bound must be [min, max] with min < max, not %s", strjoin(texts(:)', ", "));
end
constants = withParameters(spec, lengthConstants(probes(1, :), axisNames), subs);
bounds = zeros(dimension, 2);
for d = 1:dimension
    for e = 1:2
        bounds(d, e) = constantValue(texts(d, e), constants, subs);
    end
end
end

function c = lengthConstants(lengths, axisNames)
c = struct();
for d = 1:numel(lengths)
    c.("L_" + axisNames(d)) = lengths(d);
end
c.L = max(lengths);
c.L_min = min(lengths);
end

function c = withParameters(spec, c, subs)
if isfield(spec, "parameters") && ~isempty(spec.parameters)
    for name = string(fieldnames(spec.parameters))'
        c.(name) = constantValue(string(spec.parameters.(name).value), c, subs);
    end
end
end

function value = constantValue(text, constants, subs)
% Evaluate text, which may use only the given constants.
names = string(fieldnames(constants))';
env = struct();
for name = names
    env.("v_" + name) = constants.(name);
end
fn = visualpdeResearch.compileExpression(text, names, subs);
value = fn(env);
end

function texts = boundTexts(raw)
% jsondecode gives a numeric matrix when every bound is a number, and nested cells otherwise.
if isnumeric(raw)
    texts = compose("%.17g", raw);
    return
end
texts = strings(numel(raw), 2);
for d = 1:numel(raw)
    row = raw{d};
    for e = 1:2
        if iscell(row)
            entry = row{e};
        else
            entry = row(e);
        end
        if isnumeric(entry)
            texts(d, e) = compose("%.17g", entry);
        else
            texts(d, e) = string(entry);
        end
    end
end
end

function [entry, used] = diffusionEntry(raw, dimension, allowed, subs)
% One coefficient per dimension, or [] where it is zero.
texts = string(raw);
if isscalar(texts)
    texts = repmat(texts, 1, dimension);
elseif numel(texts) ~= dimension
    error("visualpdeResearch:diffusion", "Anisotropic diffusion needs %d entries, not %d.", ...
        dimension, numel(texts));
end
entry = cell(1, dimension);
used = string.empty;
for d = 1:dimension
    if str2double(strtrim(texts(d))) ~= 0
        [entry{d}, u] = visualpdeResearch.compileExpression(texts(d), allowed, subs);
        used = [used u]; %#ok<AGROW>
    end
end
end

function b = boundary(conditions, d, allowed, subs)
sides = ["left" "right"; "bottom" "top"];
kind = [string(conditions.(sides(d, 1)).type) string(conditions.(sides(d, 2)).type)];
if xor(kind(1) == "periodic", kind(2) == "periodic")
    error("visualpdeResearch:notImplemented", "Periodic at only one end of %s: %s", ...
        sides(d, 1) + "/" + sides(d, 2), strjoin(kind, ", "));
end
b = struct("kind", kind, "value", {{[] []}}, "used", {{string.empty string.empty}}, "periodic", kind(1) == "periodic");
if ~b.periodic
    for e = 1:2
        [b.value{e}, b.used{e}] = visualpdeResearch.compileExpression( ...
            string(conditions.(sides(d, e)).value), allowed, subs);
    end
end
end

function k = endIndex(grid, d, e)
k = 1;
if e == 2
    k = grid.shape(d);
end
end

function mask = unknowns(grid, boundaries, repeated, inside)
mask = inside;
if isempty(inside)
    mask = true(grid.shape);
end
for d = 1:numel(boundaries)
    b = boundaries(d);
    if b.periodic && repeated(d)
        mask = setSlice(mask, d, grid.shape(d), false);
    end
    for e = 1:2
        if b.kind(e) == "dirichlet"
            mask = setSlice(mask, d, endIndex(grid, d, e), false);
        end
    end
end
end

function s = takeSlice(u, d, k)
idx = repmat({':'}, 1, ndims(u));
idx{d} = k;
s = u(idx{:});
end

function u = setSlice(u, d, k, value)
idx = repmat({':'}, 1, ndims(u));
idx{d} = k;
u(idx{:}) = value;
end

function out = sliceEnv(env, d, k)
% The fields restricted to the boundary k of dimension d (scalars are kept as they are).
out = env;
for name = string(fieldnames(env))'
    if ~isscalar(env.(name))
        out.(name) = takeSlice(env.(name), d, k);
    end
end
end

function S = jacobianSparsity(grid, masks, boundaries, offsets, repeated, split, algebraicCount, diagonal)
% Every equation depends at most on all species within two nodes of it along each axis, and,
% when a diffusion coefficient involves derivatives, on its diagonal neighbours too. A
% neighbour beyond an end is a ghost, which depends on the reflected node, the one inside it
% (Dirichlet extrapolation) or the node one period away; all are included, which
% over-approximates slightly. An algebraic species passes on the dependences of its own
% equation.
n = numel(masks);
dimension = grid.dimension;
count = prod(grid.shape);
total = offsets(end);
unknown = sparse(count, total);
for i = 1:n
    idx = zeros(grid.shape);
    idx(masks{i}) = offsets(i) + 1:offsets(i + 1);
    for d = 1:dimension
        if boundaries{i}(d).periodic && repeated(d)
            idx = setSlice(idx, d, grid.shape(d), takeSlice(idx, d, 1));
        end
    end
    own = find(idx);
    unknown = unknown + sparse(own, idx(own), 1, count, total);
end
nodes = cell(1, dimension);
[nodes{:}] = ndgrid(1:grid.shape(1), 1:grid.shape(2));
nodes = cellfun(@(c) c(:), nodes(1:dimension), "UniformOutput", false);
steps = zeros(0, dimension);
for d = 1:dimension
    for o = -2:2
        step = zeros(1, dimension);
        step(d) = o;
        steps(end + 1, :) = step; %#ok<AGROW>
    end
end
if diagonal
    combos = cell(1, dimension);
    [combos{:}] = ndgrid(-1:1);
    steps = [steps; cell2mat(cellfun(@(c) c(:), combos, "UniformOutput", false))];
end
steps = unique(steps, "rows");
neighbours = {};
for s = 1:size(steps, 1)
    perAxis = cell(1, dimension);
    for d = 1:dimension
        perAxis{d} = neighbourIndices( ...
            nodes{d}, steps(s, d), grid.shape(d), grid.shape(d) - repeated(d), split(d));
    end
    choice = cell(1, dimension);
    ranges = cellfun(@(v) 1:numel(v), perAxis, "UniformOutput", false);
    [choice{:}] = ndgrid(ranges{:});
    choice = cellfun(@(c) c(:), choice, "UniformOutput", false);
    for c = 1:numel(choice{1})
        sub = arrayfun(@(d) perAxis{d}{choice{d}(c)}, 1:dimension, "UniformOutput", false);
        if dimension == 1
            neighbours{end + 1} = sub{1}; %#ok<AGROW>
        else
            neighbours{end + 1} = sub2ind(grid.shape, sub{:}); %#ok<AGROW>
        end
    end
end
rows = repmat((1:count)', numel(neighbours), 1);
stencil = sparse(rows, vertcat(neighbours{:}), 1, count, count);
seen = unknown;
for i = 1:algebraicCount
    seen = seen + stencil * seen;
end
S = unknown' * (stencil * seen) ~= 0;
end

function variants = neighbourIndices(k, offset, last, period, split)
% The nodes a neighbour offset from each k (1-based) can depend on.
m = k + offset;
wrapped = mod(m - 1, period) + 1;
copies = {wrapped};
if split
    % Both copies of a periodic species' end node, which reads the other species at each.
    other = wrapped;
    other(wrapped == 1) = last;
    copies{2} = other;
end
if offset == 0
    variants = [{k} copies(1:end * split)];
    return
end
reflected = m;
reflected(m < 1) = 2 - m(m < 1);
reflected(m > last) = 2 * last - m(m > last);
inside = m;
inside(m < 1) = 3 - m(m < 1);
inside(m > last) = 2 * last - m(m > last) - 1;
inside = min(max(inside, 1), last);
variants = [{reflected, inside} copies];
end
