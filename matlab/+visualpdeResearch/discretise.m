function ode = discretise(prob, spacing, options)
%DISCRETISE Semi-discretise a problem in space by second-order finite differences.
%   ode = visualpdeResearch.discretise(prob) builds the method-of-lines system
%   dy/dt = ode.rhs(t, y) on a vertex-centred grid. Each species' unknowns are the nodes it
%   doesn't determine from boundary data: Dirichlet nodes take their boundary values, and on
%   a periodic axis the last node copies the first. The unknowns are ordered as in the
%   Python package, so the two produce the same vector y.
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
    bc = spec.species(1).boundaryConditions;
    periodic = arrayfun(@(d) string(bc.(sides(d)).type) == "periodic", 1:size(bounds, 1));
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
used = string.empty;
inDiffusion = string.empty;
for i = 1:n
    s = spec.species(i);
    [reactions{i}, u1] = visualpdeResearch.compileExpression(s.reaction, everything, subs);
    [timescales{i}, u2] = visualpdeResearch.compileExpression(s.timescale, everything, subs);
    used = [used u1 u2]; %#ok<AGROW>
    for j = 1:n
        [diffusion{i, j}, u3] = diffusionEntry(spec.diffusion{i, j}, grid.dimension, everything, subs);
        inDiffusion = [inDiffusion u3]; %#ok<AGROW>
    end
    for d = dims
        boundaries{i}(d) = boundary(s.boundaryConditions, d, noDerivatives, subs);
    end
end
used = [used inDiffusion];
[isNeeded, ~] = ismember(derivatives, used);
needed = find(isNeeded)';

masks = cellfun(@(b) unknowns(grid, b), boundaries, "UniformOutput", false);
offsets = cumsum([0 cellfun(@nnz, masks)]);

    function out = fields(t, y)
        out = struct();
        env = base;
        env.v_t = t;
        for ii = 1:n
            u = zeros(grid.shape);
            u(masks{ii}) = y(offsets(ii) + 1:offsets(ii + 1));
            for dd = dims
                if boundaries{ii}(dd).periodic
                    u = setSlice(u, dd, grid.shape(dd), takeSlice(u, dd, 1));
                end
            end
            out.(names(ii)) = u;
            env.("v_" + names(ii)) = u;
        end
        for ii = 1:n
            for dd = dims
                b = boundaries{ii}(dd);
                for e = 1:2
                    if b.kind(e) == "dirichlet"
                        edge = endIndex(grid, dd, e);
                        out.(names(ii)) = setSlice(out.(names(ii)), dd, edge, ...
                            b.value{e}(sliceEnv(env, dd, edge)));
                    end
                end
            end
        end
    end

    function dydt = rhs(t, y)
        u = fields(t, y);
        env = base;
        env.v_t = t;
        for ii = 1:n
            env.("v_" + names(ii)) = u.(names(ii));
        end
        padded = cell(n, grid.dimension);
        for ii = 1:n
            for dd = dims
                b = boundaries{ii}(dd);
                g = {0 0};
                for e = 1:2
                    if ~b.periodic && b.kind(e) ~= "dirichlet"
                        g{e} = b.value{e}(sliceEnv(env, dd, endIndex(grid, dd, e)));
                    end
                end
                [lo, hi] = visualpdeResearch.operators.ghosts(u.(names(ii)), dd, b.kind, g, grid.spacing(dd));
                padded{ii, dd} = cat(dd, lo, u.(names(ii)), hi);
            end
        end
        for m = needed
            ii = derivativeOf(m, 1);
            dd = derivativeOf(m, 2);
            if derivativeOf(m, 3) == 1
                env.("v_" + derivatives(m)) = visualpdeResearch.operators.firstDerivative(padded{ii, dd}, dd, grid.spacing(dd));
            else
                env.("v_" + derivatives(m)) = visualpdeResearch.operators.secondDerivative(padded{ii, dd}, dd, grid.spacing(dd));
            end
        end
        parts = cell(n, 1);
        for ii = 1:n
            total = reactions{ii}(env) + zeros(grid.shape);
            for jj = 1:n
                for dd = dims
                    coeff = diffusion{ii, jj}{dd};
                    if ~isempty(coeff)
                        total = total + visualpdeResearch.operators.fluxDivergence( ...
                            padded{jj, dd}, coeff(env), dd, grid.spacing(dd), boundaries{jj}(dd).periodic);
                    end
                end
            end
            total = total ./ timescales{ii}(env);
            parts{ii} = total(masks{ii});
        end
        dydt = vertcat(parts{:});
    end

time = struct("start", 0);
if isfield(spec, "time")
    time = spec.time;
end
t0 = 0;
if isfield(time, "start")
    t0 = time.start;
end
env0 = base;
env0.v_t = t0;
y0 = cell(n, 1);
for i = 1:n
    ic = visualpdeResearch.compileExpression(spec.species(i).initialCondition, known, subs);
    value = ic(env0) + zeros(grid.shape);
    y0{i} = value(masks{i});
end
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
    "y0", vertcat(y0{:}), ...
    "rhs", @rhs, ...
    "fields", @fields, ...
    "jacSparsity", jacobianSparsity(grid, masks, boundaries, offsets, ...
        any(ismember(derivatives, inDiffusion))));
end

function checkSupported(spec)
if spec.domain.dimension == 3
    error("visualpdeResearch:notImplemented", "3D domains are not supported yet.");
end
if isfield(spec.domain, "shape") && spec.domain.shape ~= "box"
    error("visualpdeResearch:notImplemented", "Masked domains are not supported yet.");
end
algebraic = string({spec.species.kind}) ~= "dynamic";
if any(algebraic)
    error("visualpdeResearch:notImplemented", "Algebraic species are not supported yet: %s", ...
        strjoin(string({spec.species(algebraic).name}), ", "));
end
sides = ["left" "bottom"];
axisNames = ["x" "y"];
for d = 1:spec.domain.dimension
    periodic = arrayfun(@(s) string(s.boundaryConditions.(sides(d)).type) == "periodic", spec.species);
    if any(periodic) && ~all(periodic)
        error("visualpdeResearch:notImplemented", ...
            "Species that disagree on whether %s is periodic are not supported yet.", axisNames(d));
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
b = struct("kind", kind, "value", {{[] []}}, "periodic", kind(1) == "periodic");
if ~b.periodic
    for e = 1:2
        b.value{e} = visualpdeResearch.compileExpression( ...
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

function mask = unknowns(grid, boundaries)
mask = true(grid.shape);
for d = 1:numel(boundaries)
    b = boundaries(d);
    if b.periodic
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

function S = jacobianSparsity(grid, masks, boundaries, offsets, diagonal)
% Every unknown depends at most on all species within two nodes of it along each axis, and,
% when a diffusion coefficient involves derivatives, on its diagonal neighbours too. A
% neighbour beyond an end is a ghost, which depends on the reflected node, the one inside it
% (Dirichlet extrapolation) or the node one period away; all are included, which
% over-approximates slightly.
n = numel(masks);
dimension = grid.dimension;
index = cell(1, n);
for i = 1:n
    idx = zeros(grid.shape);
    idx(masks{i}) = offsets(i) + 1:offsets(i + 1);
    for d = 1:dimension
        if boundaries{i}(d).periodic
            idx = setSlice(idx, d, grid.shape(d), takeSlice(idx, d, 1));
        end
    end
    index{i} = idx(:);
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
        perAxis{d} = neighbourIndices(nodes{d}, steps(s, d), grid.shape(d));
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
rows = {};
cols = {};
for i = 1:n
    own = masks{i}(:);
    for q = 1:numel(neighbours)
        for j = 1:n
            r = index{i}(own);
            c = index{j}(neighbours{q}(own));
            keep = c > 0;
            rows{end + 1} = r(keep); %#ok<AGROW>
            cols{end + 1} = c(keep); %#ok<AGROW>
        end
    end
end
total = offsets(end);
S = sparse(vertcat(rows{:}), vertcat(cols{:}), true, total, total);
end

function variants = neighbourIndices(k, offset, last)
% The nodes a neighbour offset from each k (1-based) can depend on.
if offset == 0
    variants = {k};
    return
end
m = k + offset;
reflected = m;
reflected(m < 1) = 2 - m(m < 1);
reflected(m > last) = 2 * last - m(m > last);
inside = m;
inside(m < 1) = 3 - m(m < 1);
inside(m > last) = 2 * last - m(m > last) - 1;
inside = min(max(inside, 1), last);
variants = {reflected, inside, mod(m - 1, last - 1) + 1};
end
