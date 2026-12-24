function ode = discretise(prob, spacing, options)
%DISCRETISE Semi-discretise a problem in space by finite differences or spectrally.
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
%   ode = visualpdeResearch.discretise(prob, spacing, space="spectral") differentiates each
%   species' Fourier series instead of using second-order differences, which is far more
%   accurate for smooth solutions. It needs a box, the vertex grid, and species that are
%   periodic, no-flux at both ends or zero at both ends along each axis (docs/decisions/0013).
%
%   ode has fields grid, gridType, space, constants, t0, tEnd ([] if open-ended), y0, rhs, fields and
%   jacSparsity. ode.fields(t, y) returns each species' full field as a struct. ode.jacSparsity()
%   returns where the Jacobian of rhs may be non-zero, for implicit methods. It leaves out
%   integrals and values elsewhere (Int(u) and u[x, y]), which would fill it, and is empty for a
%   spectral discretisation, whose Jacobian is full. ode.linear() returns the
%   diffusion in its modes, as exponential integrators need: the rates of the modes and the
%   functions toModes and fromModes. It is an error if the diffusion doesn't suit them.
%   ode.separate() returns the two groups of species that a symplectic method needs, each with
%   rates that depend only on the other, or is an error if there are none (docs/decisions/0016).
%   Each has fields species, their indices, and nodes, where their unknowns are in y.
%   ode.rhs(t, y, [], species) gives only the rates of the listed species.
%   If ode.usesDt is true, the equations use the time step dt, and only a method with fixed steps
%   can solve them (docs/decisions/0018). Then ode.rhs(t, y, [], [], dt) and ode.fields(t, y, dt)
%   need its value.
%   ode.quantity(expression, reduce) returns a function of t, y and, optionally, dt that
%   reduces an expression in the spec's language to a number: its "mean", "integral", "max",
%   "min" or "std" (standard deviation) over the domain.
%   Two more fields are empty unless the problem needs them (docs/decisions/0011):
%     noise   For white noise, draw = ode.noise() starts the random stream, and
%             ode.rhs(t, y, draw(dt)) adds the noise for a step of length dt.
%     settle  For a mask that changes in time, y = ode.settle(t, y) sets the unknowns outside
%             it to their fixed values. Call it after every step.

arguments
    prob (1,1) struct
    spacing double {mustBeScalarOrEmpty} = []
    options.gridType (1,1) string {mustBeMember(options.gridType, ["vertex" "web"])} = "vertex"
    options.space (1,1) string ...
        {mustBeMember(options.space, ["finiteDifference" "spectral"])} = "finiteDifference"
end

spec = prob.spec;
checkSupported(spec);
isSpectral = options.space == "spectral";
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
for d = dims
    if ~isfield(base, "v_d" + axisNames(d))
        base.("v_d" + axisNames(d)) = grid.spacing(d);
    end
end
exterior = false(grid.shape);
for d = dims
    exterior = setSlice(exterior, d, [1 grid.shape(d)], true);
end
n = numel(names);
kinds = strings(n, 2, grid.dimension);
sideNames = ["left" "right"; "bottom" "top"];
for i = 1:n
    for d = dims
        for k = 1:2
            kinds(i, k, d) = string(spec.species(i).boundaryConditions.(sideNames(d, k)).type);
        end
    end
end
symmetryOf = dictionary(["periodic" "neumann" "dirichlet"], ["periodic" "even" "odd"]);
if isSpectral
    checkSpectral(spec, options.gridType);
end
periodicSpecies = reshape(all(kinds == "periodic", 2), n, grid.dimension);
% Where every species is periodic, the last node is the first. Otherwise a periodic species
% still repeats its first node on the vertex grid, whose ends are one period apart.
shared = all(periodicSpecies, 1);
repeated = shared | options.gridType == "vertex";
% The two copies of that node then differ in the data that isn't periodic.
split = repeated & any(periodicSpecies, 1) & ~shared;

volumes = cellVolumes(grid, options.gridType == "vertex" & ~shared);
weights = volumes;
for d = find(shared)
    weights = setSlice(weights, d, grid.shape(d), 0);
end

% The fields computed from others when an expression needs them, such as derivatives: the names
% they read, how to evaluate them, the species they differentiate (0 for none), and how many
% nodes away along each axis they read it, if that isn't only the nearest. base gains
% fields that never change, such as images, in the same way.
derived = struct();
for i = 1:n
    for d = dims
        for suffix = ["" "b" "f" axisNames(d)]
            derived.(names(i) + "_" + axisNames(d) + suffix) = struct("reads", names(i), ...
                "evaluate", @(env, cache) derivative(env, cache, i, d, suffix), "of", i);
        end
    end
end
known = [extractAfter(string(fieldnames(base))', "v_") "t"];
noiseNames = ["WhiteNoise" "WhiteNoise_" + (1:4)];
noiseIndex = [1 1:4];
noDerivatives = [known names];
keptParts = dictionary(string.empty, string.empty);
everything = [noDerivatives string(fieldnames(derived))' noiseNames "dt"];

reactions = cell(1, n);
timescales = cell(1, n);
diffusion = cell(n, n);
boundaries = cell(1, n);
used = cell(1, n);
inDiffusion = repmat({string.empty}, 1, n);
for i = 1:n
    s = spec.species(i);
    [reactions{i}, u1] = compiled(s.reaction, everything, false);
    [timescales{i}, u2] = compiled(s.timescale, everything, false);
    for j = 1:n
        [diffusion{i, j}, u3] = diffusionEntry( ...
            spec.diffusion{i, j}, grid.dimension, @(text) compiled(text, everything, false));
        inDiffusion{i} = [inDiffusion{i} u3];
    end
    used{i} = [u1 u2 inDiffusion{i}];
    for d = dims
        boundaries{i}(d) = boundary( ...
            s.boundaryConditions, d, @(text) compiled(text, noDerivatives, false));
    end
end
for i = 1:n
    if any(isfield(derived, [boundaryNames(boundaries{i}, true) boundaryNames(boundaries{i}, false)]))
        error("visualpdeResearch:notImplemented", ...
            "Boundary values can't use Int(...) or values elsewhere, u[x, y].");
    end
end

fieldOf = cellstr("v_" + names);
% The names each equation reads that must be computed first, in order.
computed = cellfun(@inOrder, used, UniformOutput=false);
terms = cell(1, n); % the species and axis of each diffusion term
for i = 1:n
    for j = 1:n
        for d = dims
            if ~isempty(diffusion{i, j}{d})
                terms{i}(end + 1, :) = [j d];
            end
        end
    end
end
isDirichlet = kinds == "dirichlet";
hasData = ~isDirichlet & kinds ~= "periodic";

isDynamic = string({spec.species.kind}) == "dynamic";
dynamic = find(isDynamic);
if isempty(dynamic)
    error("visualpdeResearch:algebraic", "At least one species must be dynamic.");
end
closures = cellfun(@reached, used, UniformOutput=false);
gradients = cellfun(@differentiated, closures, UniformOutput=false);
usesDt = ~isfield(base, "v_dt") && any([closures{:}] == "dt");
noisy = reshape(intersect(noiseNames, [closures{:}]), 1, []);
if any(ismember(noisy, [strings(1, 0) closures{~isDynamic}]))
    error("visualpdeResearch:notImplemented", "Algebraic species can't use WhiteNoise.");
end
algebraic = algebraicOrder(names, isDynamic, closures, gradients, diffusion, boundaries);

t0 = 0;
if isfield(spec, "time") && isfield(spec.time, "start")
    t0 = spec.time.start;
end
initial = cell(1, n);
frozen = false(1, n);
for i = dynamic
    frozen(i) = str2double(strtrim(string(spec.species(i).reaction))) == 0 && ...
        all(cellfun(@(entry) all(cellfun(@isempty, entry)), diffusion(i, :)));
    if isfield(spec, "initialState") && isfield(spec.initialState.values, names(i))
        initial{i} = savedField(spec.initialState, names(i), grid, bounds, constants);
        continue
    end
    [ic, inInitial] = compiled(spec.species(i).initialCondition, known, true);
    if any(isfield(derived, inInitial))
        error("visualpdeResearch:notImplemented", "An initial condition can't use Int(...): %s", ...
            spec.species(i).initialCondition);
    end
    env0 = base;
    env0.v_t = t0;
    initial{i} = ic(env0) + zeros(grid.shape);
end
inside = [];
outside = {};
indicator = [];
moving = false;
if isfield(spec.domain, "shape") && spec.domain.shape == "mask"
    [indicator, inMask] = compiled(spec.domain.mask.indicator, everything, false);
    changing = setdiff(inMask, [extractAfter(string(fieldnames(base))', "v_") names(frozen)]);
    refused = setdiff(changing, ["t" names(dynamic)]);
    if ~isempty(refused)
        error("visualpdeResearch:notImplemented", ...
            "A mask can use only the coordinates, t and dynamic species, not %s.", ...
            strjoin(refused, ", "));
    end
    moving = ~isempty(changing);
    if ~moving
        maskEnv = base;
        for i = find(frozen)
            maskEnv.("v_" + names(i)) = initial{i};
        end
        [inside, outside] = maskFields(maskEnv);
        if ~any(inside, "all")
            error("visualpdeResearch:domain", "The mask leaves no grid nodes inside the domain.");
        end
    end
end
masks = repmat({false(grid.shape)}, 1, n);
for i = dynamic
    masks{i} = unknowns(grid, boundaries{i}, repeated, inside);
end
offsets = cumsum([0 cellfun(@nnz, masks)]);
% On a box, the unknowns fill a rectangle, which is faster to copy than a mask.
rows = cellfun(@(m) find(any(m, 2)), masks, UniformOutput=false);
columns = cellfun(@(m) find(any(m, 1)), masks, UniformOutput=false);
isRectangle = cellfun(@(m, r, c) nnz(m) == numel(r) * numel(c), masks, rows, columns);
% Boundary values that never change, at the ends of the box (atSide) and at every node.
atSide = cell(n, 2, grid.dimension);
everywhere = cell(n, 2, grid.dimension);
for i = 1:n
    for d = dims
        for k = 1:2
            condition = boundaries{i}(d);
            if condition.periodic || ~all(isfield(base, "v_" + condition.used{k}))
                continue
            end
            atSide{i, k, d} = condition.value{k}( ...
                sliceEnv(base, d, endIndex(grid, d, k), condition.used{k}));
            if ~isempty(indicator)
                everywhere{i, k, d} = condition.value{k}(base);
            end
        end
    end
end

    function [fn, names_] = compiled(text, allowed, random, shift)
        % Compile an expression, naming any fields it needs that aren't in allowed. It is
        % evaluated shift half steps away along each axis.
        if nargin < 4
            shift = [0 0];
        end
        kept = struct([]);
        if any(allowed == names(1) + "_x")
            % Only equations, masks and quantities can use derivatives, and are evaluated often.
            kept = struct("isFixed", @(read) isfield(base, "v_" + read), "keep", @keep);
        end
        [fn, names_] = visualpdeResearch.compileExpression(text, allowed, subs, ...
            @(name, args, by) special(name, args, allowed, random, by), shift, kept);
        if isSpectral
            oneSided = names_(isfield(derived, names_) & endsWith(names_, ["b" "f"]));
            if ~isempty(oneSided)
                error("visualpdeResearch:notImplemented", ...
                    "Spectral methods have no one-sided derivatives (%s).", strjoin(oneSided, ", "));
            end
        end
    end

    function field = keep(code, evaluate)
        % Name a field that holds part of an expression, unless it is only a number.
        if ~isKey(keptParts, code)
            keptParts(code) = "";
            value = evaluate(base);
            if ~isscalar(value)
                field = fieldName("part");
                base.("v_" + field) = value;
                keptParts(code) = field;
            end
        end
        field = keptParts(code);
    end

    function field = special(name, args, allowed, random, shift)
        % Name the field that holds an integral, a value elsewhere, an image, a random field or
        % a derivative.
        field = "";
        [ii, way] = speciesDerivative(name, names);
        if any(name == allowed) && isfield(base, "v_" + name)
            ii = 0; % a parameter that looks like a derivative
        end
        if ii == 0 && isempty(args) && any(name == allowed)
            return
        end
        isImage = ~isempty(regexp(name, "^I_[ST][RGBA]?$", "once"));
        isRandom = ~isempty(regexp(name, "^RANDN?(_[1-4])?$", "once"));
        if name == "Int"
            if ~isscalar(args)
                error("visualpdeResearch:expression", "Int takes one argument, not %d.", numel(args));
            end
            [integrand, reads] = compiled(args, allowed, random);
            % Even a constant's integral waits for the mask to be known.
            field = fieldName("integral");
            derived.(field) = struct("reads", reads, "of", 0, ...
                "evaluate", @(env, cache) deal(integral(integrand(env), cache), cache));
        elseif any(name == names) && ~isempty(args)
            field = valueElsewhere(name, args, allowed, shift);
        elseif isempty(args) && ii > 0 && (way ~= "" || any(shift))
            field = stencilField(ii, way, shift, allowed);
        elseif isImage
            if isempty(args)
                args = axisNames(dims);
            end
            field = imageAt(char(name), args, allowed, shift);
        elseif ~isempty(args)
            error("visualpdeResearch:expression", "%s[...] needs a species before the bracket.", name);
        elseif any(name == ["interior" "exterior"])
            field = name;
            base.("v_" + name) = double(exterior == (name == "exterior"));
        elseif isRandom && random
            field = name;
            base.("v_" + name) = randomField(name, spec, bounds, grid, shared, options.gridType);
        elseif isRandom || name == "dt"
            error("visualpdeResearch:notImplemented", ...
                "%s can't be used here: the time step dt can only be used in the equations, and random fields only in initial conditions (use WhiteNoise elsewhere).", ...
                name);
        end
    end

    function name = fieldName(purpose)
        name = purpose + "__" + (numel(fieldnames(base)) + numel(fieldnames(derived)));
    end

    function field = stencilField(ii, way, shift, allowed)
        % Name a species' derivative, or its value for an empty suffix, some half steps away.
        name = names(ii);
        if ~all(ismember([name name + "_x"], allowed))
            error("visualpdeResearch:expression", "The derivatives of %s can't be used here.", name);
        end
        if isSpectral
            error("visualpdeResearch:notImplemented", ...
                "Spectral methods can't use derivatives of expressions, or any of a species but %s_x and %s_xx and their like.", ...
                name, name);
        end
        [nodes, stencil, orders] = visualpdeResearch.nodeWeights(way, shift);
        if any(orders(grid.dimension + 1:end))
            error("visualpdeResearch:expression", "The domain has no y, in %s_%s.", name, way);
        end
        scale = prod(grid.spacing .^ orders(dims));
        field = name + "__" + way + strjoin("_" + strrep(string(shift), "-", "m"), "");
        keys_ = cell(1, numel(stencil));
        for m = 1:numel(stencil)
            keys_{m} = char(name + strjoin("_" + strrep(string(nodes(m, :)), "-", "m"), ""));
        end
        derived.(field) = struct("reads", name, "of", ii, "reach", max(abs(nodes(:, dims)), [], 1), ...
            "evaluate", @(env, cache) stencilValue(env, cache, ii, nodes, keys_, stencil / scale));
    end

    function [value, cache] = stencilValue(env, cache, ii, nodes, nodeKeys, stencil)
        value = 0;
        for m = 1:numel(stencil)
            [u, cache] = nodeValues(env, cache, ii, nodes(m, :), nodeKeys{m});
            value = value + stencil(m) * u;
        end
    end

    function [u, cache] = nodeValues(env, cache, ii, at, key)
        % A species' values some nodes away along each axis, kept under key once per evaluation.
        % Beyond a corner, the ghosts across y are found first, and those across x from them.
        if isfield(cache.nodes, key)
            u = cache.nodes.(key);
            return
        end
        u = env.(fieldOf{ii});
        for dd = flip(dims)
            if at(dd) == 0
                continue
            end
            b = boundaries{ii}(dd);
            h = grid.spacing(dd);
            g = boundaryData(env, cache, ii, dd);
            if ~isempty(cache.inside) && b.kind(1) ~= "dirichlet"
                u = visualpdeResearch.operators.maskedAlong(u, dd, at(dd), g, h, cache.inside);
                continue
            end
            for other = dd + 1:grid.dimension
                g = cellfun(@(values) continued( ...
                    values, at(other), boundaries{ii}(other).periodic, repeated(other)), ...
                    g, UniformOutput=false);
            end
            u = visualpdeResearch.operators.along(u, dd, at(dd), b.kind, g, h, repeated(dd));
        end
        cache.nodes.(key) = u;
    end

    function [points, reads] = pointsAt(args, allowed, shift)
        % Compile the coordinates of the points at which to evaluate a field.
        if numel(args) < grid.dimension
            error("visualpdeResearch:expression", "Give a point as [x, y], not [%s].", strjoin(args, ", "));
        end
        points = cell(1, grid.dimension);
        reads = strings(1, 0);
        for dd = dims
            [points{dd}, more] = compiled(args(dd), allowed, false, shift);
            reads = [reads more]; %#ok<AGROW>
        end
    end

    function field = valueElsewhere(name, args, allowed, shift)
        % Name a species' values at other points.
        if ~any(name == allowed)
            error("visualpdeResearch:expression", "%s[...] can't be used here.", name);
        end
        if isSpectral
            error("visualpdeResearch:notImplemented", ...
                "Spectral methods can't use values elsewhere, %s[...], which are interpolated linearly.", ...
                name);
        end
        [points, reads] = pointsAt(args, allowed, shift);
        periods = grid.shape(dims) - repeated;
        periods(~periodicSpecies(name == names, :)) = NaN;
        field = fieldName("elsewhere");
        if all(isfield(base, "v_" + reads))
            at = visualpdeResearch.interpolant( ...
                grid, cellfun(@(p) p(base), points, UniformOutput=false), periods);
            evaluate = @(env, cache) deal(at(env.("v_" + name)), cache);
        else
            evaluate = @(env, cache) deal(visualpdeResearch.interpolate(grid, ...
                env.("v_" + name), cellfun(@(p) p(env), points, UniformOutput=false), periods), cache);
        end
        derived.(field) = struct("reads", [reads name], "of", 0, "evaluate", evaluate);
    end

    function field = imageAt(name, args, allowed, shift)
        % Name an image's values at points, reading them once and for all if they never change.
        image = name(1:3);
        channel = string(name(4:end));
        if ~isfield(spec, "images") || ~isfield(spec.images, image)
            error("visualpdeResearch:notImplemented", ...
                "The spec doesn't include the image %s that it uses.", image);
        end
        [points, reads] = pointsAt(args, allowed, shift);
        pixels = visualpdeResearch.decodeImage(spec.images.(image));
        field = fieldName("image");
        if isempty(setdiff("v_" + reads, string(fieldnames(base))))
            base.("v_" + field) = readImage(base, pixels, channel, points);
        else
            derived.(field) = struct("reads", reads, "of", 0, ...
                "evaluate", @(env, cache) deal(readImage(env, pixels, channel, points), cache));
        end
    end

    function values = readImage(env, pixels, channel, points)
        fractions = {0 0};
        for dd = dims
            low = grid.axes{dd}(1);
            if options.gridType == "web"
                low = low - grid.spacing(dd) / 2;
            end
            fractions{dd} = (points{dd}(env) - low) / constants.("L_" + axisNames(dd));
        end
        values = visualpdeResearch.sampleImage(pixels, channel, fractions{:});
    end

    function total = integral(values, cache)
        weighted = values .* weights;
        if ~isempty(cache.inside)
            weighted = weighted .* cache.inside;
        end
        total = sum(weighted, "all");
    end

    function found = reached(wanted)
        % The given names and all those they are computed from.
        % A row even when empty, as a loop over a 0-by-1 array runs once.
        found = reshape(unique(wanted), 1, []);
        for name = found(isfield(derived, found))
            found = union(found, reached(derived.(name).reads));
        end
    end

    function species = differentiated(wanted)
        % The species of which the given names are derivatives.
        species = zeros(1, 0);
        for name = wanted(isfield(derived, wanted))
            species = union(species, derived.(name).of);
        end
        species = reshape(species(species > 0), 1, []);
    end

    function [within, beyond] = maskFields(env)
        % The nodes inside the mask, and lists of those on its edges along each axis.
        within = indicator(env) + zeros(grid.shape) > 0;
        if options.gridType == "web"
            % The browser leaves the outermost nodes out of a masked domain.
            within(exterior) = false;
        end
        beyond = cell(1, grid.dimension);
        for dd = dims
            beyond{dd} = visualpdeResearch.operators.maskEdges(within, dd);
        end
    end

    function [lo, hi, cache] = neighbourFields(env, cache, ii, dd)
        % A species' neighbours along an axis, computed once per evaluation.
        if isempty(cache.neighbours{ii, dd})
            b = boundaries{ii}(dd);
            u = env.(fieldOf{ii});
            h = grid.spacing(dd);
            g = boundaryData(env, cache, ii, dd);
            if ~isempty(cache.inside) && b.kind(1) ~= "dirichlet"
                [lo, hi] = visualpdeResearch.operators.maskedNeighbours( ...
                    u, dd, g, h, cache.outside{dd});
            else
                [lo, hi] = visualpdeResearch.operators.neighbours(u, dd, b.kind, g, h, repeated(dd));
            end
            cache.neighbours{ii, dd} = {lo hi};
        end
        lo = cache.neighbours{ii, dd}{1};
        hi = cache.neighbours{ii, dd}{2};
    end

    function g = boundaryData(env, cache, ii, dd)
        % A species' normal derivatives, or ghost values, at the two ends of an axis. On a mask
        % they are fields, as its boundary can be at any node.
        g = {0 0};
        for e = 1:2
            if ~hasData(ii, e, dd)
                continue
            elseif isempty(cache.inside)
                g{e} = sideValue(env, ii, dd, e);
            else
                g{e} = valueEverywhere(env, ii, dd, e);
            end
        end
    end

    function value = sideValue(env, ii, dd, e)
        % A boundary value at the nodes at an end of the box.
        value = atSide{ii, e, dd};
        if isempty(value)
            b = boundaries{ii}(dd);
            value = b.value{e}(sliceEnv(env, dd, endIndex(grid, dd, e), b.used{e}));
        end
    end

    function value = valueEverywhere(env, ii, dd, e)
        % A boundary value at every node, for the boundary of a mask.
        value = everywhere{ii, e, dd};
        if isempty(value)
            value = boundaries{ii}(dd).value{e}(env);
        end
    end

    function [value, cache] = derivative(env, cache, ii, dd, which)
        if isSpectral
            order = 1 + (which == axisNames(dd));
            value = visualpdeResearch.spectral.derivative( ...
                env.("v_" + names(ii)), dd, symmetryOf(kinds(ii, 1, dd)), grid.spacing(dd), order);
            return
        end
        [lo, hi, cache] = neighbourFields(env, cache, ii, dd);
        u = env.(fieldOf{ii});
        h = grid.spacing(dd);
        switch which
            case ""
                value = visualpdeResearch.operators.firstDerivative(lo, hi, h);
            case "b"
                value = (u - lo) / h;
            case "f"
                value = (hi - u) / h;
            otherwise
                value = visualpdeResearch.operators.secondDerivative(lo, u, hi, h);
        end
    end

    function order = inOrder(wanted)
        % The computed fields among the given names and those they need, each after its own needs.
        order = strings(1, 0);
        for name = reshape(wanted(isfield(derived, wanted)), 1, [])
            order = [order inOrder(derived.(name).reads) name]; %#ok<AGROW>
        end
        order = unique(order, "stable");
    end

    function [env, cache] = resolve(env, cache, order)
        % Evaluate the computed fields listed by inOrder.
        for name = order
            field = "v_" + name;
            if ~isfield(env, field)
                [env.(field), cache] = derived.(name).evaluate(env, cache);
            end
        end
    end

    function [rate, env, cache] = equation(env, cache, ii)
        % The right-hand side of a species' equation, over its timescale.
        [env, cache] = resolve(env, cache, computed{ii});
        total = reactions{ii}(env);
        for term = terms{ii}'
            jj = term(1);
            dd = term(2);
            coeff = diffusion{ii, jj}{dd}(env);
            u = env.(fieldOf{jj});
            if isSpectral
                total = total + visualpdeResearch.spectral.fluxDivergence( ...
                    u, coeff, dd, symmetryOf(kinds(jj, 1, dd)), grid.spacing(dd));
                continue
            end
            [lo, hi, cache] = neighbourFields(env, cache, jj, dd);
            if isempty(cache.inside)
                total = total + visualpdeResearch.operators.fluxDivergence(lo, u, hi, coeff, ...
                    dd, grid.spacing(dd), kinds(jj, 1, dd) == "periodic", repeated(dd));
            else
                total = total + visualpdeResearch.operators.maskedFluxDivergence(lo, u, hi, ...
                    coeff, dd, grid.spacing(dd), cache.outside{dd}, ~isDirichlet(jj, 1, dd));
            end
        end
        timescale = timescales{ii}(env);
        if ~isequal(timescale, 1)
            total = total ./ timescale;
        end
        rate = total;
        if isscalar(rate)
            rate = rate + zeros(grid.shape);
        end
    end

    function u = fixedValues(env, ii)
        % A species' field with its Dirichlet nodes at the ends of the box set.
        u = env.(fieldOf{ii});
        for dd = dims
            for e = 1:2
                if isDirichlet(ii, e, dd)
                    u = setSlice(u, dd, endIndex(grid, dd, e), sideValue(env, ii, dd, e));
                    env.(fieldOf{ii}) = u;
                end
            end
        end
    end

    function u = outsideValues(env, cache, ii)
        % A species' field with its nodes outside the mask set, if there is one.
        u = env.(fieldOf{ii});
        if ~isempty(cache.inside)
            beyond = 0;
            if isDirichlet(ii, 1, 1)
                beyond = valueEverywhere(env, ii, 1, 1);
            end
            if isscalar(beyond)
                u(~cache.inside) = beyond;
            else
                u(~cache.inside) = beyond(~cache.inside);
            end
        end
    end

    function [env, cache] = dynamicState(t, y)
        % The full field of every dynamic species.
        env = base;
        env.v_t = t;
        cache = struct("neighbours", {cell(n, grid.dimension)}, ...
            "nodes", struct(), "inside", inside, "outside", {outside});
        for ii = dynamic
            u = zeros(grid.shape);
            if frozen(ii)
                % It may take its own value as its Dirichlet value, as drawn masks do.
                u = initial{ii};
            end
            values = y(offsets(ii) + 1:offsets(ii + 1));
            if isRectangle(ii)
                u(rows{ii}, columns{ii}) = reshape(values, numel(rows{ii}), numel(columns{ii}));
            else
                u(masks{ii}) = values;
            end
            for dd = dims
                if boundaries{ii}(dd).periodic && repeated(dd)
                    u = setSlice(u, dd, grid.shape(dd), takeSlice(u, dd, 1));
                end
            end
            env.(fieldOf{ii}) = u;
        end
        for ii = dynamic(any(isDirichlet(dynamic, :), 2))
            env.(fieldOf{ii}) = fixedValues(env, ii);
        end
        if moving
            [cache.inside, cache.outside] = maskFields(env);
        end
        for ii = dynamic
            env.(fieldOf{ii}) = outsideValues(env, cache, ii);
        end
    end

    function [env, cache] = state(t, y, dt)
        % Every species' full field.
        [env, cache] = dynamicState(t, y);
        if ~isempty(dt) && ~isfield(env, "v_dt")
            env.v_dt = dt;
        elseif usesDt
            error("visualpdeResearch:solve", "The equations use the time step dt, so pass its value.");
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
            env.("v_" + names(ii)) = outsideValues(env, cache, ii);
        end
    end

    function out = fields(t, y, dt)
        if nargin < 3
            dt = [];
        end
        env = state(t, y, dt);
        out = struct();
        for ii = 1:n
            out.(names(ii)) = env.("v_" + names(ii));
        end
    end

    function dydt = rhs(t, y, drawn, species, dt)
        if nargin < 5
            dt = [];
        end
        [env, cache] = state(t, y, dt);
        for name = noisy
            env.("v_" + name) = 0;
            if nargin > 2 && ~isempty(drawn)
                env.("v_" + name) = drawn.(name);
            end
        end
        if nargin < 4 || isempty(species)
            species = dynamic;
        end
        parts = cell(n, 1);
        for ii = species
            [rate, env, cache] = equation(env, cache, ii);
            for dd = dims
                if boundaries{ii}(dd).periodic && split(dd)
                    ends = takeSlice(rate, dd, 1) + takeSlice(rate, dd, grid.shape(dd));
                    rate = setSlice(rate, dd, 1, ends / 2);
                end
            end
            if moving
                rate(~cache.inside) = 0;
            end
            if isRectangle(ii)
                parts{ii} = reshape(rate(rows{ii}, columns{ii}), [], 1);
            else
                parts{ii} = rate(masks{ii});
            end
        end
        dydt = vertcat(parts{species});
    end

    function sparsity = jacSparsity()
        sparsity = [];
        if ~isSpectral
            sparsity = jacobianSparsity(grid, masks, boundaries, offsets, repeated, ...
                split, numel(algebraic), ~isempty(differentiated(reached([inDiffusion{:}]))), ...
                reaches());
        end
    end

    function rows = reaches()
        % How far each equation's derivatives of expressions reach, and one more node each way
        % within a diffusion coefficient, as a flux reads the coefficient at the nodes on either
        % side.
        rows = zeros(0, grid.dimension);
        for ii = 1:n
            within = reached(inDiffusion{ii});
            for name = closures{ii}(isfield(derived, closures{ii}))
                if isfield(derived.(name), "reach")
                    rows(end + 1, :) = derived.(name).reach + any(name == within); %#ok<AGROW>
                end
            end
        end
        rows = unique(rows, "rows");
    end

    function measure = quantity(expression, reduce)
        if ~any(reduce == ["mean" "integral" "max" "min" "std"])
            error("visualpdeResearch:quantity", ...
                "A quantity's reduce must be mean, integral, max, min or std, not %s.", reduce);
        end
        [reduced, reads] = compiled(expression, setdiff(everything, noiseNames), false);
        measure = @(t, y, varargin) reducedValue(t, y, reduced, reads, reduce, varargin{:});
    end

    function value = reducedValue(t, y, reduced, reads, reduce, dt)
        if nargin < 6
            dt = [];
        end
        [env, cache] = state(t, y, dt);
        if any(reached(reads) == "dt") && ~isfield(env, "v_dt")
            error("visualpdeResearch:solve", ...
                "A quantity uses the time step dt, so it needs a fixed-step method.");
        end
        [env, cache] = resolve(env, cache, inOrder(reads));
        values = reduced(env) + zeros(grid.shape);
        within = cache.inside;
        if isempty(within)
            within = true(grid.shape);
        end
        if ~any(within, "all") % a moving mask can leave nothing inside
            value = NaN;
            return
        end
        switch reduce
            case "max"
                value = max(values(within), [], "includenan");
            case "min"
                value = min(values(within), [], "includenan");
            case "integral"
                value = sum(values .* weights .* within, "all");
            otherwise
                area = weights .* within;
                value = sum(values .* area, "all") / sum(area, "all");
                if reduce == "std"
                    value = sqrt(sum((values - value).^2 .* area, "all") / sum(area, "all"));
                end
        end
    end

    function y = settle(t, y)
        env = dynamicState(t, y);
        parts = cell(n, 1);
        for ii = dynamic
            u = env.("v_" + names(ii));
            parts{ii} = u(masks{ii});
        end
        y = vertcat(parts{dynamic});
    end

    function part = linear()
        % The diffusion, diagonalised in the modes of the Laplacian and then of the species.
        if ~isempty(indicator)
            error("visualpdeResearch:notImplemented", "ETDRK4 can't solve on a masked domain.");
        end
        for ii = 1:n
            ends = reshape(kinds(ii, :, :), 2, []);
            if any(ends(1, :) ~= ends(2, :)) || ~all(isKey(symmetryOf, ends(:)))
                error("visualpdeResearch:notImplemented", ...
                    "ETDRK4 needs the same type of condition at both ends of each axis: periodic, neumann or dirichlet, unlike those of %s.", ...
                    names(ii));
            end
            if ~isDynamic(ii) && ~all(cellfun(@(e) all(cellfun(@isempty, e)), diffusion(ii, :)))
                error("visualpdeResearch:notImplemented", ...
                    "ETDRK4 can't treat the diffusion in the algebraic species %s exactly.", names(ii));
            end
        end
        count = numel(dynamic);
        matrices = zeros(count, count, grid.dimension);
        for ii = 1:count
            for jj = 1:count
                [entry, uses] = diffusionEntry(spec.diffusion{dynamic(ii), dynamic(jj)}, ...
                    grid.dimension, @(text) compiled(text, everything, false));
                for dd = dims
                    coeff = entry{dd};
                    if ~isempty(coeff)
                        matrices(ii, jj, dd) = constantIn(coeff, uses, ...
                            "that of " + names(dynamic(ii)));
                    end
                end
            end
            if any(matrices(ii, :, :), "all")
                [~, uses] = compiled(spec.species(dynamic(ii)).timescale, everything, false);
                tau = constantIn(timescales{dynamic(ii)}, uses, ...
                    "the timescale of " + names(dynamic(ii)));
                matrices(ii, :, :) = matrices(ii, :, :) / tau;
            end
        end
        symmetries = reshape(symmetryOf(kinds(dynamic, 1, :)), count, grid.dimension);
        diagonal = zeros(count, grid.dimension);
        for dd = dims
            diagonal(:, dd) = diag(matrices(:, :, dd));
        end
        cross = any(matrices ~= matrices .* eye(count), 3);
        coupled = find(any(cross, 1) | any(cross, 2)');
        mixing = eye(numel(coupled));
        if ~isempty(coupled)
            blocks = matrices(coupled, coupled, :);
            if any(blocks ~= blocks(:, :, 1), "all") || ...
                    any(symmetries(coupled, :) ~= symmetries(coupled(1), :), "all")
                error("visualpdeResearch:notImplemented", ...
                    "With cross-diffusion, ETDRK4 needs isotropic diffusion, and the same types of boundary condition for the species it couples.");
            end
            [mixing, values] = eig(blocks(:, :, 1));
            if cond(mixing) > 1e6
                error("visualpdeResearch:notImplemented", ...
                    "ETDRK4 needs a diffusion matrix that is diagonalisable.");
            end
            diagonal(coupled, :) = repmat(diag(values), 1, grid.dimension);
        end
        % A species that doesn't diffuse isn't transformed, which would round its values.
        still = all(diagonal == 0, 2);
        still(coupled) = false;

        shapes = cell(1, count);
        rates = cell(count, 1);
        for ii = 1:count
            shape = ones(1, 2);
            for dd = dims
                shape(dd) = nnz(any(masks{dynamic(ii)}, 3 - dd));
            end
            rate = zeros(shape);
            for dd = dims
                waves = visualpdeResearch.spectral.wavenumbers( ...
                    shape(dd), symmetries(ii, dd), grid.spacing(dd));
                if ~isSpectral
                    % The modes are those of the differences too.
                    waves = 2 / grid.spacing(dd) * sin(waves * grid.spacing(dd) / 2);
                end
                along = ones(1, 2);
                along(dd) = shape(dd);
                rate = rate - diagonal(ii, dd) * reshape(waves.^2, along);
            end
            shapes{ii} = shape;
            rates{ii} = rate(:);
        end
        last = cumsum(cellfun(@numel, rates));
        first = [1; last(1:end - 1) + 1];
        part = struct("rates", vertcat(rates{:}), "toModes", @toModes, "fromModes", @fromModes);

        function parts = perSpecies(y)
            % The unknowns of each species.
            parts = cell(count, 1);
            for m = 1:count
                parts{m} = y(first(m):last(m));
            end
        end

        function parts = mix(parts, matrix)
            if ~isempty(coupled)
                parts(coupled) = num2cell(horzcat(parts{coupled}) * matrix.', 1);
            end
        end

        function v = toModes(y)
            parts = perSpecies(y);
            for m = find(~still')
                modes = visualpdeResearch.spectral.toModes( ...
                    reshape(parts{m}, shapes{m}), symmetries(m, :));
                parts{m} = modes(:);
            end
            parts = mix(parts, inv(mixing));
            v = vertcat(parts{:});
        end

        function y = fromModes(v)
            parts = mix(perSpecies(v), mixing);
            for m = 1:count
                if still(m)
                    parts{m} = real(parts{m});
                    continue
                end
                u = visualpdeResearch.spectral.fromModes( ...
                    reshape(parts{m}, shapes{m}), symmetries(m, :));
                % Rounding can turn a zero into a tiny negative number, whose root is undefined.
                u(abs(u) < 1e-14 * max(abs(u), [], "all")) = 0;
                parts{m} = u(:);
            end
            y = vertcat(parts{:});
        end
    end

    function groups = separate()
        % Split the species into two groups, by what changes each one's rate. The rates are
        % compared at a few states and times, as a dependence in the equations may vanish: a
        % coefficient may be zero, or two terms cancel.
        nodes = arrayfun(@(ii) offsets(ii) + 1:offsets(ii + 1), 1:n, UniformOutput=false);
        drives = false(n);
        wave = sin((1:numel(y0))'.^2);
        reversed = flip(wave);
        span = 1;
        if ~isempty(tEnd)
            span = tEnd - t0;
        end
        scales = max([1; abs(y0)]) * [0.1 1 10];
        for step = 1:3
            at = t0 + (step - 1) * span / 2;
            before = y0 + scales(step) * wave;
            rates = rhs(at, before, [], dynamic, 1);
            for jj = dynamic
                changed = before;
                changed(nodes{jj}) = changed(nodes{jj}) + scales(step) * reversed(nodes{jj});
                after = rhs(at, changed, [], dynamic, 1);
                for ii = dynamic
                    drives(ii, jj) = drives(ii, jj) || ...
                        ~isequaln(rates(nodes{ii}), after(nodes{ii}));
                end
            end
        end
        own = find(diag(drives)', 1);
        if ~isempty(own)
            [entry, uses] = diffusionEntry(spec.diffusion{own, own}, grid.dimension, ...
                @(text) compiled(text, everything, false));
            coefficients = entry(~cellfun(@isempty, entry));
            constant = isempty(uses) || all(isfield(base, "v_" + uses));
            diffuses = ~isempty(coefficients) && ...
                ~(constant && all(cellfun(@(c) all(c(base) == 0, "all"), coefficients)));
            reason = "";
            if diffuses
                reason = ", which diffuses with coefficient " + ...
                    strjoin(unique(string(spec.diffusion{own, own}), "stable"), " and ");
            end
            error("visualpdeResearch:notImplemented", ...
                "A symplectic method needs each species' rate of change to depend only on other species, unlike that of %s%s.", ...
                names(own), reason);
        end
        % Species that drive each other, in either direction, must be in different groups.
        linked = drives | drives';
        side = zeros(1, n);
        for ii = dynamic
            if side(ii) == 0
                side(ii) = 1;
            end
            waiting = ii;
            while ~isempty(waiting)
                from = waiting(1);
                near = find(linked(from, :));
                waiting = [waiting(2:end) near(side(near) == 0)];
                side(near(side(near) == 0)) = 3 - side(from);
            end
        end
        [from, to] = find(linked);
        if any(side(from) == side(to)) || ~any(side == 2)
            error("visualpdeResearch:notImplemented", ...
                "A symplectic method needs two groups of species, each driven only by the other.");
        end
        first = find(side == 1);
        second = find(side == 2);
        groups = struct("species", {first, second}, ...
            "nodes", {[nodes{first}], [nodes{second}]});
    end

    function value = constantIn(fn, uses, what)
        % Evaluate a coefficient that uses only constants.
        for name = uses
            if ~isfield(base, "v_" + name) || ~isscalar(base.("v_" + name))
                error("visualpdeResearch:notImplemented", ...
                    "ETDRK4 needs constant diffusion, unlike %s.", what);
            end
        end
        value = fn(base);
    end

    function draw = startNoise()
        % One seed on from the initial conditions', so that the two are independent.
        stream = RandStream("mt19937ar", "Seed", seedOf(spec) + 1);
        draw = @(h) drawNoise(stream, h);
    end

    function drawn = drawNoise(stream, h)
        [~, which] = ismember(noisy, noiseNames);
        fields_ = noiseIndex(which);
        normal = normalFromUniform(rand(stream, [grid.shape max(fields_)]));
        drawn = struct();
        for m = 1:numel(noisy)
            drawn.(noisy(m)) = normal(:, :, fields_(m)) ./ sqrt(h * volumes);
        end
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
if moving
    y0 = settle(t0, y0);
end
tEnd = [];
if isfield(time, "end") && isnumeric(time.end)
    tEnd = time.end;
elseif isfield(time, "end")
    tEnd = constantValue(string(time.end), constants, subs);
end

noise = [];
if ~isempty(noisy)
    noise = @startNoise;
end
settleHandle = [];
if moving
    settleHandle = @settle;
end
ode = struct( ...
    "problem", prob, ...
    "grid", grid, ...
    "gridType", options.gridType, ...
    "space", options.space, ...
    "constants", constants, ...
    "t0", t0, ...
    "tEnd", tEnd, ...
    "y0", y0, ...
    "rhs", @rhs, ...
    "fields", @fields, ...
    "usesDt", usesDt, ...
    "jacSparsity", @jacSparsity, ...
    "linear", @linear, ...
    "separate", @separate, ...
    "quantity", @quantity, ...
    "noise", noise, ...
    "settle", settleHandle);
end

function checkSupported(spec)
if spec.domain.dimension == 3
    error("visualpdeResearch:notImplemented", "3D domains are not supported yet.");
end
if isfield(spec, "features") && any(string(spec.features) == "initialStateFile") && ...
        ~isfield(spec, "initialState")
    error("visualpdeResearch:notImplemented", ...
        "The spec doesn't include the initial state that it starts from.");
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
    clash = intersect(conditions, ["periodic" "ghost"]);
    if ~isempty(clash)
        error("visualpdeResearch:notImplemented", ...
            "%s has %s conditions, which a masked domain can't have.", s.name, strjoin(clash, " and "));
    end
    if any(startsWith(conditions, "dirichlet")) && numel(unique(conditions)) > 1
        error("visualpdeResearch:notImplemented", ...
            "On a masked domain, a Dirichlet condition must be the same on every side, unlike that of %s.", ...
            s.name);
    end
end
end

function checkSpectral(spec, gridType)
if gridType ~= "vertex"
    error("visualpdeResearch:notImplemented", "Spectral methods need the vertex-centred grid.");
end
if isfield(spec.domain, "shape") && spec.domain.shape == "mask"
    error("visualpdeResearch:notImplemented", "Spectral methods can't solve on a masked domain.");
end
sides = ["left" "right"; "bottom" "top"];
for s = reshape(spec.species, 1, [])
    for d = 1:spec.domain.dimension
        ends = cell(1, 2);
        for e = 1:2
            ends{e} = s.boundaryConditions.(sides(d, e));
        end
        kinds = cellfun(@(c) string(c.type), ends);
        if kinds(1) == "periodic" && kinds(2) == "periodic"
            continue
        end
        if kinds(1) ~= kinds(2) || ~any(kinds(1) == ["neumann" "dirichlet"]) || ...
                ~all(cellfun(@(c) str2double(c.value) == 0, ends))
            error("visualpdeResearch:notImplemented", ...
                "Spectral methods can't use %s's %s conditions. Both must be periodic, both no-flux (Neumann with value 0), or both zero (Dirichlet with value 0).", ...
                s.name, strjoin(sides(d, :), " and "));
        end
    end
end
end

function order = algebraicOrder(names, isDynamic, used, gradients, diffusion, boundaries)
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
    differentiated = gradients{i};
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

function volumes = cellVolumes(grid, halved)
% The volume of each node's cell, which is half as wide at the ends of an axis if halved.
volumes = prod(grid.spacing) * ones(grid.shape);
for d = find(halved)
    ends = [1 grid.shape(d)];
    volumes = setSlice(volumes, d, ends, takeSlice(volumes, d, ends) / 2);
end
end

function seed = seedOf(spec)
seed = 1;
if isfield(spec, "random") && isfield(spec.random, "seed")
    seed = spec.random.seed;
end
end

function z = normalFromUniform(u)
z = -sqrt(2) * erfcinv(2 * u);
end

function values = randomField(name, spec, bounds, grid, shared, gridType)
% RAND or RANDN at the nodes. The random values belong to the grid of the spec's own spacing,
% and are interpolated onto any other, so that refining the grid keeps the same initial
% condition.
if isfield(spec, "discretisation") && isfield(spec.discretisation, "spacing")
    spacing = spec.discretisation.spacing;
else
    spacing = min(diff(bounds, 1, 2)) / 100;
end
if gridType == "web"
    source = visualpdeResearch.gridFromWeb(bounds, spacing, shared);
else
    source = visualpdeResearch.gridFromBounds(bounds, spacing);
end
k = 1;
if contains(name, "_")
    k = double(extractAfter(name, "_"));
end
% The Mersenne Twister gives the same numbers in Python.
all = rand(RandStream("mt19937ar", "Seed", seedOf(spec)), [source.shape k]);
values = all(:, :, k);
if startsWith(name, "RANDN")
    values = normalFromUniform(values);
end
for d = find(shared)
    values = setSlice(values, d, source.shape(d), takeSlice(values, d, 1));
end
values = visualpdeResearch.interpolate( ...
    source, values, struct2cell(grid.coordinates)', nan(1, grid.dimension));
end

function values = savedField(saved, name, grid, bounds, constants)
% A species' values in a saved state, which has one in the middle of each cell.
counts = reshape(saved.points, 1, []);
bytes = matlab.net.base64decode(saved.values.(name));
if numel(counts) ~= grid.dimension || numel(bytes) ~= 4 * prod(counts)
    error("visualpdeResearch:initialState", ...
        "The initial state of %s has %g values, not %s.", name, numel(bytes) / 4, mat2str(counts));
end
values = double(typecast(uint8(bytes(:)), "single")); % every platform of MATLAB's is little-endian
lengths = [constants.L_x constants.L_x];
if grid.dimension == 2
    lengths(2) = constants.L_y;
end
axes = cell(1, grid.dimension);
for d = 1:grid.dimension
    axes{d} = bounds(d, 1) + ((0:counts(d) - 1)' + 0.5) * lengths(d) / counts(d);
end
source = visualpdeResearch.gridFromAxes(axes);
values = visualpdeResearch.interpolate( ...
    source, values, struct2cell(grid.coordinates)', nan(1, grid.dimension));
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
    pending = string(fieldnames(spec.parameters))';
    while ~isempty(pending)
        % Each parameter waits for those it uses.
        ready = false(size(pending));
        for k = 1:numel(pending)
            [~, uses] = visualpdeResearch.compileExpression( ...
                string(spec.parameters.(pending(k)).value), [string(fieldnames(c))' pending], subs);
            ready(k) = ~any(ismember(uses, pending));
        end
        if ~any(ready)
            error("visualpdeResearch:expression", ...
                "The parameters refer to each other in a cycle: %s", strjoin(pending, ", "));
        end
        for name = pending(ready)
            c.(name) = constantValue(string(spec.parameters.(name).value), c, subs);
        end
        pending = pending(~ready);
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

function [entry, used] = diffusionEntry(raw, dimension, compile)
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
        [entry{d}, u] = compile(texts(d));
        used = [used u]; %#ok<AGROW>
    end
end
end

function b = boundary(conditions, d, compile)
sides = ["left" "right"; "bottom" "top"];
kind = [string(conditions.(sides(d, 1)).type) string(conditions.(sides(d, 2)).type)];
if xor(kind(1) == "periodic", kind(2) == "periodic")
    error("visualpdeResearch:notImplemented", "Periodic at only one end of %s: %s", ...
        sides(d, 1) + "/" + sides(d, 2), strjoin(kind, ", "));
end
b = struct("kind", kind, "value", {{[] []}}, "used", {{string.empty string.empty}}, "periodic", kind(1) == "periodic");
if ~b.periodic
    for e = 1:2
        [b.value{e}, b.used{e}] = compile(string(conditions.(sides(d, e)).value));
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
if d == 1
    s = u(k, :);
else
    s = u(:, k);
end
end

function u = setSlice(u, d, k, value)
if d == 1
    u(k, :) = value;
else
    u(:, k) = value;
end
end

function [i, suffix] = speciesDerivative(name, names)
% The species, by index, of which a name such as u_xy is a derivative, and its suffix. The
% suffix of the species itself is "", and the index is 0 if it is neither.
i = find(name == names, 1);
suffix = "";
if ~isempty(i)
    return
end
i = 0;
parts = regexp(name, "^(.+)_([xy]+|[xy][fb]2?)$", "tokens", "once");
if ~isempty(parts) && any(parts(1) == names)
    i = find(parts(1) == names);
    suffix = parts(2);
end
end

function g = continued(g, offset, periodic, repeated)
% The data along a side offset nodes further on, extrapolated past its ends.
if isscalar(g) || offset == 0
    return
end
last = numel(g);
index = (1:last) + offset;
if periodic
    g(:) = g(mod(index - 1, last - repeated) + 1);
    return
end
nearest = min(max(index, 1), last);
m = abs(index - nearest);
ends = g(1:3);
if offset > 0
    ends = g(end:-1:end - 2);
end
past = (m + 1) .* (m + 2) / 2 * ends(1) - m .* (m + 2) * ends(2) + m .* (m + 1) / 2 * ends(3);
g(:) = g(nearest);
g(m > 0) = past(m > 0);
end

function env = sliceEnv(env, d, k, names)
% The fields with the given names, and the coordinates (which Bump and Gauss read), restricted to
% the boundary k of dimension d. Scalars are kept as they are.
for field = "v_" + unique([names "x" "y"])
    if isfield(env, field) && ~isscalar(env.(field))
        env.(field) = takeSlice(env.(field), d, k);
    end
end
end

function S = jacobianSparsity(grid, masks, boundaries, offsets, repeated, split, algebraicCount, diagonal, reaches)
% Every equation depends at most on all species within two nodes of it along each axis, and,
% when a diffusion coefficient involves derivatives, on its diagonal neighbours too. The rows of
% reaches say how many nodes away derivatives of expressions read, including every node between. A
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
for k = 1:size(reaches, 1)
    ranges = arrayfun(@(r) -r:r, reaches(k, :), "UniformOutput", false);
    combos = cell(1, dimension);
    [combos{:}] = ndgrid(ranges{:}, 0);
    steps = [steps; cell2mat(cellfun(@(c) c(:), combos, "UniformOutput", false))]; %#ok<AGROW>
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
reflected = min(max(reflected, 1), last);
inside = m;
inside(m < 1) = 3 - m(m < 1);
inside(m > last) = 2 * last - m(m > last) - 1;
inside = min(max(inside, 1), last);
variants = [{reflected, inside} copies];
end
