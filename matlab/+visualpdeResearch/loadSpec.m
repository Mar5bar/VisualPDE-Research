function spec = loadSpec(path)
%LOADSPEC Read a VisualPDE Research problem specification from a JSON file.
%   spec = visualpdeResearch.loadSpec(path) reads the file, checks the spec version and
%   basic structure, and returns a struct. Full JSON Schema validation is done by the
%   Python package and CI; this loader checks what MATLAB needs to run safely.
%
%   Species are returned as a struct array (spec.species(i).name, ...), and the diffusion
%   matrix as an N-by-N cell array of char expressions (or string row vectors, one entry per
%   dimension, for anisotropy).

arguments
    path (1,1) string
end

spec = jsondecode(fileread(path, "Encoding", "UTF-8"));

supported = visualpdeResearch.specVersion();
majorMinor = @(v) join(subsref(split(string(v), "."), substruct("()", {1:2})), ".");
if majorMinor(spec.specVersion) ~= majorMinor(supported)
    error("visualpdeResearch:version", ...
        "Unsupported specVersion %s (this code reads %s).", spec.specVersion, supported);
end

% jsondecode returns a struct array for uniform species, and a cell array when the
% species have different optional fields. Fill in the optional fields so that they can
% always be concatenated.
sp = spec.species;
if ~iscell(sp)
    sp = num2cell(sp);
end
for k = 1:numel(sp)
    if ~isfield(sp{k}, "timescale")
        sp{k}.timescale = '1';
    end
    sp{k} = orderfields(sp{k}, ["name" "kind" "timescale" "reaction" "initialCondition" "boundaryConditions"]);
end
sides = ["left" "right" "bottom" "top" "front" "back"];
sides = sort(sides(1:2*spec.domain.dimension));
for k = 1:numel(sp)
    given = sort(string(fieldnames(sp{k}.boundaryConditions)))';
    if ~isequal(given, sides)
        error("visualpdeResearch:sides", ...
            "Species %s needs a boundary condition on each of %s, not %s", ...
            sp{k}.name, strjoin(sides, ", "), strjoin(given, ", "));
    end
end
spec.species = [sp{:}];
n = numel(spec.species);
names = string({spec.species.name});
for field = ["parameters" "substitutions"]
    if isfield(spec, field) && isstruct(spec.(field))
        names = [names string(fieldnames(spec.(field)))']; %#ok<AGROW>
    end
end
repeated = unique(names(arrayfun(@(k) nnz(names == names(k)) > 1, 1:numel(names))));
if ~isempty(repeated)
    error("visualpdeResearch:names", ...
        "Species, parameter and substitution names must differ: %s", strjoin(repeated, ", "));
end

spec.diffusion = normaliseDiffusion(spec.diffusion, n);
if isfield(spec, "features")
    unsupported = setdiff(string(spec.features), visualpdeResearch.supportedFeatures());
    if ~isempty(unsupported)
        warning("visualpdeResearch:features", ...
            "Spec uses features not yet supported: %s", strjoin(reshape(unsupported, 1, []), ", "));
    end
end
end

function D = normaliseDiffusion(raw, n)
% Return an n-by-n cell array whose entries are char vectors (scalar coefficients) or
% string row vectors (one coefficient per dimension), whatever shape jsondecode chose.
if n == 1 && ~iscell(raw)
    raw = {raw};
end
if iscell(raw) && isequal(size(raw), [n n]) && ~any(cellfun(@iscell, raw(:)))
    rows = num2cell(raw, 2); % already an n-by-n cell of entries
    rows = cellfun(@(r) reshape(r, [], 1), rows, 'UniformOutput', false);
else
    rows = raw;
    if ~iscell(rows)
        rows = num2cell(rows, 2);
    end
end
if numel(rows) ~= n
    error("visualpdeResearch:diffusion", "diffusion must be %d-by-%d.", n, n);
end
D = cell(n, n);
for i = 1:n
    row = rows{i};
    if ~iscell(row)
        if ischar(row)
            row = {row};
        else
            row = num2cell(row);
        end
    end
    if numel(row) ~= n
        error("visualpdeResearch:diffusion", "diffusion must be %d-by-%d.", n, n);
    end
    for j = 1:n
        entry = row{j};
        if iscell(entry)
            entry = string(entry(:)');
        end
        D{i, j} = entry;
    end
end
end

