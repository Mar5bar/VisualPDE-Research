function [sol, meta] = readResult(path)
%READRESULT Read a result.h5 written by any backend.
%   [sol, meta] = visualpdeResearch.readResult(path) returns sol in the form that
%   visualpdeResearch.solve returns it (fields t, grid, fields and options), and meta with the
%   other attributes: specVersion, backend, backendVersion and wallTime.
%   docs/decisions/0005-run-directory.md describes the file.
arguments
    path (1,1) string
end
info = h5info(path);
datasets = string({info.Datasets.Name});
axisNames = ["x" "y" "z"];
axes = {};
for name = axisNames(ismember(axisNames, datasets))
    axes{end + 1} = h5read(path, "/" + name); %#ok<AGROW>
end
sol.t = h5read(path, "/t");
sol.grid = visualpdeResearch.gridFromAxes(axes);
sol.fields = struct();
species = info.Groups(string({info.Groups.Name}) == "/species");
for dataset = species.Datasets'
    sol.fields.(dataset.Name) = h5read(path, "/species/" + dataset.Name);
end
sol.options = struct();
meta = struct();
for attribute = info.Attributes'
    value = attribute.Value;
    if ischar(value) || iscell(value)
        value = string(value);
    end
    if ismember(attribute.Name, ["method" "gridType" "space" "spacing" "rtol" "atol" "dt"])
        sol.options.(attribute.Name) = value;
    else
        meta.(attribute.Name) = value;
    end
end
end
