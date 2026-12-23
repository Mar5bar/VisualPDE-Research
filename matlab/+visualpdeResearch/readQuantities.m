function [t, quantities] = readQuantities(path)
%READQUANTITIES Read the quantities in a result.h5 written by any backend.
%   [t, quantities] = visualpdeResearch.readQuantities(path) returns the times, and a struct
%   with the value of each quantity at those times.
arguments
    path (1,1) string
end
info = h5info(path, "/quantities");
quantities = struct();
for name = string({info.Datasets.Name})
    values = h5read(path, "/quantities/" + name);
    quantities.(name) = values(:)';
end
t = quantities.t;
quantities = rmfield(quantities, "t");
end
