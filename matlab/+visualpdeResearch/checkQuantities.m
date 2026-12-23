function checkQuantities(quantities)
%CHECKQUANTITIES Refuse quantities whose names can't be stored, or that lack a part.
arguments
    quantities (1,1) struct
end
for name = string(fieldnames(quantities))'
    if name == "t"
        error("visualpdeResearch:quantity", "A quantity can't be called t, which is time.");
    end
    if ~isstruct(quantities.(name)) ...
            || ~isequal(sort(string(fieldnames(quantities.(name)))), ["expression"; "reduce"])
        error("visualpdeResearch:quantity", ...
            "The quantity %s needs an expression and a reduce, only.", name);
    end
end
end
