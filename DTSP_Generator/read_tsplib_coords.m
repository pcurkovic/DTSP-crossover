function coords = read_tsplib_coords(filename)
%READ_TSPLIB_COORDS  City coordinates (n-by-2) of a TSPLIB EUC_2D instance.
%   coords = read_tsplib_coords('data/berlin52.tsp')
%   Checks EDGE_WEIGHT_TYPE and DIMENSION. UNTESTED in MATLAB.
    fid = fopen(filename, 'r');
    assert(fid > 0, 'Cannot open %s.', filename);
    cleanup = onCleanup(@() fclose(fid));
    dimension = NaN;
    coords = [];
    inSection = false;
    while true
        line = fgetl(fid);
        if ~ischar(line), break; end
        line = strtrim(line);
        if isempty(line), continue; end
        if inSection
            if strcmpi(line, 'EOF'), break; end
            v = sscanf(line, '%f');
            assert(numel(v) >= 3, 'Bad coordinate line: %s', line);
            coords(end+1, :) = v(2:3).'; %#ok<AGROW>
        elseif startsWith(line, 'NODE_COORD_SECTION')
            inSection = true;
        elseif startsWith(line, 'DIMENSION')
            dimension = sscanf(extractAfter(line, ':'), '%f');
        elseif startsWith(line, 'EDGE_WEIGHT_TYPE')
            assert(contains(line, 'EUC_2D'), 'Only EUC_2D instances are supported.');
        end
    end
    assert(~isempty(coords), 'No NODE_COORD_SECTION found in %s.', filename);
    assert(isnan(dimension) || size(coords, 1) == dimension, ...
        'DIMENSION (%d) does not match the number of coordinates (%d).', dimension, size(coords, 1));
end
