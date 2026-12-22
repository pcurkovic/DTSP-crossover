function D = read_berlin52_matrix(path)
% Read the symmetric TSPLIB EUC_2D input used by the pilot.
    lines = strtrim(regexp(fileread(path), '\r\n|\r|\n', 'split'));
    section = find(strcmpi(lines, 'NODE_COORD_SECTION'));
    assert(isscalar(section), 'Expected one NODE_COORD_SECTION in %s.', path);
    header = lines(1:section-1);
    assert(strcmpi(headerValue(header, 'TYPE'), 'TSP') && ...
        strcmpi(headerValue(header, 'EDGE_WEIGHT_TYPE'), 'EUC_2D'), ...
        'The pilot requires a symmetric TSPLIB EUC_2D instance.');
    n = str2double(headerValue(header, 'DIMENSION'));
    assert(n == 52, 'The Berlin52 instance must have 52 cities.');

    records = lines(section+1:end);
    records = records(~cellfun('isempty', records));
    if ~isempty(records) && strcmpi(records{end}, 'EOF')
        records(end) = [];
    end
    assert(numel(records) == n, 'Expected %d coordinate rows in %s.', n, path);

    coordinates = nan(n, 2);
    seen = false(n, 1);
    for i = 1:n
        row = str2double(regexp(records{i}, '\s+', 'split'));
        assert(numel(row) == 3 && isreal(row) && all(isfinite(row)), ...
            'Invalid coordinate row %d in %s.', i, path);
        id = row(1);
        assert(id == fix(id) && id >= 1 && id <= n && ~seen(id), ...
            'Invalid or repeated city ID at coordinate row %d in %s.', i, path);
        coordinates(id, :) = row(2:3);
        seen(id) = true;
    end

    dx = coordinates(:, 1) - coordinates(:, 1).';
    dy = coordinates(:, 2) - coordinates(:, 2).';
    D = round(sqrt(dx.^2 + dy.^2));
end

function value = headerValue(header, key)
    matches = regexpi(header, ['^' key '\s*:\s*(\S+)\s*$'], 'tokens', 'once');
    matches = matches(~cellfun('isempty', matches));
    assert(isscalar(matches), 'Expected one TSPLIB %s header.', key);
    value = matches{1}{1};
end
