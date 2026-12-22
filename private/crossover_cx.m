function [Child1, Child2] = crossover_cx(P1, P2, GR)
    % Inicijalizacija djece s nulama (ili NaN)
    Child1 = zeros(1, GR);
    Child2 = zeros(1, GR);

    % Prati koje su pozicije već postavljene
    visited = false(1, GR);

    % Prva ciklička zamjena
    idx = 1;
    useFirstParent = true;
    while ~all(visited)
        if useFirstParent
            % Pronađi početak novog ciklusa
            idx = find(~visited, 1);
            val = P1(idx);
            start = idx;
            while true
                Child1(idx) = P1(idx);
                Child2(idx) = P2(idx);
                visited(idx) = true;
                % Pronađi gdje se P2(idx) nalazi u P1
                val = P2(idx);
                idx = find(P1 == val, 1);
                if idx == start
                    break;
                end
            end
        else
            % Popuni preostale pozicije iz drugog roditelja
            for i = 1:GR
                if ~visited(i)
                    Child1(i) = P2(i);
                    Child2(i) = P1(i);
                    visited(i) = true;
                end
            end
        end
        useFirstParent = ~useFirstParent;
    end
end
