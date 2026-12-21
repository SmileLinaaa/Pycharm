function cfg_type1_avgBi_on_Sb_Te1Te2_u_occ(inputCfg, outputCfg, ...
    xBiOnSb, ...
    UeqSb, UeqBi, ...
    UeqTe1, UeqTe2, ...
    occTe1, occTe2, ...
    zRef, teLabelRef, tol)

% Works for cfg blocks like:
%   102
%   Sb
%   x y z
%   ...
%   104
%   Te
%   x y z
%   ...
% where 102/104/166 are type IDs (2*atomic number), NOT counts.

    if ~isfile(inputCfg), error("Input file not found: %s", inputCfg); end
    if xBiOnSb < 0 || xBiOnSb > 1, error("xBiOnSb must be in [0,1]."); end
    if numel(zRef) ~= numel(teLabelRef), error("zRef and teLabelRef length mismatch."); end
    teLabelRef = string(teLabelRef);
    if any(teLabelRef ~= "Te1" & teLabelRef ~= "Te2")
        error('teLabelRef must only contain "Te1" or "Te2".');
    end
    zRef = mod(zRef(:), 1.0);

    % ---- keep formula explicit: u = sqrt(Ueq) ----
    uSb  = sqrt(UeqSb);
    uBi  = sqrt(UeqBi);
    uTe1 = sqrt(UeqTe1);
    uTe2 = sqrt(UeqTe2);

    occSb = 1 - xBiOnSb;
    occBi = xBiOnSb;

    lines = readlines(inputCfg);

    % ---- header until entry_count ----
    header = strings(0,1);
    idx = 1;
    while idx <= numel(lines)
        header(end+1,1) = lines(idx); %#ok<AGROW>
        if startsWith(strtrim(lines(idx)), "entry_count")
            break;
        end
        idx = idx + 1;
    end
    if idx > numel(lines), error("No entry_count line found."); end

    % Force entry_count = 5
    header = regexprep(header, "^entry_count\s*=\s*\d+\s*$", "entry_count = 5");

    % ---- parse blocks by (single integer line + next element symbol) ----
    sbCoords = zeros(0,3);
    teCoords = zeros(0,3);
    biCoordsExisting = zeros(0,3);

    i = idx + 1;
    currentElem = "";
    while i <= numel(lines)
        s = strtrim(lines(i));

        if strlength(s)==0
            i = i + 1;
            continue;
        end

        % Block start? a single integer line AND next non-empty is element symbol
        if isSingleIntegerLine(s)
            j = i + 1;
            while j <= numel(lines) && strlength(strtrim(lines(j)))==0
                j = j + 1;
            end
            if j <= numel(lines) && isElementSymbol(strtrim(lines(j)))
                currentElem = string(strtrim(lines(j)));
                i = j + 1;
                continue;
            end
        end

        % Coordinate line under currentElem
        if currentElem ~= "" && isCoordLine(s)
            nums = sscanf(char(s), '%f');
            if numel(nums) >= 3
                coord = nums(1:3).';
                switch currentElem
                    case "Sb"
                        sbCoords = [sbCoords; coord]; %#ok<AGROW>
                    case "Te"
                        teCoords = [teCoords; coord]; %#ok<AGROW>
                    case "Bi"
                        biCoordsExisting = [biCoordsExisting; coord]; %#ok<AGROW>
                end
            end
        end

        i = i + 1;
    end

    % ---- build doped Bi coords from Sb coords (average field) ----
    biCoordsDoped = sbCoords;

    % ---- output counts ----
    nSb = size(sbCoords,1);
    nBi = size(biCoordsExisting,1) + size(biCoordsDoped,1);
    nTe = size(teCoords,1);

    totalN = nSb + nBi + nTe;

    % ---- rebuild output file ----
    outLines = header;

    % update "Number of particles"
    outLines = regexprep(outLines, "^Number of particles\s*=\s*\d+\s*$", ...
        "Number of particles = " + string(totalN));

    % helper: append a block in the SAME style (typeID=2*Z + element)
    appendBlockWithTypeID("Sb", sbCoords, uSb, occSb, "");
    appendBlockWithTypeID("Bi", [biCoordsExisting; biCoordsDoped], uBi, occBi, "");
    appendBlockWithTypeID("Te", teCoords, 0, 0, "Te");

    writelines(outLines, outputCfg);
    fprintf("Done. Wrote: %s\n", outputCfg);

    % ================= nested helpers =================
    function appendBlockWithTypeID(elem, coords, uVal, occVal, teMode)
        if isempty(coords), return; end

        typeID = typeIdForElem(elem); % 2*atomic number
        outLines(end+1,1) = string(typeID); %#ok<AGROW>
        outLines(end+1,1) = string(elem); %#ok<AGROW>

        for rr = 1:size(coords,1)
            x = coords(rr,1); y = coords(rr,2); z = coords(rr,3);

            if teMode == "Te"
                [lab, dmin] = classifyTeByZ(z, zRef, teLabelRef);
                if dmin > tol
                    warning("Te z=%.6f no close match (d=%.4f > tol=%.4f). Using nearest=%s", ...
                        mod(z,1.0), dmin, tol, lab);
                end
                if lab == "Te1"
                    uUse = uTe1; occUse = occTe1;
                else
                    uUse = uTe2; occUse = occTe2;
                end
            else
                uUse = uVal; occUse = occVal;
            end

            outLines(end+1,1) = sprintf('%.8g %.8g %.8g %.8g %.8g', x, y, z, uUse, occUse); %#ok<AGROW>
        end
    end
end

function tf = isSingleIntegerLine(s)
    toks = split(string(s)); toks = toks(toks~="");
    if numel(toks)~=1, tf=false; return; end
    v = str2double(toks(1));
    tf = ~isnan(v) && abs(v-round(v))<1e-12;
end

function tf = isElementSymbol(s)
    s = string(strtrim(s));
    tf = strlength(s)>=1 && strlength(s)<=2 && all(isstrprop(char(s),'alpha'));
end

function tf = isCoordLine(s)
    % numeric line with at least 3 floats, no '=' and no alpha
    if contains(s, "=") || any(isstrprop(char(s),'alpha'))
        tf = false; return;
    end
    nums = sscanf(char(s), '%f');
    tf = numel(nums) >= 3;
end

function [label, dmin] = classifyTeByZ(z, zRef, teLabelRef)
    z = mod(z, 1.0);
    dz = abs(z - zRef);
    d = min(dz, 1 - dz); % circular distance
    [dmin, idx] = min(d);
    label = teLabelRef(idx);
end

function tid = typeIdForElem(elem)
    % AtomEye/QSTEM cfg style in your file: typeID = 2 * atomic_number
    switch string(elem)
        case "Sb", tid = 102; % 2*51
        case "Te", tid = 104; % 2*52
        case "Bi", tid = 166; % 2*83
        otherwise
            error("Unknown element for typeID: %s", elem);
    end
end