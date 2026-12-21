function add_dwf_occ_cfg_by_zmap(inputCfg, outputCfg, ...
    dwfSb, dwfBi, dwfTe1, dwfTe2, ...
    occSb, occBi, occTe1, occTe2, ...
    zRef, teLabelRef, tol)
% add_dwf_occ_cfg_by_zmap
% Read a .cfg file and append DWF + occupation after coordinates:
%   x y z  DWF  occ
% for Sb/Bi/Te. Te is classified as Te1/Te2 using a user-provided z mapping.
% Also updates "entry_count = *" to "entry_count = 5".
%
% Inputs:
%   inputCfg/outputCfg : file paths (string)
%   dwfSb,dwfBi        : scalar DWF for Sb/Bi
%   dwfTe1,dwfTe2      : scalar DWF for Te1/Te2
%   occSb,occBi        : scalar occupancy for Sb/Bi
%   occTe1,occTe2      : scalar occupancy for Te1/Te2
%   zRef               : Nx1 vector reference fractional z in [0,1)
%   teLabelRef         : Nx1 string/cell array, each "Te1" or "Te2"
%   tol                : matching tolerance (e.g. 0.02~0.08)
%
% Behavior:
% - If a coordinate line already has >=5 numeric values, it is kept unchanged.
% - If it has exactly 3 numeric values, we append DWF + occ.
% - If it has exactly 4 numeric values, we append only occ (keep existing DWF).
% - entry_count line is forced to 5.

    arguments
        inputCfg (1,1) string
        outputCfg (1,1) string

        dwfSb (1,1) double
        dwfBi (1,1) double
        dwfTe1 (1,1) double
        dwfTe2 (1,1) double

        occSb (1,1) double
        occBi (1,1) double
        occTe1 (1,1) double
        occTe2 (1,1) double

        zRef (:,1) double
        teLabelRef (:,1)
        tol (1,1) double = 0.03
    end

    if ~isfile(inputCfg)
        error('Input file not found: %s', inputCfg);
    end
    if numel(zRef) ~= numel(teLabelRef)
        error('zRef and teLabelRef must have the same length.');
    end

    teLabelRef = string(teLabelRef);
    if any(teLabelRef ~= "Te1" & teLabelRef ~= "Te2")
        error('teLabelRef must only contain "Te1" or "Te2".');
    end
    zRef = mod(zRef, 1.0);

    lines = readlines(inputCfg);
    if isempty(lines)
        error('Input file is empty: %s', inputCfg);
    end

    outLines = strings(size(lines));
    currentElem = "";  % "Sb"/"Bi"/"Te"/""

    for i = 1:numel(lines)
        line = lines(i);
        s = strtrim(line);

        if strlength(s) == 0
            outLines(i) = line;
            continue;
        end

        % ---- Force entry_count to 5 ----
        if startsWith(s, "entry_count", "IgnoreCase", false)
            outLines(i) = "entry_count = 5";
            continue;
        end

        toks = split(s);
        toks = toks(toks ~= "");

        % ---- Element symbol line ----
        if numel(toks) == 1
            tok = string(toks(1));
            if tok == "Sb" || tok == "Bi" || tok == "Te"
                currentElem = tok;
                outLines(i) = line;
                continue;
            end
        end

        % ---- Coordinate line handling ----
        if currentElem ~= "" && isCoordLine(char(s))
            nums = sscanf(char(s), '%f');
            n = numel(nums);

            % Determine DWF and occ based on element (and Te site)
            [dwf, occ] = getParams(currentElem, nums, i, ...
                                   dwfSb, dwfBi, dwfTe1, dwfTe2, ...
                                   occSb, occBi, occTe1, occTe2, ...
                                   zRef, teLabelRef, tol);

            if n == 3
                x = nums(1); y = nums(2); z = nums(3);
                outLines(i) = sprintf('%.8g %.8g %.8g %.8g %.8g', x, y, z, dwf, occ);
                continue;

            elseif n == 4
                % Already has DWF; append occ only
                x = nums(1); y = nums(2); z = nums(3); dwfExisting = nums(4);
                outLines(i) = sprintf('%.8g %.8g %.8g %.8g %.8g', x, y, z, dwfExisting, occ);
                continue;

            elseif n >= 5
                % Already has DWF+occ (or more) -> keep unchanged
                outLines(i) = line;
                continue;
            end
        end

        outLines(i) = line;
    end

    writelines(outLines, outputCfg);
    fprintf('Done. Wrote: %s\n', outputCfg);
end


function [dwf, occ] = getParams(elem, nums, lineIdx, ...
                                dwfSb, dwfBi, dwfTe1, dwfTe2, ...
                                occSb, occBi, occTe1, occTe2, ...
                                zRef, teLabelRef, tol)
    switch elem
        case "Sb"
            dwf = dwfSb;
            occ = occSb;

        case "Bi"
            dwf = dwfBi;
            occ = occBi;

        case "Te"
            if numel(nums) < 3
                error('Line %d: Te coordinate line does not have at least 3 numbers.', lineIdx);
            end
            z = nums(3);
            [lab, dmin] = classifyTeByZ(z, zRef, teLabelRef);
            if dmin > tol
                warning('Te z=%.6f (line %d) no close match (d=%.4f > tol=%.4f). Using nearest=%s.', ...
                        mod(z,1.0), lineIdx, dmin, tol, lab);
            end
            if lab == "Te1"
                dwf = dwfTe1;
                occ = occTe1;
            else
                dwf = dwfTe2;
                occ = occTe2;
            end

        otherwise
            error('Unexpected element: %s', elem);
    end
end


function tf = isCoordLine(s)
% Decide if line is a coordinate-like numeric line:
% - No '=' and no alphabetic characters
% - Has at least 3 numeric values
% - Not a single integer token like "102"

    if isempty(s), tf = false; return; end

    if contains(s, "=") || any(isstrprop(s, 'alpha'))
        tf = false; return;
    end

    nums = sscanf(s, '%f');
    if numel(nums) < 3
        tf = false; return;
    end

    toks = split(string(strtrim(s)));
    toks = toks(toks ~= "");
    if numel(toks) == 1
        v = str2double(toks(1));
        if ~isnan(v) && abs(v - round(v)) < 1e-12
            tf = false; return;
        end
    end

    tf = true;
end


function [label, dmin] = classifyTeByZ(z, zRef, teLabelRef)
% Nearest by circular distance on [0,1)
    z = mod(z, 1.0);
    dz = abs(z - zRef);
    d = min(dz, 1 - dz);
    [dmin, idx] = min(d);
    label = teLabelRef(idx);
end