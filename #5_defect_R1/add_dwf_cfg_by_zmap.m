function add_dwf_cfg_by_zmap(inputCfg, outputCfg, dwfSb, dwfBi, dwfTe1, dwfTe2, zRef, teLabelRef, tol)
% add_dwf_cfg_by_zmap
% Read a .cfg file and append DWF after coordinates for Sb/Bi/Te.
% Te will be classified as Te1/Te2 by a user-provided z reference mapping.
% Also updates "entry_count = 3" (or any entry_count) to "entry_count = 4".
%
% Inputs:
%   inputCfg/outputCfg : file paths (string)
%   dwfSb, dwfBi       : scalar DWF for Sb/Bi
%   dwfTe1, dwfTe2     : scalar DWF for Te1/Te2
%   zRef               : Nx1 vector of reference fractional z in [0,1)
%   teLabelRef         : Nx1 string/cell array, each "Te1" or "Te2"
%   tol                : matching tolerance (e.g. 0.02~0.08)
%
% Notes:
% - For coordinate lines that already contain >=4 numeric columns, the line
%   is kept unchanged (to avoid double-appending).
% - Te z matching uses circular distance on [0,1): d = min(|z-zRef|, 1-|z-zRef|)

    arguments
        inputCfg (1,1) string
        outputCfg (1,1) string
        dwfSb (1,1) double
        dwfBi (1,1) double
        dwfTe1 (1,1) double
        dwfTe2 (1,1) double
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
    currentElem = "";  % "Sb" / "Bi" / "Te" / ""

    for i = 1:numel(lines)
        line = lines(i);
        s = strtrim(line);

        % Keep empty lines
        if strlength(s) == 0
            outLines(i) = line;
            continue;
        end

        % ---- Update entry_count to 4 ----
        % Accepts forms like: "entry_count = 3", "entry_count=3", etc.
        if startsWith(s, "entry_count", "IgnoreCase", false)
            outLines(i) = "entry_count = 4";
            continue;
        end

        toks = split(s);
        toks = toks(toks ~= "");

        % ---- Detect element symbol line and switch mode ----
        if numel(toks) == 1
            tok = string(toks(1));
            if tok == "Sb" || tok == "Bi" || tok == "Te"
                currentElem = tok;
                outLines(i) = line;
                continue;
            end
        end

        % ---- If inside an element block, and this is a coordinate line, append DWF ----
        if currentElem ~= "" && isCoordLine(char(s))
            nums = sscanf(char(s), '%f');

            if numel(nums) == 3
                x = nums(1); y = nums(2); z = nums(3);

                switch currentElem
                    case "Sb"
                        dwf = dwfSb;

                    case "Bi"
                        dwf = dwfBi;

                    case "Te"
                        [lab, dmin] = classifyTeByZ(z, zRef, teLabelRef);
                        if dmin > tol
                            warning('Te z=%.6f (line %d) no close match (d=%.4f > tol=%.4f). Using nearest=%s.', ...
                                    mod(z,1.0), i, dmin, tol, lab);
                        end
                        if lab == "Te1"
                            dwf = dwfTe1;
                        else
                            dwf = dwfTe2;
                        end
                end

                outLines(i) = sprintf('%.8g %.8g %.8g %.8g', x, y, z, dwf);
                continue;

            else
                % Already has >=4 numbers: keep unchanged
                outLines(i) = line;
                continue;
            end
        end

        % Default: keep unchanged
        outLines(i) = line;
    end

    writelines(outLines, outputCfg);
    fprintf('Done. Wrote: %s\n', outputCfg);
end


function tf = isCoordLine(s)
% Decide if line is a coordinate line:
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