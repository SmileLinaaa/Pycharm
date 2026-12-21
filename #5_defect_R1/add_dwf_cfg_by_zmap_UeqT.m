function add_dwf_cfg_by_zmap_UeqT(inputCfg, outputCfg, ...
    UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, zRef, teLabelRef, tol, mode)
% add_dwf_cfg_by_zmap_UeqT
% Append a thermal parameter after coordinates for Sb/Bi/Te using Ueq (Å^2).
% Te is classified as Te1/Te2 by z mapping.
% Updates entry_count -> 4.
%
% mode:
%   "U" : write u_eff (Å), where u_eff = sqrt(Ueq * (T/300))
%   "B" : write B_eff (Å^2), where B_eff = 8*pi^2 * (Ueq * (T/300))
%
% Notes:
% - If Bi does not exist in cfg, UeqBi can be [] or NaN (won't be used).
% - If Bi exists but UeqBi is []/NaN, will throw error.

    if nargin < 9 || isempty(tol),  tol  = 0.03; end
    if nargin < 10 || isempty(mode), mode = "U"; end
    mode = upper(string(mode));

    if mode ~= "U" && mode ~= "B"
        error('mode must be "U" or "B".');
    end

    if ~isfile(inputCfg)
        error('Input file not found: %s', inputCfg);
    end

    if numel(zRef) ~= numel(teLabelRef)
        error('zRef and teLabelRef must have the same length.');
    end

    teLabelRef = string(teLabelRef(:));
    if any(teLabelRef ~= "Te1" & teLabelRef ~= "Te2")
        error('teLabelRef must only contain "Te1" or "Te2".');
    end
    zRef = mod(zRef(:), 1.0);

    if isempty(tempK) || ~isfinite(tempK) || tempK <= 0
        error('tempK must be a positive number (Kelvin).');
    end

    % ---- temperature scaling on U ----
    % U(T) = Ueq * (T/300)
    scaleU = tempK / 300.0;

    if isempty(UeqBi), UeqBi = NaN; end

    % Precompute U_eff
    UeffSb  = UeqSb  * scaleU;
    UeffBi  = UeqBi  * scaleU;   % may be NaN; only used if Bi appears
    UeffTe1 = UeqTe1 * scaleU;
    UeffTe2 = UeqTe2 * scaleU;

    % Convert to output value depending on mode
    if mode == "U"
        valSb  = sqrt(UeffSb);
        valBi  = sqrt(UeffBi);   % NaN ok if Bi not present
        valTe1 = sqrt(UeffTe1);
        valTe2 = sqrt(UeffTe2);
    else % mode == "B"
        valSb  = 8*pi^2 * UeffSb;
        valBi  = 8*pi^2 * UeffBi;
        valTe1 = 8*pi^2 * UeffTe1;
        valTe2 = 8*pi^2 * UeffTe2;
    end

    lines = readlines(inputCfg);
    if isempty(lines)
        error('Input file is empty: %s', inputCfg);
    end

    outLines = strings(size(lines));
    currentElem = "";  % "Sb" / "Bi" / "Te" / ""

    for i = 1:numel(lines)
        line = lines(i);
        s = strtrim(line);

        if strlength(s) == 0
            outLines(i) = line;
            continue;
        end

        % ---- Update entry_count to 4 ----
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

        % ---- coordinate line? append value ----
        if currentElem ~= "" && isCoordLine(char(s))
            nums = sscanf(char(s), '%f');

            if numel(nums) == 3
                x = nums(1); y = nums(2); z = nums(3);

                switch currentElem
                    case "Sb"
                        vout = valSb;

                    case "Bi"
                        if ~isfinite(valBi)
                            error('Found Bi in cfg but UeqBi is empty/NaN. Please provide UeqBi.');
                        end
                        vout = valBi;

                    case "Te"
                        [lab, dmin] = classifyTeByZ(z, zRef, teLabelRef);
                        if dmin > tol
                            warning('Te z=%.6f (line %d) no close match (d=%.4f > tol=%.4f). Using nearest=%s.', ...
                                    mod(z,1.0), i, dmin, tol, lab);
                        end
                        if lab == "Te1"
                            vout = valTe1;
                        else
                            vout = valTe2;
                        end
                end

                outLines(i) = sprintf('%.8g %.8g %.8g %.8g', x, y, z, vout);
                continue;
            else
                outLines(i) = line; % already has >=4 columns
                continue;
            end
        end

        outLines(i) = line;
    end

    writelines(outLines, outputCfg);
    fprintf('Done. Wrote: %s\n', outputCfg);
    fprintf('Mode = %s (written as 4th column). Temp = %.1f K.\n', mode, tempK);
end


function tf = isCoordLine(s)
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
    z = mod(z, 1.0);
    dz = abs(z - zRef);
    d = min(dz, 1 - dz);
    [dmin, idx] = min(d);
    label = teLabelRef(idx);
end