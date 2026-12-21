function add_dwf_cfg_by_zmap_UeqT_interface(inputCfg, outputCfg, ...
    UeqCr, UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, zThreshold, mode)
% add_dwf_cfg_by_zmap_UeqT
% Append a thermal parameter after coordinates for Cr/Sb/Bi/Te using Ueq (Å^2).
% Te is classified by simple z threshold:
%   z > zThreshold  -> Te1
%   z <= zThreshold -> Te2
% Updates entry_count -> 4.
%
% mode:
%   "U" : write u_eff (Å), where u_eff = sqrt(Ueq * (T/300))
%   "B" : write B_eff (Å^2), where B_eff = 8*pi^2 * (Ueq * (T/300))

    if nargin < 9 || isempty(mode), mode = "U"; end
    if nargin < 8 || isempty(zThreshold), zThreshold = 0.6; end

    mode = upper(string(mode));

    if mode ~= "U" && mode ~= "B"
        error('mode must be "U" or "B".');
    end

    if ~isfile(inputCfg)
        error('Input file not found: %s', inputCfg);
    end

    if isempty(tempK) || ~isfinite(tempK) || tempK <= 0
        error('tempK must be a positive number (Kelvin).');
    end

    % ---- temperature scaling on U ----
    scaleU = tempK / 300.0;

    if isempty(UeqBi), UeqBi = NaN; end

    % ---- Ueff ----
    UeffCr  = UeqCr  * scaleU;
    UeffSb  = UeqSb  * scaleU;
    UeffBi  = UeqBi  * scaleU;
    UeffTe1 = UeqTe1 * scaleU;
    UeffTe2 = UeqTe2 * scaleU;

    % ---- output values ----
    if mode == "U"
        valCr  = sqrt(UeffCr);
        valSb  = sqrt(UeffSb);
        valBi  = sqrt(UeffBi);
        valTe1 = sqrt(UeffTe1);
        valTe2 = sqrt(UeffTe2);
    else
        valCr  = 8*pi^2 * UeffCr;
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
    currentElem = "";   % "Cr" / "Sb" / "Bi" / "Te" / ""

    for i = 1:numel(lines)
        line = lines(i);
        s = strtrim(line);

        if strlength(s) == 0
            outLines(i) = line;
            continue;
        end

        % ---- update entry_count ----
        if startsWith(s, "entry_count", "IgnoreCase", false)
            outLines(i) = "entry_count = 4";
            continue;
        end

        toks = split(s);
        toks = toks(toks ~= "");

        % ---- detect element header ----
        if numel(toks) == 1
            tok = string(toks(1));
            if tok == "Cr" || tok == "Sb" || tok == "Bi" || tok == "Te"
                currentElem = tok;
                outLines(i) = line;
                continue;
            end
        end

        % ---- coordinate line ----
        if currentElem ~= "" && isCoordLine(char(s))
            nums = sscanf(char(s), '%f');

            if numel(nums) == 3
                x = nums(1);
                y = nums(2);
                z = nums(3);

                % wrap z into [0,1)
                zWrapped = mod(z, 1.0);

                switch currentElem
                    case "Cr"
                        vout = valCr;

                    case "Sb"
                        vout = valSb;

                    case "Bi"
                        if ~isfinite(valBi)
                            error('Found Bi in cfg but UeqBi is empty/NaN. Please provide UeqBi.');
                        end
                        vout = valBi;

                    case "Te"
                        if zWrapped > zThreshold
                            vout = valTe1;
                        else
                            vout = valTe2;
                        end
                end

                outLines(i) = sprintf('%.8g %.8g %.8g %.8g', x, y, z, vout);
                continue;
            else
                outLines(i) = line;   % already has >= 4 columns
                continue;
            end
        end

        outLines(i) = line;
    end

    writelines(outLines, outputCfg);
    fprintf('Done. Wrote: %s\n', outputCfg);
    fprintf('Mode = %s (written as 4th column). Temp = %.1f K.\n', mode, tempK);
    fprintf('Te rule: z > %.3f -> Te1 ; else -> Te2\n', zThreshold);
end


function tf = isCoordLine(s)
    if isempty(s)
        tf = false;
        return;
    end

    if contains(s, "=") || any(isstrprop(s, 'alpha'))
        tf = false;
        return;
    end

    nums = sscanf(s, '%f');
    if numel(nums) < 3
        tf = false;
        return;
    end

    toks = split(string(strtrim(s)));
    toks = toks(toks ~= "");
    if numel(toks) == 1
        v = str2double(toks(1));
        if ~isnan(v) && abs(v - round(v)) < 1e-12
            tf = false;
            return;
        end
    end

    tf = true;
end