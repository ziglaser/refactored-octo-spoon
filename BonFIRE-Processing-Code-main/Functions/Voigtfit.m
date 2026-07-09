% Fitting peaks to Voigts
function [VX,VY,SOLN,GFWHMS,LFWHMS] = Voigtfit(XVAL,YVAL,nVoigt,nPoly,peakorient)
%%% This function fits multi-peak data to a configurable number of
% Voigts (1-4) with a variable-order polynomial baseline (1-4).
% Requires the Voigt.m function

    % Ensure column vectors
    if length(XVAL) == width(XVAL)
        XVAL = XVAL.';
    end
    if length(YVAL) == width(YVAL)
        YVAL = YVAL.';
    end
    % Make sure lengths match
    if length(XVAL) ~= length(YVAL)
        if length(XVAL) < length(YVAL) % YVAL is longer
            YVAL = YVAL(1:length(XVAL));
        else % XVAL is longer
            XVAL = XVAL(1:length(YVAL));
        end
    end

    if isempty(nVoigt)
        nVoigt = 1; % guess single peak if not specified
    end
    if isempty(nPoly)
        nPoly = 1; % guess linear baseline if not specified
    end

    % Multi-Gaussian fit with polynomial baseline
    fn = @(x) x(1)+x(2)*XVAL+x(3).*XVAL.^2+x(4).*XVAL.^3+x(5).*XVAL.^4+... % polynomial baseline
        Voigt(x(6),x(7),x(8),x(9),XVAL)+... % Voigt1
        Voigt(x(10),x(11),x(12),x(13),XVAL)+... % Voigt2
        Voigt(x(14),x(15),x(16),x(17),XVAL)+... % Voigt3
        Voigt(x(18),x(19),x(20),x(21),XVAL)+... % Voigt4
        -1.*YVAL;
    opt=optimoptions(@lsqnonlin);
    opt.MaxFunctionEvaluations = 1e6; % let the fit run longer
    opt.MaxIterations = 1e6; % let the fit run longer
    opt.FunctionTolerance = abs(max(YVAL)-min(YVAL)).*1e-12; % make the fit more accurate
    opt.OptimalityTolerance = abs(max(YVAL)-min(YVAL)).*1e-12; % make the fit more accurate
    opt.StepTolerance = abs(max(YVAL)-min(YVAL)).*1e-12; % make the fit more precise
    opt.Display = 'off'; % silence console output

    gwidth = 10; gmin = 1; gmax = 40;
    
    % Figuring out initial guesses
    [YMAX,maxind] = max(YVAL);
    TEMPRES1 = YVAL-exp(-gwidth.*(XVAL-XVAL(maxind)).^2);
    [YMAX1,maxind1] = max(TEMPRES1);
    TEMPRES2 = TEMPRES1-exp(-gwidth.*(XVAL-XVAL(maxind1)).^2);
    [YMAX2,maxind2] = max(TEMPRES2);
    TEMPRES3 = TEMPRES2-exp(-gwidth.*(XVAL-XVAL(maxind2)).^2);
    [YMAX3,maxind3] = max(TEMPRES3);

    x0 = [min(YVAL) (YVAL(end)-YVAL(1))./(XVAL(end)-XVAL(1)) 0 0 0 ...
        YMAX-min(YVAL) XVAL(maxind) gwidth 1 ... % height center width shape
        YMAX1 XVAL(maxind1) gwidth 1 ...
        YMAX2 XVAL(maxind2) gwidth 1 ...
        YMAX3 XVAL(maxind3) gwidth 1];
    lb = [-Inf -Inf -Inf -Inf -Inf ...
        -Inf min(XVAL) gmin 0 ...
        -Inf min(XVAL) gmin 0 ...
        -Inf min(XVAL) gmin 0 ...
        -Inf min(XVAL) gmin 0];
    ub = [Inf Inf Inf Inf Inf ...
        10*YMAX max(XVAL) gmax Inf ...
        10*YMAX max(XVAL) gmax Inf ...
        10*YMAX max(XVAL) gmax Inf ...
        10*YMAX max(XVAL) gmax Inf];

    % Set Gaussian orientation
    if strcmp(peakorient,'positive')
        lb(6:4:18) = 0; % no negative peaks
    end
    if strcmp(peakorient,'negative')
        ub(6:4:18) = 0; % no negative peaks
    end

    % Set number of Voigts (can use 0 for pure polynomial fit)
    nVoigt = round(nVoigt);
    if nVoigt < 4 && nVoigt >= 0
        lb(((nVoigt*4)+6):4:18) = 0; ub(((nVoigt*4)+6):4:18) = 0;
    end

    % Set degree of polynomial (can use -1 for pure Voigts)
    nPoly = round(nPoly);
    if nPoly < 4 && nPoly >= -1
        lb((nPoly+2):5) = 0; ub((nPoly+2):5) = 0; % 1 -> 3:5 zeroed, etc.
    end

    SOLN = lsqnonlin(fn,x0,lb,ub,opt);
    VX = linspace(min(XVAL),max(XVAL),(length(XVAL).*10)+1); VX = VX.';
    VY = SOLN(1)+SOLN(2)*VX+SOLN(3).*VX.^2+SOLN(4).*VX.^3+SOLN(5).*VX.^4+... % polynomial baseline
        Voigt(SOLN(6),SOLN(7),SOLN(8),SOLN(9),VX)+... % Voigt1
        Voigt(SOLN(10),SOLN(11),SOLN(12),SOLN(13),VX)+... % Voigt2
        Voigt(SOLN(14),SOLN(15),SOLN(16),SOLN(17),VX)+... % Voigt3
        Voigt(SOLN(18),SOLN(19),SOLN(20),SOLN(21),VX); % Voigt4

    GFWHMS = SOLN(8:4:20).*2*sqrt(log(2)); % Fityk "gwidth" term: GFWHM = gwidth * 2*sqrt(log(2)) = gwidth * 1.6651
    LFWHMS = 2.*SOLN(8:4:20).*SOLN(9:4:21); % Fityk "shape" term: LFWHM = 2*shape*gwidth
    if nVoigt < 4 && nVoigt >= 0
        GFWHMS((nVoigt+1):4) = 0; LFWHMS((nVoigt+1):4) = 0;
    end
    return
end