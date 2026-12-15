function [moduliT, moduliB] = internal_getModuli(t, ABD, ABD_INV, symmetricAbd)
%   Get the equivalent extensional and bending moduli.
%
%   DO NOT RUN THIS FUNCTION.
%
%   Layup Analysis Tool 5.2.1 Copyright Louis Vallance 2026
%   Last modified 15-Dec-2026 07:21:27 UTC
%

%% - DO NOT EDIT BELOW LINE
%_______________________________________________________________________
%%
% Free to bend (M = 0): use the mid-plane compliance of the full laminate
moduliT = getExtensionalModuli(t, ABD_INV(1.0:3.0, 1.0:3.0));

if symmetricAbd == false
    % Held flat (kappa = 0): reaction moments prevent bending and twisting
    A = ABD(1.0:3.0, 1.0:3.0);
    moduliT(2.0, :) = getExtensionalModuli(t, A\eye(3.0));
    moduliB = [];
else
    % Both extensional cases coincide when B = 0
    EXB = 12.0/(t^3.0*ABD_INV(4.0, 4.0));
    EYB = 12.0/(t^3.0*ABD_INV(5.0, 5.0));
    GXYB = 12.0/(t^3.0*ABD_INV(6.0, 6.0));
    NUXYB = -1.0*ABD_INV(5.0, 4.0)/ABD_INV(4.0, 4.0);
    NUYXB = -1.0*ABD_INV(5.0, 4.0)/ABD_INV(5.0, 5.0);
    moduliB = [EXB, EYB, GXYB, NUXYB, NUYXB];
end
end

%% GET EXTENSIONAL MODULI FROM THE IN-PLANE COMPLIANCE
function [moduliT] = getExtensionalModuli(t, a)
EXT = 1.0/(t*a(1.0, 1.0));
EYT = 1.0/(t*a(2.0, 2.0));
GXYT = 1.0/(t*a(3.0, 3.0));
NUXYT = -1.0*a(2.0, 1.0)/a(1.0, 1.0);
NUYXT = -1.0*a(2.0, 1.0)/a(2.0, 2.0);
moduliT = [EXT, EYT, GXYT, NUXYT, NUYXT];
end