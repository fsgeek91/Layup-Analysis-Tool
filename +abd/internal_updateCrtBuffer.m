function [BUFFER] = internal_updateCrtBuffer(BUFFER, KEYS, VALUES)
%   Update the overall worst criterion buffer.
%
%   DO NOT RUN THIS FUNCTION.
%
%   Layup Analysis Tool 5.2.1 Copyright Louis Vallance 2026
%   Last modified 15-Dec-2026 07:21:27 UTC
%

%% - DO NOT EDIT BELOW LINE
%_______________________________________________________________________
%%

% Update the buffer iteratively
for i = 1:length(KEYS)
    BUFFER(KEYS{i}) = VALUES(i);
end
end