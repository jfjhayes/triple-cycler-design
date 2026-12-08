function model = ephemerisModel(newModel)
% Get or set the ephemeris for planetState: 'analytic' (default) or 'de430'.
% The setting applies to this MATLAB session only, not to parallel workers.

    persistent current
    if isempty(current), current = 'analytic'; end
    if nargin
        current = validatestring(newModel, {'analytic', 'de430'});
        mlock
    end
    model = current;
end
