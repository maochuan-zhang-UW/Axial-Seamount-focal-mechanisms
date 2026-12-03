function S = double_numeric_fields(S, verbose)
%DOUBLE_NUMERIC_FIELDS  Force every integer-class field of a struct array to double.
%
% MATLAB stores a struct field in whatever class the value had when it was
% assigned, so a catalogue built element by element can end up with the same
% field held as double in most rows and as int16/uint8/int64 in a few. That is
% invisible until the value reaches arithmetic that mixes classes, where it
% fails with "Integers can only be combined with integers of the same class,
% or scalar doubles".
%
% Event1D_3D_Extend_SKAHSH.mat has exactly this: event3D row 2149 holds
% lon = -130 as int64 (the value is a round number, so it was assigned from an
% integer expression), which crashes plot_balloon. avmech is worse -- in
% event1D it is int16 in 2,757 rows, uint8 in 803, uint16 in 339 and double in
% only 3,612.
%
% Casting to double changes no value, only the container.

if nargin < 2, verbose = true; end

f = fieldnames(S);
nFixed = zeros(numel(f), 1);
for k = 1:numel(f)
    for i = 1:numel(S)
        v = S(i).(f{k});
        if ~isempty(v) && isinteger(v)
            S(i).(f{k}) = double(v);
            nFixed(k) = nFixed(k) + 1;
        end
    end
end
if verbose && any(nFixed)
    hit = find(nFixed);
    report = [f(hit)'; num2cell(nFixed(hit))'];
    fprintf('  double_numeric_fields: cast %d fields to double --', numel(hit));
    fprintf(' %s(%d)', report{:});
    fprintf('\n');
end
end
