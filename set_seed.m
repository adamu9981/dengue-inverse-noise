function set_seed(s)
% SET_SEED  Seed of the random numbers (MATLAB and Octave).
if exist('OCTAVE_VERSION','builtin'), rand('twister',s+1); randn('twister',s+1); else, rng(s,'twister'); end
end
