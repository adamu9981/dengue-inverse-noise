function q = reference_values(rec)
% REFERENCE_VALUES  True parameter values of the simulated series; rec is the recovery time in days.
q = [log(1.7) 0 .025 .15 -log(rec) log(.22) log(.4) log(500) log(1000) 0 -7.9 log(3.4) .17 -.22 -.10 .125 log(190)]';
end
