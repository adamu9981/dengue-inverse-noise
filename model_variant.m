function [P, q0] = model_variant(name, varargin)
% MODEL_VARIANT  Settings and starting values of the model variants of the paper. Further options are passed to setup_dengue.
fix = zeros(0,2); a = {}; rec = 30;
switch name
    case 'main'
    case {'stages1','stages2','stages4','stages6'}, a = {'ns',str2double(name(end))};
    case 'no_control', fix = [7 log(1e-6); 8 log(200); 12 log(2.28)];
    case 'no_covid', a = {'covid',false}; fix = [4 0];
    case 'school', a = {'index','school_closing_level'};
    case 'without_pandemic', a = {'drop',{'2020-03-01','2021-12-31'}};
    case 'reporting03', a = {'rho',.03};
    case 'reporting05', a = {'rho',.05};
    case 'reporting20', a = {'rho',.2};
    case 'infectious9', a = {'gam',1/9};
    case 'lag4weeks', a = {'lag',28};
    case 'lag12weeks', a = {'lag',84};
    case 'short_life', a = {'life',.55};
    case 'immediate_temperature', fix = [17 0];
    case 'constant_traits', fix = [17 log(2e4)];
    case 'no_yearly_pattern', fix = [13 0; 14 0; 15 0; 16 0];
    case 'separate_recovery', a = {'separate',true};
    case 'ten_years', a = {'stop','2025-12-31'};
    otherwise, error('Unknown variant %s',name);
end
P = setup_dengue(a{:},varargin{:}); q0 = start_values(P,rec);
for k = 1:size(fix,1), j = fix(k,1); q0(j) = fix(k,2); P.pm(j) = fix(k,2); P.free(j) = false; end
end
