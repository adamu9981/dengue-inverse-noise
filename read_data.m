function D = read_data()
% READ_DATA  Weekly national cases and weekly national climate.
persistent S
if isempty(S)
    root = fullfile(fileparts(mfilename('fullpath')),'..','..','data');
    f = fopen(fullfile(root,'national_weekly.csv')); fgetl(f);
    c = textscan(f,'%s%f%f%s%f%f%f%f%f%f%f%f%f%f','Delimiter',','); fclose(f); dn = @(s) datenum(s,'yyyy-mm-dd');
    S.week = struct('start',dn(c{1}),'stop',dn(c{4}),'total',c{8},'days',c{11},'stringency',c{13},'school',c{14});
    f = fopen(fullfile(root,'climate_2015_2025.csv')); fgetl(f);
    c = textscan(f,'%s%f%f%f%f%f%f%f','Delimiter',','); fclose(f);
    S.climate = struct('start',dn(c{1}),'T',c{4},'R',c{8});
end
D = S;
end
