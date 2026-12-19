function p=paper_paths()
% Every generated file stays in the release's outputs tree.
p.root=fileparts(mfilename('fullpath'));
p.weather=fullfile(p.root,'Data','POWER_Point_Hourly_2022.xlsx');
p.out=fullfile(p.root,'outputs');
p.td=fullfile(p.out,'scenarios');
p.paired=fullfile(p.out,'paired_seasonal');
p.base=fullfile(p.out,'baseline');
p.sens=fullfile(p.out,'sensitivity');
p.val=fullfile(p.out,'validation');
p.calendar=fullfile(p.val,'weather_days.mat');
p.daily=fullfile(p.val,'daily_reference.csv');
p.ref=fullfile(p.td,'TD_SW_MVK_ISODATA_Krep2.mat');
for folder={p.out,p.td,p.paired,p.base,p.sens,p.val}
    if ~isfolder(folder{1}), mkdir(folder{1}); end
end
end
