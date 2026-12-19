function p=setup_project()
% Use only this checkout. No external archives or old case files are needed.
root=fileparts(mfilename('fullpath'));
for part={'Parameters','Clustering','Dispatch','Validation','Sensitivity'}
    addpath(fullfile(root,part{1}),'-begin')
end
p=paper_paths();
assert(isfile(p.weather),'Weather workbook missing.')
end
