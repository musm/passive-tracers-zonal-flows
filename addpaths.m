fprintf('adding paths\n');

filename = mfilename('fullpath');
idx = max(strfind(filename,'\'));
dirname = filename(1:idx);

addpath(dirname);
addpath(genpath(fullfile(dirname,'models')));
addpath(genpath(fullfile(dirname,'utils')));
addpath(genpath(fullfile(dirname,'properties')));
addpath(genpath(fullfile(dirname,'utils/redblue')));
addpath(genpath(fullfile(dirname,'utils/export_fig-3.50')));

clear idx filename dirname
